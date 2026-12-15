//! `mge-scan-rs` — Zero-dependency pure-Rust mobile genetic element classifier,
//! CheckV quality/provirus trimmer, genomic island detector, and integron scanner.
//!
//! Subcommands:
//!   - `build-db`  : Compiles geNomad/CheckV/HMMER3/FASTA marker profiles into a compact `.mgedb` / `.cvdb`
//!   - `classify`  : Marker-backed + sequence plasmid/virus/chromosome classifier (`geNomad`-style) + provirus trimming
//!   - `checkv`    : Real CheckV viral HMM quality, completeness estimation, and host-flank provirus trimming
//!   - `islands`   : Sliding-window Karlin dinucleotide bias + mobility density genomic islands (IslandPath-DIMOB)
//!   - `integrons` : Canonical `attC` inverted-repeat cassette scanner + `intI` array clustering (IntegronFinder)

mod checkv;
mod classify;
mod fasta;
mod features;
mod gff;
mod gzip;
mod integrons;
mod islands;
mod marker_db;
mod orf;

use std::env;
use std::path::{Path, PathBuf};
use std::process;

use checkv::{run_checkv, CheckvConfig};
use classify::{run_classify, ClassifyConfig};
use fasta::validate_io_paths;
use integrons::{run_integrons, IntegronConfig};
use islands::{run_islands, IslandConfig, IslandFormat};
use marker_db::MarkerDb;

fn print_usage() {
    eprintln!(
        "mge-scan-rs 0.2.0 — Pure-Rust marker-backed mobile genetic element classifier & CheckV trimmer

USAGE:
    mge-scan-rs <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    build-db    Compile geNomad / CheckV / HMMER3 / FASTA marker profiles into a binary .mgedb/.cvdb index
    classify    Marker-backed + sequence plasmid / virus / chromosome classification + DTR/ITR + provirus trimming
    checkv      CheckV-style viral quality, HMM completeness estimation, and provirus host-flank trimming
    islands     Genomic island detection via sliding-window Karlin delta* bias + mobility density
    integrons   Integron attC palindrome scanner + intI cassette-array clustering (CALIN/complete/In0)

Run `mge-scan-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

fn print_build_db_help() {
    eprintln!(
        "USAGE:
    mge-scan-rs build-db (--genomad-db <DIR> | --checkv-db <DIR> | --hmm <PATH> | --faa <PATH>) -o <OUT.mgedb> [OPTIONS]

OPTIONS:
        --genomad-db <DIR>    Build .mgedb from geNomad MMseqs2 profile DB + genomad_marker_metadata.tsv
        --mini                Use genomad_mini_db.index (42,116 minimal markers) instead of full 227,918
        --checkv-db <DIR>     Build .cvdb from CheckV hmm_db/ (15,958 HMMER3 profiles + genome_lengths.tsv)
        --hmm <PATH>          Build .mgedb from a Plan-7 HMMER3 .hmm file or directory
        --faa <PATH>          Build .mgedb from a protein FASTA file (plain or .gz)
        --metadata <TSV>      Optional marker metadata TSV for --faa
    -o, --output <PATH>       Output compiled binary database (.mgedb or .cvdb)
    -t, --threads <N>         Worker threads [default: 2]"
    );
}

fn print_classify_help() {
    eprintln!(
        "USAGE:
    mge-scan-rs classify -i <contigs.fa[.gz]> -o <genomad_summary.tsv> [OPTIONS]

OPTIONS:
    -i, --input <PATH>               Assembly FASTA (plain or .gz)
    -o, --output <PATH>              Output classification TSV (mge-scan-rs geNomad-style summary)
        --marker-db <PATH>           Compiled .mgedb file or genomad_db directory
        --mini-db                    Use minimal marker set when loading raw genomad_db directory
        --seq-only                   Force v0.1 sequence-only scoring (ignores --marker-db)
        --faa <PATH>                 Optional pre-called protein FASTA (.faa[.gz])
        --gff <PATH>                 Optional Bakta/Prodigal GFF3 annotations
        --tsv <PATH>                 Optional Bakta annotation TSV
        --depths <PATH>              Optional MetaBAT2 depths.txt or 2-column TSV
        --circular-ids <PATH>        Optional circular contig IDs or Flye assembly_info.txt
        --markers-out <PATH>         Optional per-gene marker hits TSV
        --out-dir <DIR>              Optional directory for virus/plasmid/provirus summaries & FASTAs
        --provirus-out <PATH>        Optional provirus coordinates TSV
        --provirus-fasta <PATH>      Optional host-trimmed provirus FASTA
        --min-len <BP>               Minimum contig length to classify [default: 1000]
        --min-provirus-contig <BP>   Minimum contig length for provirus scanning [default: 10000]
        --min-provirus-len <BP>      Minimum provirus length [default: 5000]
        --min-bitscore <FLOAT>       Minimum marker alignment bitscore [default: 38.0]
        --max-evalue <FLOAT>         Maximum marker alignment E-value [default: 1e-3]
    -t, --threads <N>                Worker threads [default: 2]"
    );
}

fn print_checkv_help() {
    eprintln!(
        "USAGE:
    mge-scan-rs checkv -i <contigs.fa[.gz]> -o <quality_summary.tsv> --checkv-db <PATH> [OPTIONS]

OPTIONS:
    -i, --input <PATH>               Input viral/contig FASTA (plain or .gz)
    -o, --output <PATH>              Output CheckV-compatible quality_summary.tsv
        --checkv-db <PATH>           Compiled .cvdb file or checkv_db directory
        --faa <PATH>                 Optional pre-called protein FASTA (.faa[.gz])
        --circular-ids <PATH>        Optional circular contig IDs or Flye assembly_info.txt
        --provirus-fasta <PATH>      Optional host-trimmed proviruses FASTA
        --contamination-out <PATH>   Optional CheckV contamination.tsv
        --out-dir <DIR>              Optional directory for full CheckV outputs
        --min-len <BP>               Minimum contig length [default: 500]
        --min-bitscore <FLOAT>       Floor bitscore for CheckV HMM hits [default: 20.0]
        --max-evalue <FLOAT>         Maximum HMM hit E-value [default: 1e-3]
    -t, --threads <N>                Worker threads [default: 2]"
    );
}

fn print_islands_help() {
    eprintln!(
        "USAGE:
    mge-scan-rs islands -i <contigs.fa[.gz]> -o <genomic_islands.tsv> [OPTIONS]

OPTIONS:
    -i, --input <PATH>          Assembly FASTA (plain or .gz)
    -o, --output <PATH>         Output genomic islands file
        --gff <PATH>            Optional Bakta/Prodigal GFF3 annotations
        --tsv <PATH>            Optional Bakta annotation TSV
        --format <tsv|bed|gff3> Output format [default: tsv]
        --window <BP>           Sliding window size [default: 8000]
        --step <BP>             Sliding window step [default: 1000]
        --min-island <BP>       Minimum merged island length [default: 8000]
        --min-contig <BP>       Minimum contig length to scan [default: 16000]
        --z-thresh <FLOAT>      Karlin delta* z-score threshold [default: 1.5]
        --min-delta <FLOAT>     Minimum Karlin delta* value [default: 35.0]
        --no-require-mobility   Emit dinucleotide islands even without mobility/IS-TIR evidence
    -t, --threads <N>           Worker threads [default: 2]"
    );
}

fn print_integrons_help() {
    eprintln!(
        "USAGE:
    mge-scan-rs integrons -i <contigs.fa[.gz]> -o <integrons.tsv> [OPTIONS]

OPTIONS:
    -i, --input <PATH>            Assembly FASTA (plain or .gz)
    -o, --output <PATH>           Output IntegronFinder-compatible integrons.tsv
        --summary <PATH>          Optional IntegronFinder-compatible summary.tsv
        --attc-out <PATH>         Optional raw attC site table TSV
        --gff <PATH>              Optional Bakta/Prodigal GFF3 annotations
        --tsv <PATH>              Optional Bakta annotation TSV
        --max-dist <BP>           Max distance between clustered attC/intI elements [default: 4000]
        --calin-threshold <N>     Minimum attC sites for a CALIN array [default: 2]
        --evalue <FLOAT>          Maximum attC E-value [default: 1e-2]
        --min-len <BP>            Minimum contig length to scan [default: 200]
    -t, --threads <N>             Worker threads [default: 2]"
    );
}

fn next_arg(args: &[String], idx: &mut usize, flag: &str) -> Result<String, String> {
    *idx += 1;
    args.get(*idx)
        .cloned()
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn parse_finite_f64(raw: &str, flag: &str) -> Result<f64, String> {
    let v: f64 = raw.parse().map_err(|_| format!("invalid {}", flag))?;
    if !v.is_finite() {
        return Err(format!("{} must be a finite number", flag));
    }
    Ok(v)
}

fn parse_nonneg_finite_f64(raw: &str, flag: &str) -> Result<f64, String> {
    let v = parse_finite_f64(raw, flag)?;
    if v < 0.0 {
        return Err(format!("{} must be >= 0.0", flag));
    }
    Ok(v)
}

fn run_build_db(args: &[String]) -> Result<(), String> {
    let mut genomad_db: Option<PathBuf> = None;
    let mut checkv_db: Option<PathBuf> = None;
    let mut hmm_path: Option<PathBuf> = None;
    let mut faa_path: Option<PathBuf> = None;
    let mut meta_path: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut mini = false;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_build_db_help();
                process::exit(0);
            }
            "--genomad-db" => {
                genomad_db = Some(PathBuf::from(next_arg(args, &mut i, "--genomad-db")?))
            }
            "--checkv-db" => {
                checkv_db = Some(PathBuf::from(next_arg(args, &mut i, "--checkv-db")?))
            }
            "--hmm" => hmm_path = Some(PathBuf::from(next_arg(args, &mut i, "--hmm")?)),
            "--faa" => faa_path = Some(PathBuf::from(next_arg(args, &mut i, "--faa")?)),
            "--metadata" => meta_path = Some(PathBuf::from(next_arg(args, &mut i, "--metadata")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--mini" => mini = true,
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads")?
            }
            other => return Err(format!("unknown option for build-db: {}", other)),
        }
        i += 1;
    }

    let out_path = output.ok_or("build-db requires -o/--output <PATH>")?;
    let mut db_inputs: Vec<&Path> = Vec::new();
    for opt in [&genomad_db, &checkv_db, &hmm_path, &faa_path, &meta_path] {
        if let Some(p) = opt.as_deref() {
            db_inputs.push(p);
        }
    }
    validate_io_paths(&db_inputs, &[out_path.as_path()])?;

    let t0 = std::time::Instant::now();
    let db = if let Some(dir) = genomad_db {
        MarkerDb::build_from_genomad_dir(&dir, mini, threads.max(1))?
    } else if let Some(dir) = checkv_db {
        MarkerDb::build_from_checkv_dir(&dir, threads.max(1))?
    } else if let Some(hp) = hmm_path {
        MarkerDb::build_from_hmm_path(&hp, threads.max(1))?
    } else if let Some(fp) = faa_path {
        MarkerDb::build_from_faa(&fp, meta_path.as_deref(), threads.max(1))?
    } else {
        return Err("build-db requires one of --genomad-db, --checkv-db, --hmm, or --faa".into());
    };
    db.save(&out_path)?;
    eprintln!(
        "[mge-scan-rs build-db] built {} ({} markers, {} residues, pssm={}) in {:.2}s",
        out_path.display(),
        db.len(),
        db.total_residues,
        db.has_pssm,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn parse_classify(args: &[String]) -> Result<ClassifyConfig, String> {
    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut marker_db: Option<PathBuf> = None;
    let mut mini_db = false;
    let mut seq_only = false;
    let mut faa: Option<PathBuf> = None;
    let mut gff: Option<PathBuf> = None;
    let mut tsv: Option<PathBuf> = None;
    let mut depths: Option<PathBuf> = None;
    let mut circular_ids: Option<PathBuf> = None;
    let mut markers_out: Option<PathBuf> = None;
    let mut provirus_out: Option<PathBuf> = None;
    let mut provirus_fasta: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut min_len = 1000usize;
    let mut min_provirus_contig = 10_000usize;
    let mut min_provirus_len = 5_000usize;
    let mut min_bitscore = 38.0f64;
    let mut max_evalue = 1e-3f64;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_classify_help();
                process::exit(0);
            }
            "-i" | "--input" => input = Some(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--marker-db" => {
                marker_db = Some(PathBuf::from(next_arg(args, &mut i, "--marker-db")?))
            }
            "--mini-db" => mini_db = true,
            "--seq-only" => seq_only = true,
            "--faa" => faa = Some(PathBuf::from(next_arg(args, &mut i, "--faa")?)),
            "--gff" => gff = Some(PathBuf::from(next_arg(args, &mut i, "--gff")?)),
            "--tsv" => tsv = Some(PathBuf::from(next_arg(args, &mut i, "--tsv")?)),
            "--depths" => depths = Some(PathBuf::from(next_arg(args, &mut i, "--depths")?)),
            "--circular-ids" => {
                circular_ids = Some(PathBuf::from(next_arg(args, &mut i, "--circular-ids")?))
            }
            "--markers-out" => {
                markers_out = Some(PathBuf::from(next_arg(args, &mut i, "--markers-out")?))
            }
            "--provirus-out" => {
                provirus_out = Some(PathBuf::from(next_arg(args, &mut i, "--provirus-out")?))
            }
            "--provirus-fasta" => {
                provirus_fasta = Some(PathBuf::from(next_arg(args, &mut i, "--provirus-fasta")?))
            }
            "--out-dir" => out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir")?)),
            "--min-len" => {
                min_len = next_arg(args, &mut i, "--min-len")?
                    .parse()
                    .map_err(|_| "invalid --min-len")?
            }
            "--min-provirus-contig" => {
                min_provirus_contig = next_arg(args, &mut i, "--min-provirus-contig")?
                    .parse()
                    .map_err(|_| "invalid --min-provirus-contig")?
            }
            "--min-provirus-len" => {
                min_provirus_len = next_arg(args, &mut i, "--min-provirus-len")?
                    .parse()
                    .map_err(|_| "invalid --min-provirus-len")?
            }
            "--min-bitscore" => {
                min_bitscore =
                    parse_finite_f64(&next_arg(args, &mut i, "--min-bitscore")?, "--min-bitscore")?;
            }
            "--max-evalue" => {
                max_evalue = parse_nonneg_finite_f64(
                    &next_arg(args, &mut i, "--max-evalue")?,
                    "--max-evalue",
                )?;
            }
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads")?
            }
            other => return Err(format!("unknown option for classify: {}", other)),
        }
        i += 1;
    }

    Ok(ClassifyConfig {
        input: input.ok_or("classify requires --input <PATH>")?,
        output: output.ok_or("classify requires --output <PATH>")?,
        marker_db,
        mini_db,
        seq_only,
        faa,
        gff,
        tsv,
        depths,
        circular_ids,
        markers_out,
        provirus_out,
        provirus_fasta,
        out_dir,
        min_len,
        min_provirus_contig,
        min_provirus_len,
        min_bitscore,
        max_evalue,
        threads: threads.max(1),
    })
}

fn parse_checkv(args: &[String]) -> Result<CheckvConfig, String> {
    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut checkv_db: Option<PathBuf> = None;
    let mut faa: Option<PathBuf> = None;
    let mut circular_ids: Option<PathBuf> = None;
    let mut provirus_fasta: Option<PathBuf> = None;
    let mut contamination_out: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut min_len = 500usize;
    let mut min_bitscore = 20.0f64;
    let mut max_evalue = 1e-3f64;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_checkv_help();
                process::exit(0);
            }
            "-i" | "--input" => input = Some(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--checkv-db" => {
                checkv_db = Some(PathBuf::from(next_arg(args, &mut i, "--checkv-db")?))
            }
            "--faa" => faa = Some(PathBuf::from(next_arg(args, &mut i, "--faa")?)),
            "--circular-ids" => {
                circular_ids = Some(PathBuf::from(next_arg(args, &mut i, "--circular-ids")?))
            }
            "--provirus-fasta" => {
                provirus_fasta = Some(PathBuf::from(next_arg(args, &mut i, "--provirus-fasta")?))
            }
            "--contamination-out" => {
                contamination_out =
                    Some(PathBuf::from(next_arg(args, &mut i, "--contamination-out")?))
            }
            "--out-dir" => out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir")?)),
            "--min-len" => {
                min_len = next_arg(args, &mut i, "--min-len")?
                    .parse()
                    .map_err(|_| "invalid --min-len")?
            }
            "--min-bitscore" => {
                min_bitscore =
                    parse_finite_f64(&next_arg(args, &mut i, "--min-bitscore")?, "--min-bitscore")?;
            }
            "--max-evalue" => {
                max_evalue = parse_nonneg_finite_f64(
                    &next_arg(args, &mut i, "--max-evalue")?,
                    "--max-evalue",
                )?;
            }
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads")?
            }
            other => return Err(format!("unknown option for checkv: {}", other)),
        }
        i += 1;
    }

    let out_resolved = match (output, &out_dir) {
        (Some(o), _) => o,
        (None, Some(d)) => d.join("quality_summary.tsv"),
        (None, None) => return Err("checkv requires --output <PATH> or --out-dir <DIR>".into()),
    };

    Ok(CheckvConfig {
        input: input.ok_or("checkv requires --input <PATH>")?,
        output: out_resolved,
        checkv_db: checkv_db.ok_or("checkv requires --checkv-db <PATH>")?,
        faa,
        circular_ids,
        provirus_fasta,
        contamination_out,
        out_dir,
        min_len,
        min_bitscore,
        max_evalue,
        threads: threads.max(1),
    })
}

fn parse_islands(args: &[String]) -> Result<IslandConfig, String> {
    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut gff: Option<PathBuf> = None;
    let mut tsv: Option<PathBuf> = None;
    let mut format = IslandFormat::Tsv;
    let mut window = 8000usize;
    let mut step = 1000usize;
    let mut min_island_len = 8000usize;
    let mut min_contig_len = 16000usize;
    let mut z_thresh = 1.5f64;
    let mut min_delta = 35.0f64;
    let mut require_mobility = true;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_islands_help();
                process::exit(0);
            }
            "-i" | "--input" => input = Some(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--gff" => gff = Some(PathBuf::from(next_arg(args, &mut i, "--gff")?)),
            "--tsv" => tsv = Some(PathBuf::from(next_arg(args, &mut i, "--tsv")?)),
            "--format" => {
                let f = next_arg(args, &mut i, "--format")?.to_ascii_lowercase();
                format = match f.as_str() {
                    "tsv" => IslandFormat::Tsv,
                    "bed" => IslandFormat::Bed,
                    "gff" | "gff3" => IslandFormat::Gff3,
                    _ => return Err(format!("invalid --format: {}", f)),
                };
            }
            "--window" => {
                window = next_arg(args, &mut i, "--window")?
                    .parse()
                    .map_err(|_| "invalid --window")?
            }
            "--step" => {
                step = next_arg(args, &mut i, "--step")?
                    .parse()
                    .map_err(|_| "invalid --step")?
            }
            "--min-island" => {
                min_island_len = next_arg(args, &mut i, "--min-island")?
                    .parse()
                    .map_err(|_| "invalid --min-island")?
            }
            "--min-contig" => {
                min_contig_len = next_arg(args, &mut i, "--min-contig")?
                    .parse()
                    .map_err(|_| "invalid --min-contig")?
            }
            "--z-thresh" => {
                z_thresh = parse_finite_f64(&next_arg(args, &mut i, "--z-thresh")?, "--z-thresh")?;
            }
            "--min-delta" => {
                min_delta =
                    parse_nonneg_finite_f64(&next_arg(args, &mut i, "--min-delta")?, "--min-delta")?;
            }
            "--no-require-mobility" => require_mobility = false,
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads")?
            }
            other => return Err(format!("unknown option for islands: {}", other)),
        }
        i += 1;
    }

    Ok(IslandConfig {
        input: input.ok_or("islands requires --input <PATH>")?,
        output: output.ok_or("islands requires --output <PATH>")?,
        gff,
        tsv,
        format,
        window,
        step,
        min_island_len,
        min_contig_len,
        z_thresh,
        min_delta,
        require_mobility,
        threads: threads.max(1),
    })
}

fn parse_integrons(args: &[String]) -> Result<IntegronConfig, String> {
    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut summary_out: Option<PathBuf> = None;
    let mut attc_out: Option<PathBuf> = None;
    let mut gff: Option<PathBuf> = None;
    let mut tsv: Option<PathBuf> = None;
    let mut max_dist = 4000usize;
    let mut calin_threshold = 2usize;
    let mut max_evalue = 1e-2f64;
    let mut min_len = 200usize;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_integrons_help();
                process::exit(0);
            }
            "-i" | "--input" => input = Some(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--summary" => {
                summary_out = Some(PathBuf::from(next_arg(args, &mut i, "--summary")?))
            }
            "--attc-out" => attc_out = Some(PathBuf::from(next_arg(args, &mut i, "--attc-out")?)),
            "--gff" => gff = Some(PathBuf::from(next_arg(args, &mut i, "--gff")?)),
            "--tsv" => tsv = Some(PathBuf::from(next_arg(args, &mut i, "--tsv")?)),
            "--max-dist" => {
                max_dist = next_arg(args, &mut i, "--max-dist")?
                    .parse()
                    .map_err(|_| "invalid --max-dist")?
            }
            "--calin-threshold" => {
                calin_threshold = next_arg(args, &mut i, "--calin-threshold")?
                    .parse()
                    .map_err(|_| "invalid --calin-threshold")?
            }
            "--evalue" => {
                max_evalue =
                    parse_nonneg_finite_f64(&next_arg(args, &mut i, "--evalue")?, "--evalue")?;
            }
            "--min-len" => {
                min_len = next_arg(args, &mut i, "--min-len")?
                    .parse()
                    .map_err(|_| "invalid --min-len")?
            }
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads")?
            }
            other => return Err(format!("unknown option for integrons: {}", other)),
        }
        i += 1;
    }

    Ok(IntegronConfig {
        input: input.ok_or("integrons requires --input <PATH>")?,
        output: output.ok_or("integrons requires --output <PATH>")?,
        summary_out,
        attc_out,
        gff,
        tsv,
        max_dist,
        calin_threshold,
        max_evalue,
        min_len,
        threads: threads.max(1),
    })
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    let res = match args[1].as_str() {
        "-h" | "--help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("mge-scan-rs 0.2.0");
            Ok(())
        }
        "build-db" => run_build_db(&args[2..]),
        "classify" => parse_classify(&args[2..]).and_then(|c| run_classify(&c)),
        "checkv" => parse_checkv(&args[2..]).and_then(|c| run_checkv(&c)),
        "islands" => parse_islands(&args[2..]).and_then(|c| run_islands(&c)),
        "integrons" => parse_integrons(&args[2..]).and_then(|c| run_integrons(&c)),
        other => {
            eprintln!("[ERROR] unknown subcommand: {}", other);
            print_usage();
            process::exit(1);
        }
    };

    if let Err(e) = res {
        eprintln!("[ERROR] {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use crate::classify::{classify_single_sequence, MgeClass};
    use crate::fasta::{revcomp, FastaStream};
    use crate::features::{
        classify_gene_hallmark, detect_terminal_repeats, GeneHallmarkClass, Topology,
    };
    use crate::gff::{parse_bakta_tsv, parse_gff3, DepthTable, GeneRecord};
    use crate::integrons::{detect_integrons_on_contig, scan_attc_sites, IntegronType};
    use crate::islands::detect_islands_on_contig;
    use crate::orf::call_orfs;
    use std::fs;

    /// Deterministic xorshift64 pseudo-random DNA generator with target GC fraction.
    fn gen_dna(len: usize, gc: f64, seed: u64) -> Vec<u8> {
        let mut x = seed.max(1);
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let u = (x as f64) / (u64::MAX as f64);
            let b = if u < gc * 0.5 {
                b'G'
            } else if u < gc {
                b'C'
            } else if u < gc + (1.0 - gc) * 0.5 {
                b'A'
            } else {
                b'T'
            };
            out.push(b);
        }
        out
    }

    /// Generates a stop-free synthetic bacterial coding sequence of `n_codons` with RBS + ATG + TAA.
    fn gen_coding_orf(n_codons: usize, gc: f64, seed: u64) -> Vec<u8> {
        let mut x = seed.max(1);
        let mut out = Vec::with_capacity(n_codons * 3 + 18);
        out.extend_from_slice(b"AGGAGGAAAAAA");
        out.extend_from_slice(b"ATG");
        for _ in 1..n_codons.saturating_sub(1) {
            loop {
                let mut codon = [0u8; 3];
                for pos in 0..3 {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    let u = (x as f64) / (u64::MAX as f64);
                    // Apply slight RNY coding periodicity (purine bias at pos 0).
                    let b = if pos == 0 {
                        if u < 0.35 {
                            b'G'
                        } else if u < 0.65 {
                            b'A'
                        } else if u < 0.85 {
                            b'C'
                        } else {
                            b'T'
                        }
                    } else if u < gc * 0.5 {
                        b'G'
                    } else if u < gc {
                        b'C'
                    } else if u < gc + (1.0 - gc) * 0.5 {
                        b'A'
                    } else {
                        b'T'
                    };
                    codon[pos] = b;
                }
                if &codon != b"TAA" && &codon != b"TAG" && &codon != b"TGA" {
                    out.extend_from_slice(&codon);
                    break;
                }
            }
        }
        out.extend_from_slice(b"TAA");
        out
    }

    #[test]
    fn test_dtr_and_itr_topology_detection() {
        let repeat = b"ACGTTGCATCGATCCGATAGCTAGCTGATCGATCGTAGCTA";
        let core = gen_dna(5000, 0.50, 101);

        let mut dtr_seq = Vec::new();
        dtr_seq.extend_from_slice(repeat);
        dtr_seq.extend_from_slice(&core);
        dtr_seq.extend_from_slice(repeat);
        let (topo, k) = detect_terminal_repeats(&dtr_seq);
        assert_eq!(topo, Topology::Dtr);
        assert!(k >= repeat.len());

        let mut itr_seq = Vec::new();
        itr_seq.extend_from_slice(repeat);
        itr_seq.extend_from_slice(&core);
        itr_seq.extend_from_slice(&revcomp(repeat));
        let (topo_i, ki) = detect_terminal_repeats(&itr_seq);
        assert_eq!(topo_i, Topology::Itr);
        assert!(ki >= repeat.len());

        // Homopolymer repeat must be rejected.
        let mut poly_a = vec![b'A'; 40];
        poly_a.extend_from_slice(&core);
        poly_a.extend_from_slice(&vec![b'A'; 40]);
        let (topo_p, _) = detect_terminal_repeats(&poly_a);
        assert_eq!(topo_p, Topology::NoTerminalRepeats);
    }

    #[test]
    fn test_hallmark_word_boundary_precision() {
        let make_gene = |gene: &str, product: &str| GeneRecord {
            start: 1,
            end: 900,
            strand: 1,
            id: "g1".to_string(),
            gene: gene.to_string(),
            product: product.to_string(),
            ftype: "CDS".to_string(),
        };

        // True hallmarks.
        assert_eq!(
            classify_gene_hallmark(&make_gene("", "Phage major capsid protein")),
            GeneHallmarkClass::VirusStrong
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("repA", "Plasmid replication initiator protein")),
            GeneHallmarkClass::PlasmidStrong
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("rpoB", "DNA-directed RNA polymerase subunit beta")),
            GeneHallmarkClass::Chromosome
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("intI1", "Class 1 integron integrase IntI1")),
            GeneHallmarkClass::IntegronIntegrase
        );

        // False-positive traps caught by token boundary matching.
        assert_eq!(
            classify_gene_hallmark(&make_gene("radD", "DNA repair helicase RadD")),
            GeneHallmarkClass::Neutral
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("lysE", "Lysine transporter LysE")),
            GeneHallmarkClass::Neutral
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("", "Paraquat-inducible protein A")),
            GeneHallmarkClass::Neutral
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("", "Mycothiol S-conjugate amidase")),
            GeneHallmarkClass::Neutral
        );
        assert_eq!(
            classify_gene_hallmark(&make_gene("parB", "putative chromosome-partitioning protein ParB")),
            GeneHallmarkClass::Chromosome
        );
    }

    #[test]
    fn test_orf_caller_and_phage_vs_plasmid_vs_chromosome_classification() {
        // 1. Unidirectional compact DTR phage genome with 14 ORFs on + strand.
        let mut phage_seq = Vec::new();
        let dtr = b"CGTACGTAGCTGATCGTAGCTAGCTGATCGATACGTCGTA";
        phage_seq.extend_from_slice(dtr);
        for g in 0..14 {
            phage_seq.extend_from_slice(&gen_coding_orf(180, 0.48, 200 + g as u64));
        }
        phage_seq.extend_from_slice(dtr);

        let orfs = call_orfs(&phage_seq);
        assert!(orfs.len() >= 10, "expected >= 10 phage ORFs, got {}", orfs.len());
        let (p_cls, _) = classify_single_sequence("sim_phage", &phage_seq, None, None);
        assert_eq!(p_cls.topology, Topology::Dtr);
        assert_eq!(
            p_cls.classification,
            MgeClass::Virus,
            "expected virus classification, got {:?} (c={:.3} p={:.3} v={:.3})",
            p_cls.classification,
            p_cls.chromosome_score,
            p_cls.plasmid_score,
            p_cls.virus_score
        );

        // 2. Multi-copy annotated plasmid with repA/mobA/traA + DTR + 4x depth.
        let mut plas_seq = Vec::new();
        plas_seq.extend_from_slice(dtr);
        let mut plas_genes = Vec::new();
        let mut pos = dtr.len() + 1;
        let plas_prods = [
            ("repA", "Plasmid replication initiator protein"),
            ("mobA", "Mobilization relaxase protein MobA"),
            ("traA", "Conjugative transfer protein TraA"),
            ("parA", "Plasmid partitioning protein ParA"),
            ("", "hypothetical protein"),
            ("", "hypothetical protein"),
        ];
        for (idx, (gn, pr)) in plas_prods.iter().enumerate() {
            let orf = gen_coding_orf(200, 0.45, 500 + idx as u64);
            let s = pos + 12;
            let e = pos + orf.len() - 1;
            plas_genes.push(GeneRecord {
                start: s,
                end: e,
                strand: if idx % 2 == 0 { 1 } else { -1 },
                id: format!("p_{}", idx),
                gene: gn.to_string(),
                product: pr.to_string(),
                ftype: "CDS".to_string(),
            });
            plas_seq.extend_from_slice(&orf);
            plas_seq.extend_from_slice(&gen_dna(220, 0.42, 700 + idx as u64));
            pos = plas_seq.len() + 1;
        }
        plas_seq.extend_from_slice(dtr);
        let (pl_cls, _) =
            classify_single_sequence("sim_plasmid", &plas_seq, Some(&plas_genes), Some(4.5));
        assert_eq!(
            pl_cls.classification,
            MgeClass::Plasmid,
            "expected plasmid classification, got {:?} (c={:.3} p={:.3} v={:.3})",
            pl_cls.classification,
            pl_cls.chromosome_score,
            pl_cls.plasmid_score,
            pl_cls.virus_score
        );
        assert!(pl_cls.n_plasmid_hallmarks >= 3);

        // 3. Chromosomal contig with housekeeping genes & mixed strands.
        let mut chr_seq = Vec::new();
        let mut chr_genes = Vec::new();
        let chr_prods = [
            ("rpoB", "DNA-directed RNA polymerase subunit beta"),
            ("gyrA", "DNA gyrase subunit A"),
            ("recA", "Protein RecA"),
            ("dnaA", "Chromosomal replication initiator protein DnaA"),
            ("rpsA", "30S ribosomal protein S1"),
            ("rplB", "50S ribosomal protein L2"),
            ("fusA", "Elongation factor G"),
            ("atpA", "ATP synthase subunit alpha"),
        ];
        for (idx, (gn, pr)) in chr_prods.iter().enumerate() {
            let mut orf = gen_coding_orf(360, 0.55, 900 + idx as u64);
            let strand = if idx % 2 == 0 { 1 } else { -1 };
            if strand == -1 {
                orf = revcomp(&orf);
            }
            let s = chr_seq.len() + 1;
            chr_seq.extend_from_slice(&orf);
            let e = chr_seq.len();
            chr_genes.push(GeneRecord {
                start: s,
                end: e,
                strand,
                id: format!("c_{}", idx),
                gene: gn.to_string(),
                product: pr.to_string(),
                ftype: "CDS".to_string(),
            });
            chr_seq.extend_from_slice(&gen_dna(70, 0.55, 1100 + idx as u64));
        }
        let (c_cls, _) =
            classify_single_sequence("sim_chrom", &chr_seq, Some(&chr_genes), Some(1.0));
        assert_eq!(c_cls.classification, MgeClass::Chromosome);
        assert!(c_cls.chromosome_score > 0.95);
    }

    #[test]
    fn test_provirus_host_flank_trimming() {
        // Construct a 32 kb bacterial chromosome with an embedded 10 kb prophage in the middle.
        let mut seq = Vec::new();
        let mut genes = Vec::new();

        // Left host flank: 10 housekeeping/neutral genes on alternating strands (GC 0.62).
        for i in 0..10 {
            let mut orf = gen_coding_orf(340, 0.62, 100 + i as u64);
            let strand = if i % 2 == 0 { 1 } else { -1 };
            if strand == -1 {
                orf = revcomp(&orf);
            }
            let s = seq.len() + 1;
            seq.extend_from_slice(&orf);
            let e = seq.len();
            let (gn, pr) = if i == 2 {
                ("rpoB", "RNA polymerase subunit beta")
            } else if i == 6 {
                ("gyrA", "DNA gyrase subunit A")
            } else {
                ("", "ABC transporter")
            };
            genes.push(GeneRecord {
                start: s,
                end: e,
                strand,
                id: format!("hostL_{}", i),
                gene: gn.to_string(),
                product: pr.to_string(),
                ftype: "CDS".to_string(),
            });
            seq.extend_from_slice(&gen_dna(60, 0.62, 200 + i as u64));
        }

        let prophage_true_start = seq.len() + 1;
        // Embedded prophage: 14 unidirectional genes (GC 0.36) with phage hallmarks.
        let phage_prods = [
            "Phage integrase family protein",
            "hypothetical protein",
            "Terminase large subunit",
            "Portal protein",
            "Phage major capsid protein",
            "Head-tail connector protein",
            "Phage tail protein",
            "Tail tape measure protein",
            "Baseplate wedge protein",
            "Tail fiber protein",
            "Phage holin family protein",
            "Endolysin",
            "hypothetical protein",
            "Phage antirepressor protein",
        ];
        for (i, pr) in phage_prods.iter().enumerate() {
            let orf = gen_coding_orf(210, 0.36, 300 + i as u64);
            let s = seq.len() + 1;
            seq.extend_from_slice(&orf);
            let e = seq.len();
            genes.push(GeneRecord {
                start: s,
                end: e,
                strand: 1,
                id: format!("prophage_{}", i),
                gene: String::new(),
                product: pr.to_string(),
                ftype: "CDS".to_string(),
            });
            seq.extend_from_slice(&gen_dna(15, 0.36, 400 + i as u64));
        }
        let prophage_true_end = seq.len();

        // Right host flank: 10 genes on alternating strands (GC 0.62).
        for i in 0..10 {
            let mut orf = gen_coding_orf(340, 0.62, 500 + i as u64);
            let strand = if i % 2 == 0 { 1 } else { -1 };
            if strand == -1 {
                orf = revcomp(&orf);
            }
            let s = seq.len() + 1;
            seq.extend_from_slice(&orf);
            let e = seq.len();
            let (gn, pr) = if i == 3 {
                ("recA", "Protein RecA")
            } else if i == 7 {
                ("rpsB", "30S ribosomal protein S2")
            } else {
                ("", "Metabolic dehydrogenase")
            };
            genes.push(GeneRecord {
                start: s,
                end: e,
                strand,
                id: format!("hostR_{}", i),
                gene: gn.to_string(),
                product: pr.to_string(),
                ftype: "CDS".to_string(),
            });
            seq.extend_from_slice(&gen_dna(60, 0.62, 600 + i as u64));
        }

        let (_cls, proviruses) =
            classify_single_sequence("host_with_prophage", &seq, Some(&genes), Some(1.0));
        assert_eq!(proviruses.len(), 1, "expected 1 provirus, got {:?}", proviruses);
        let pv = &proviruses[0];
        assert!(pv.left_host_bp >= 8_000, "left flank trimmed: {}", pv.left_host_bp);
        assert!(pv.right_host_bp >= 8_000, "right flank trimmed: {}", pv.right_host_bp);
        assert!(pv.start.abs_diff(prophage_true_start) < 2500);
        assert!(pv.end.abs_diff(prophage_true_end) < 2500);
        assert!(pv.n_virus_hallmarks >= 6);
        assert_eq!(pv.n_host_hallmarks, 0);
    }

    #[test]
    fn test_karlin_delta_genomic_island_injection_recovery() {
        // Build a 100 kb host chromosome with distinct dinucleotide pattern vs a 14 kb foreign island at 45..59 kb.
        let mut host = Vec::with_capacity(100_000);
        let host_motif = b"GCTAGCCGAT"; // high GC/CG/GC bias
        let mut x = 42u64;
        for i in 0..100_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            if x % 5 < 3 {
                host.push(host_motif[i % host_motif.len()]);
            } else {
                host.push(b"ACGT"[(x as usize) & 3]);
            }
        }

        // Inject a 14 kb foreign genomic island with strongly shifted dinucleotide signature (A/T-rich + AA/TT/TA bias).
        let isl_start = 45_000usize;
        let isl_end = 59_000usize;
        let isl_motif = b"AATTATATAAGG";
        for i in isl_start..isl_end {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            if x % 5 < 3 {
                host[i] = isl_motif[(i - isl_start) % isl_motif.len()];
            } else {
                host[i] = b"AATT"[(x as usize) & 3];
            }
        }

        let genes = vec![GeneRecord {
            start: 47_500,
            end: 48_700,
            strand: 1,
            id: "mob_1".to_string(),
            gene: String::new(),
            product: "IS3 family transposase".to_string(),
            ftype: "CDS".to_string(),
        }];

        let islands = detect_islands_on_contig(
            "chrom_100kb",
            &host,
            Some(&genes),
            8000,
            1000,
            8000,
            1.5,
            35.0,
            true,
        );
        assert_eq!(islands.len(), 1, "expected 1 injected island, got {:?}", islands);
        let gi = &islands[0];
        assert!(gi.start <= 48_000 && gi.end >= 56_000, "island coords {:?}", gi);
        assert_eq!(gi.n_mobility, 1);
        assert!(gi.max_z >= 1.5);
    }

    #[test]
    fn test_attc_palindrome_scanner_and_integron_clustering() {
        // Construct a canonical 76 bp attC site:
        // R'' (GTCTAAC) + spacer (4 bp: CGAT) + L'' (CGAAGTC) + inner hairpin (32 bp) + L' (GACTTCG) + spacer (5 bp: ATCGA) + R' (GTTAGAC)
        let rpp = b"GTCTAAC";
        let sp1 = b"CGAT";
        let lpp = b"CGAAGTC";
        let inner_left = b"GCTAGCATGCTGA";
        let apical = b"TAGCAT";
        let inner_right = revcomp(inner_left);
        let lp = revcomp(lpp);
        let sp2 = b"ATCGA";
        let rp = revcomp(rpp);

        let mut attc_site = Vec::new();
        attc_site.extend_from_slice(rpp);
        attc_site.extend_from_slice(sp1);
        attc_site.extend_from_slice(lpp);
        attc_site.extend_from_slice(inner_left);
        attc_site.extend_from_slice(apical);
        attc_site.extend_from_slice(&inner_right);
        attc_site.extend_from_slice(&lp);
        attc_site.extend_from_slice(sp2);
        attc_site.extend_from_slice(&rp);
        assert!((55..=140).contains(&attc_site.len()));

        // Embed 2 attC sites 900 bp apart (1 forward, 1 reverse-complement) + upstream intI1 gene -> complete integron!
        let mut contig = gen_dna(2000, 0.50, 777);
        let attc1_pos = contig.len();
        contig.extend_from_slice(&attc_site);
        contig.extend_from_slice(&gen_dna(900, 0.50, 888));
        let attc2_pos = contig.len();
        contig.extend_from_slice(&revcomp(&attc_site));
        contig.extend_from_slice(&gen_dna(2000, 0.50, 999));

        let raw_hits = scan_attc_sites(&contig, 1e-2);
        assert_eq!(raw_hits.len(), 2, "expected 2 attC hits, got {:?}", raw_hits);
        assert_eq!(raw_hits[0].start, attc1_pos + 1);
        assert_eq!(raw_hits[0].end, attc1_pos + attc_site.len());
        assert_eq!(raw_hits[1].start, attc2_pos + 1);
        assert_eq!(raw_hits[1].end, attc2_pos + attc_site.len());

        // Without intI -> CALIN array.
        let calin_res = detect_integrons_on_contig("c_calin", &contig, None, 4000, 2, 1e-2);
        assert_eq!(calin_res.n_calin, 1);
        assert_eq!(calin_res.n_complete, 0);
        assert_eq!(calin_res.arrays[0].integron_type, IntegronType::Calin);

        // With nearby intI1 -> complete integron.
        let genes = vec![GeneRecord {
            start: 600,
            end: 1600,
            strand: -1,
            id: "intI1_gene".to_string(),
            gene: "intI1".to_string(),
            product: "Class 1 integron integrase IntI1".to_string(),
            ftype: "CDS".to_string(),
        }];
        let comp_res = detect_integrons_on_contig("c_comp", &contig, Some(&genes), 4000, 2, 1e-2);
        assert_eq!(comp_res.n_complete, 1);
        assert_eq!(comp_res.n_calin, 0);
        assert_eq!(comp_res.arrays[0].integron_type, IntegronType::Complete);
        assert_eq!(comp_res.arrays[0].elements.len(), 3); // intI1 + 2 attC
    }

    #[test]
    fn test_gff3_bakta_tsv_and_depths_parsers() {
        let dir = std::env::temp_dir().join("mge_scan_rs_test_parsers");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let gff_path = dir.join("ann.gff3");
        fs::write(
            &gff_path,
            "##gff-version 3\n\
             ctg1\tPyrodigal\tCDS\t10\t900\t.\t+\t0\tID=g1;gene=repA;product=Plasmid%20replication%20initiator\n\
             ctg1\tPyrodigal\tCDS\t1000\t1800\t.\t-\t0\tID=g2;product=Phage major capsid protein\n\
             ##FASTA\n>ctg1\nACGT\n",
        )
        .unwrap();
        let gff_map = parse_gff3(&gff_path).unwrap();
        assert_eq!(gff_map["ctg1"].len(), 2);
        assert_eq!(gff_map["ctg1"][0].gene, "repA");
        assert_eq!(gff_map["ctg1"][0].product, "Plasmid replication initiator");
        assert_eq!(gff_map["ctg1"][1].strand, -1);

        let tsv_path = dir.join("ann.tsv");
        fs::write(
            &tsv_path,
            "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n\
             ctg1\tcds\t10\t900\t+\tL1\trepA\tPlasmid replication initiator\tSO:0001217\n",
        )
        .unwrap();
        let tsv_map = parse_bakta_tsv(&tsv_path).unwrap();
        assert_eq!(tsv_map["ctg1"].len(), 1);
        assert_eq!(tsv_map["ctg1"][0].id, "L1");

        let dep_path = dir.join("depths.txt");
        fs::write(
            &dep_path,
            "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var\n\
             c1\t10000\t10.0\t10.0\t5.0\n\
             c2\t12000\t12.0\t12.0\t6.0\n\
             p1\t5000\t55.0\t55.0\t20.0\n",
        )
        .unwrap();
        let dt = DepthTable::parse(&dep_path).unwrap();
        assert!((dt.median_baseline - 12.0).abs() < 1e-6);
        assert!((dt.ratio("p1").unwrap() - (55.0 / 12.0)).abs() < 1e-4);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_fasta_streaming_min_len_filter() {
        let dir = std::env::temp_dir().join("mge_scan_rs_test_fasta");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fa_path = dir.join("contigs.fa");
        fs::write(
            &fa_path,
            ">short_c\nACGTACGT\n>long_c desc here\nACGTACGTACGTACGT\nACGTACGT\n",
        )
        .unwrap();

        let mut st = FastaStream::open(&fa_path, 20).unwrap();
        let b1 = st.next_batch(10, 1024).unwrap();
        assert_eq!(b1.len(), 1);
        assert_eq!(b1[0].id, "long_c");
        assert_eq!(b1[0].seq.len(), 24);
        assert_eq!(st.total_seen, 2);
        assert_eq!(st.total_kept, 1);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_sequence_only_is_tir_genomic_island_recovery() {
        // 80 kb structured host chromosome with an injected 12 kb foreign island containing a 18 bp IS-TIR pair.
        let mut host = Vec::with_capacity(80_000);
        let host_motif = b"CGTGCGCCGATG";
        let mut x = 1337u64;
        for i in 0..80_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            if x % 5 < 3 {
                host.push(host_motif[i % host_motif.len()]);
            } else {
                host.push(b"GCAT"[(x as usize) & 3]);
            }
        }
        let isl_start = 34_000usize;
        let isl_end = 46_000usize;
        let isl_motif = b"AATTATATAAGG";
        for i in isl_start..isl_end {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            if x % 5 < 3 {
                host[i] = isl_motif[(i - isl_start) % isl_motif.len()];
            } else {
                host[i] = b"AATT"[(x as usize) & 3];
            }
        }

        // Embed an IS element (18 bp TIR separated by 1200 bp) inside the island.
        let tir = b"CGTAGCTGATCGATGCTA";
        let rc_tir = revcomp(tir);
        host[37_000..37_000 + tir.len()].copy_from_slice(tir);
        host[38_200..38_200 + rc_tir.len()].copy_from_slice(&rc_tir);

        let islands = detect_islands_on_contig(
            "seq_only_chrom",
            &host,
            None,
            8000,
            1000,
            8000,
            1.5,
            35.0,
            true,
        );
        assert_eq!(islands.len(), 1, "expected 1 sequence-only island, got {:?}", islands);
        assert!(islands[0].n_is_tir >= 1, "expected IS-TIR motif detection");
        assert!(islands[0].gc_diff < -0.15);
    }

    #[test]
    fn test_subcommand_runners_and_output_headers() {
        let dir = std::env::temp_dir().join("mge_scan_rs_test_runners");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let fa = dir.join("mini.fa");
        let dtr = b"ACGTTGCATCGATCCGATAGCTAGCTGATCGATCGTAGCTA";
        let mut phage = Vec::new();
        phage.extend_from_slice(dtr);
        for g in 0..8 {
            phage.extend_from_slice(&gen_coding_orf(160, 0.48, 3000 + g as u64));
        }
        phage.extend_from_slice(dtr);
        let fa_str = format!(">phage1\n{}\n", String::from_utf8(phage).unwrap());
        fs::write(&fa, fa_str).unwrap();

        let cls_out = dir.join("genomad_summary.tsv");
        let cls_dir = dir.join("genomad_dir");
        crate::classify::run_classify(&crate::classify::ClassifyConfig {
            input: fa.clone(),
            output: cls_out.clone(),
            marker_db: None,
            mini_db: false,
            seq_only: false,
            faa: None,
            gff: None,
            tsv: None,
            depths: None,
            circular_ids: None,
            markers_out: None,
            provirus_out: None,
            provirus_fasta: None,
            out_dir: Some(cls_dir.clone()),
            min_len: 1000,
            min_provirus_contig: 10_000,
            min_provirus_len: 5_000,
            min_bitscore: 38.0,
            max_evalue: 1e-3,
            threads: 2,
        })
        .unwrap();
        let cls_txt = fs::read_to_string(&cls_out).unwrap();
        assert!(cls_txt.starts_with(
            "seq_name\tlength\ttopology\tn_genes\tgenetic_code\tn_virus_markers\tn_virus_hallmarks\t"
        ));
        assert!(cls_txt.contains("phage1\t"));
        assert!(cls_txt.contains("\tDTR\t"));
        assert!(cls_dir.join("virus_summary.tsv").exists());
        assert!(cls_dir.join("plasmid_summary.tsv").exists());
        assert!(cls_dir.join("provirus.tsv").exists());

        let isl_bed = dir.join("islands.bed");
        crate::islands::run_islands(&crate::islands::IslandConfig {
            input: fa.clone(),
            output: isl_bed.clone(),
            gff: None,
            tsv: None,
            format: crate::islands::IslandFormat::Bed,
            window: 8000,
            step: 1000,
            min_island_len: 8000,
            min_contig_len: 16000,
            z_thresh: 1.5,
            min_delta: 35.0,
            require_mobility: true,
            threads: 2,
        })
        .unwrap();
        assert!(isl_bed.exists());

        let int_out = dir.join("integrons.tsv");
        let int_sum = dir.join("summary.tsv");
        crate::integrons::run_integrons(&crate::integrons::IntegronConfig {
            input: fa.clone(),
            output: int_out.clone(),
            summary_out: Some(int_sum.clone()),
            attc_out: None,
            gff: None,
            tsv: None,
            max_dist: 4000,
            calin_threshold: 2,
            max_evalue: 1e-2,
            min_len: 200,
            threads: 2,
        })
        .unwrap();
        let int_txt = fs::read_to_string(&int_out).unwrap();
        assert!(int_txt.starts_with("ID_integron\tID_replicon\telement\t"));
        let sum_txt = fs::read_to_string(&int_sum).unwrap();
        assert!(sum_txt.starts_with("ID_replicon\tCALIN\tcomplete\tIn0\ttopology\tsize\n"));
        assert!(sum_txt.contains("phage1\t"));

        let _ = fs::remove_dir_all(&dir);
    }

    /// Back-translates an uppercase amino-acid sequence into a natural ~48% GC bacterial ORF
    /// with upstream Shine-Dalgarno RBS (`AGGAGG`) and trailing `TAA` stop codon.
    fn aa_to_orf_dna(aa: &[u8]) -> Vec<u8> {
        let mut dna = Vec::with_capacity(aa.len() * 3 + 24);
        dna.extend_from_slice(b"TTAAAGGAGGTAAT");
        for (i, &res) in aa.iter().enumerate() {
            let codon: &[u8; 3] = if i == 0 {
                b"ATG"
            } else {
                match res {
                    b'A' => b"GCT",
                    b'C' => b"TGC",
                    b'D' => b"GAT",
                    b'E' => b"GAA",
                    b'F' => b"TTT",
                    b'G' => b"GGT",
                    b'H' => b"CAT",
                    b'I' => b"ATT",
                    b'K' => b"AAA",
                    b'L' => b"TTA",
                    b'M' => b"ATG",
                    b'N' => b"AAT",
                    b'P' => b"CCT",
                    b'Q' => b"CAA",
                    b'R' => b"CGT",
                    b'S' => b"TCA",
                    b'T' => b"ACT",
                    b'V' => b"GTT",
                    b'W' => b"TGG",
                    b'Y' => b"TAT",
                    _ => b"GCT",
                }
            };
            dna.extend_from_slice(codon);
        }
        dna.extend_from_slice(b"TAATTAATCAGT");
        dna
    }

    fn gen_protein(len: usize, seed: u64) -> Vec<u8> {
        const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
        let mut x = seed.max(1);
        let mut out = Vec::with_capacity(len);
        out.push(b'M');
        for _ in 1..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push(AA[(x as usize) % 20]);
        }
        out
    }

    #[test]
    fn test_blosum62_symmetry_and_mgedb_roundtrip() {
        use crate::marker_db::{
            DbKind, MarkerDb, SearchWorkspace, SpecClass, BLOSUM62, FLAG_VIRUS_HALLMARK,
        };
        for i in 0..21 {
            for j in 0..21 {
                assert_eq!(BLOSUM62[i][j], BLOSUM62[j][i], "BLOSUM62 asymmetric at ({},{})", i, j);
            }
            if i < 20 {
                assert!(BLOSUM62[i][i] >= 4);
            }
        }

        let p_cap = gen_protein(140, 101);
        let p_term = gen_protein(150, 202);
        let db = MarkerDb::build_synthetic(
            DbKind::GeNomad,
            &[
                (
                    "GENOMAD.0001.VV",
                    "Major capsid protein",
                    &p_cap,
                    0.0,
                    0.0,
                    1.0,
                    FLAG_VIRUS_HALLMARK,
                    SpecClass::Vv,
                    0.0,
                    0.0,
                ),
                (
                    "GENOMAD.0002.VV",
                    "Terminase large subunit",
                    &p_term,
                    0.0,
                    0.0,
                    1.0,
                    FLAG_VIRUS_HALLMARK,
                    SpecClass::Vv,
                    0.0,
                    0.0,
                ),
            ],
        )
        .unwrap();

        let dir = std::env::temp_dir().join("mge_scan_rs_test_mgedb_rt");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let db_path = dir.join("test.mgedb");
        db.save(&db_path).unwrap();
        let loaded = MarkerDb::load(&db_path).unwrap();
        assert_eq!(loaded.len(), 2);
        assert_eq!(loaded.marker_name(0), "GENOMAD.0001.VV");
        assert_eq!(loaded.marker_desc(1), "Terminase large subunit");

        // Mutate ~10% of capsid residues to verify Murphy-11 spaced-seed recall + banded Gotoh alignment.
        let mut mutated = p_cap.clone();
        for pos in (10..mutated.len()).step_by(11) {
            mutated[pos] = if mutated[pos] == b'A' { b'S' } else { b'A' };
        }
        let mut ws = SearchWorkspace::new(loaded.len());
        let hit = loaded.search_protein(&mutated, 38.0, 1e-3, &mut ws).unwrap();
        assert_eq!(hit.marker_idx, 0);
        assert!(hit.bitscore > 120.0, "expected strong bitscore, got {}", hit.bitscore);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_marker_backed_viral_plasmid_chrom_classification() {
        use crate::classify::classify_single_sequence_with_markers;
        use crate::marker_db::{
            DbKind, MarkerDb, SpecClass, FLAG_CONJUGATION, FLAG_PLASMID_HALLMARK, FLAG_USCG,
            FLAG_VIRUS_HALLMARK,
        };

        let p_v1 = gen_protein(130, 11);
        let p_v2 = gen_protein(140, 12);
        let p_v3 = gen_protein(125, 13);
        let p_p1 = gen_protein(135, 21);
        let p_p2 = gen_protein(145, 22);
        let p_p3 = gen_protein(130, 23);
        let p_c1 = gen_protein(150, 31);
        let p_c2 = gen_protein(140, 32);
        let p_c3 = gen_protein(135, 33);

        let db = MarkerDb::build_synthetic(
            DbKind::GeNomad,
            &[
                ("V1", "Capsid", &p_v1, 0.0, 0.0, 1.0, FLAG_VIRUS_HALLMARK, SpecClass::Vv, 0.0, 0.0),
                ("V2", "Terminase", &p_v2, 0.0, 0.0, 1.0, FLAG_VIRUS_HALLMARK, SpecClass::Vv, 0.0, 0.0),
                ("V3", "Portal", &p_v3, 0.0, 0.0, 1.0, FLAG_VIRUS_HALLMARK, SpecClass::Vv, 0.0, 0.0),
                ("P1", "Relaxase", &p_p1, 0.0, 1.0, 0.0, FLAG_PLASMID_HALLMARK | FLAG_CONJUGATION, SpecClass::Pp, 0.0, 0.0),
                ("P2", "RepA", &p_p2, 0.0, 1.0, 0.0, FLAG_PLASMID_HALLMARK, SpecClass::Pp, 0.0, 0.0),
                ("P3", "VirB4 T4SS", &p_p3, 0.0, 1.0, 0.0, FLAG_CONJUGATION, SpecClass::Pp, 0.0, 0.0),
                ("C1", "RpsC", &p_c1, 1.0, 0.0, 0.0, FLAG_USCG, SpecClass::Cc, 0.0, 0.0),
                ("C2", "RplF", &p_c2, 1.0, 0.0, 0.0, FLAG_USCG, SpecClass::Cc, 0.0, 0.0),
                ("C3", "RpoB", &p_c3, 1.0, 0.0, 0.0, FLAG_USCG, SpecClass::Cc, 0.0, 0.0),
            ],
        )
        .unwrap();

        let mut virus_seq = Vec::new();
        for p in [&p_v1, &p_v2, &p_v3] {
            virus_seq.extend_from_slice(&aa_to_orf_dna(p));
        }
        let (v_cls, _) = classify_single_sequence_with_markers("v_ctg", &virus_seq, &db, 38.0, 1e-3);
        assert_eq!(v_cls.classification, MgeClass::Virus);
        assert_eq!(v_cls.n_virus_hallmarks, 3);
        assert!(v_cls.marker_virus_score > 0.99);

        let mut plas_seq = Vec::new();
        for p in [&p_p1, &p_p2, &p_p3] {
            plas_seq.extend_from_slice(&aa_to_orf_dna(p));
        }
        let (p_cls, _) = classify_single_sequence_with_markers("p_ctg", &plas_seq, &db, 38.0, 1e-3);
        assert_eq!(p_cls.classification, MgeClass::Plasmid);
        assert!(p_cls.n_plasmid_hallmarks >= 2);
        assert_eq!(p_cls.n_conjugation_markers, 2);
        assert!(p_cls.marker_plasmid_score > 0.99);

        let mut chrom_seq = Vec::new();
        for p in [&p_c1, &p_c2, &p_c3] {
            chrom_seq.extend_from_slice(&aa_to_orf_dna(p));
        }
        let (c_cls, _) = classify_single_sequence_with_markers("c_ctg", &chrom_seq, &db, 38.0, 1e-3);
        assert_eq!(c_cls.classification, MgeClass::Chromosome);
        assert_eq!(c_cls.n_uscg_markers, 3);
        assert!(c_cls.marker_chrom_score > 0.99);
    }

    #[test]
    fn test_checkv_dtr_complete_and_hmm_completeness() {
        use crate::checkv::{evaluate_checkv_contig, CheckvQuality};
        use crate::fasta::Contig;
        use crate::marker_db::{DbKind, MarkerDb, SearchWorkspace, SpecClass, FLAG_CHECKV_VIRAL};

        let p1 = gen_protein(140, 401);
        let p2 = gen_protein(140, 402);
        let p3 = gen_protein(140, 403);
        let db = MarkerDb::build_synthetic(
            DbKind::CheckV,
            &[
                ("VOG001", "Capsid", &p1, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 6000.0),
                ("VOG002", "Portal", &p2, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 6000.0),
                ("VOG003", "Terminase", &p3, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 6000.0),
            ],
        )
        .unwrap();

        let dtr = b"ACGTTGCATCGATCCGATAGCTAGCTGATCGATCGTAGCTA";
        let mut core = Vec::new();
        for p in [&p1, &p2, &p3] {
            core.extend_from_slice(&aa_to_orf_dna(p));
        }
        // Pad to ~3,000 bp (50% of 6,000 bp expected genome length).
        while core.len() < 3000 {
            core.extend_from_slice(&gen_coding_orf(120, 0.48, 500 + core.len() as u64));
        }

        // 1. DTR-closed genome -> Complete (100%).
        let mut closed = Vec::new();
        closed.extend_from_slice(dtr);
        closed.extend_from_slice(&core);
        closed.extend_from_slice(dtr);
        let mut ws = SearchWorkspace::new(db.len());
        let res_dtr = evaluate_checkv_contig(
            &Contig { id: "dtr_phage".into(), seq: closed },
            &db,
            None,
            false,
            20.0,
            1e-3,
            &mut ws,
        );
        assert_eq!(res_dtr.checkv_quality, CheckvQuality::Complete);
        assert_eq!(res_dtr.completeness, Some(100.0));
        assert_eq!(res_dtr.topology, "DTR");
        assert_eq!(res_dtr.viral_genes, 3);

        // 2. Linear 3 kb fragment of 6 kb expected genome -> Medium-quality (~50%).
        let res_lin = evaluate_checkv_contig(
            &Contig { id: "lin_phage".into(), seq: core },
            &db,
            None,
            false,
            20.0,
            1e-3,
            &mut ws,
        );
        assert_eq!(res_lin.checkv_quality, CheckvQuality::MediumQuality);
        let comp = res_lin.completeness.unwrap();
        assert!(comp >= 45.0 && comp <= 65.0, "expected ~50% completeness, got {}", comp);
    }

    #[test]
    fn test_checkv_provirus_host_flank_trimming() {
        use crate::checkv::evaluate_checkv_contig;
        use crate::fasta::Contig;
        use crate::marker_db::{
            DbKind, MarkerDb, SearchWorkspace, SpecClass, FLAG_CHECKV_MICROBIAL, FLAG_CHECKV_VIRAL,
        };

        let h1 = gen_protein(160, 601);
        let h2 = gen_protein(160, 602);
        let h3 = gen_protein(160, 603);
        let h4 = gen_protein(160, 604);
        let v1 = gen_protein(160, 701);
        let v2 = gen_protein(160, 702);
        let v3 = gen_protein(160, 703);
        let v4 = gen_protein(160, 704);

        let db = MarkerDb::build_synthetic(
            DbKind::CheckV,
            &[
                ("H1", "Host1", &h1, 1.0, 0.0, 0.0, FLAG_CHECKV_MICROBIAL, SpecClass::Cc, 25.0, 0.0),
                ("H2", "Host2", &h2, 1.0, 0.0, 0.0, FLAG_CHECKV_MICROBIAL, SpecClass::Cc, 25.0, 0.0),
                ("H3", "Host3", &h3, 1.0, 0.0, 0.0, FLAG_CHECKV_MICROBIAL, SpecClass::Cc, 25.0, 0.0),
                ("H4", "Host4", &h4, 1.0, 0.0, 0.0, FLAG_CHECKV_MICROBIAL, SpecClass::Cc, 25.0, 0.0),
                ("V1", "Vir1", &v1, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 4000.0),
                ("V2", "Vir2", &v2, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 4000.0),
                ("V3", "Vir3", &v3, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 4000.0),
                ("V4", "Vir4", &v4, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 4000.0),
            ],
        )
        .unwrap();

        // Build host(H1,H2) + provirus(V1,V2,V3,V4) + host(H3,H4).
        let mut seq = Vec::new();
        for p in [&h1, &h2] {
            seq.extend_from_slice(&aa_to_orf_dna(p));
            seq.extend_from_slice(&gen_dna(300, 0.50, seq.len() as u64 + 1));
        }
        let true_v_start = seq.len();
        for p in [&v1, &v2, &v3, &v4] {
            seq.extend_from_slice(&aa_to_orf_dna(p));
        }
        let true_v_end = seq.len();
        for p in [&h3, &h4] {
            seq.extend_from_slice(&gen_dna(300, 0.50, seq.len() as u64 + 7));
            seq.extend_from_slice(&aa_to_orf_dna(p));
        }

        let mut ws = SearchWorkspace::new(db.len());
        let res = evaluate_checkv_contig(
            &Contig { id: "host_with_prophage".into(), seq: seq.clone() },
            &db,
            None,
            false,
            20.0,
            1e-3,
            &mut ws,
        );
        assert!(res.provirus, "expected provirus trimming on host-flanked viral core");
        assert_eq!(res.viral_genes, 4);
        assert_eq!(res.host_genes, 4);
        assert_eq!(res.host_genes_in_core, 0);
        assert_eq!(res.viral_genes_in_core, 4);
        assert!(res.contamination > 30.0, "expected >30% host flank contamination, got {}", res.contamination);
        assert!(
            res.provirus_start >= true_v_start.saturating_sub(150)
                && res.provirus_end <= true_v_end + 150,
            "trimmed bounds {}-{} should match viral core {}-{}",
            res.provirus_start,
            res.provirus_end,
            true_v_start,
            true_v_end
        );
    }

    #[test]
    fn test_alternative_genetic_code_15_recoded_phage() {
        use crate::orf::call_orfs_auto;
        // Construct a 6 kb contig of natural coding ORFs where every 12th codon is TAG (recoded to Gln in table 15).
        let sense = [b"GCT", b"GAA", b"TTA", b"GGT", b"ATT", b"AAA", b"TCA", b"GTT"];
        let mut seq = Vec::with_capacity(6500);
        for g in 0..8 {
            seq.extend_from_slice(b"TTAAAGGAGGTAATATG");
            for c in 0..240 {
                if c % 12 == 5 {
                    seq.extend_from_slice(b"TAG");
                } else {
                    seq.extend_from_slice(sense[(c + g) % sense.len()]);
                }
            }
            seq.extend_from_slice(b"TAATTAATCAGT");
        }
        let (orfs, gcode) = call_orfs_auto(&seq);
        assert_eq!(gcode, 15, "expected automatic detection of genetic code 15 (TAG->Q)");
        assert!(orfs.len() >= 6, "expected recoded ORFs recovered, got {}", orfs.len());
    }

    #[test]
    fn test_hmmer3_hmm_file_parsing_and_pssm_search() {
        use crate::marker_db::{MarkerDb, SearchWorkspace};
        let dir = std::env::temp_dir().join("mge_scan_rs_test_hmm");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let hmm_path = dir.join("mini.hmm");

        // Write a valid 24-column HMMER3/f profile favoring `ACDEFGHIKLMNPQRSTVWYACDE`.
        let target_aa = b"ACDEFGHIKLMNPQRSTVWYACDE";
        let mut hmm = String::from(
            "HMMER3/f [3.3.1 | Jul 2020]\n\
             NAME  MiniCapsid\n\
             ACC   PF99999.1\n\
             DESC  Synthetic phage capsid profile\n\
             LENG  24\n\
             ALPH  amino\n\
             GA    20.00 20.00\n\
             HMM          A        C        D        E        F        G        H        I        K        L        M        N        P        Q        R        S        T        V        W        Y\n\
                         m->m     m->i     m->d     i->m     i->i     d->m     d->d\n\
               COMPO   2.50 3.50 2.90 2.70 3.20 2.70 3.80 2.80 2.80 2.30 3.70 3.20 3.00 3.20 2.90 2.70 2.90 2.70 4.50 3.50\n\
                       2.68 4.42 2.77 2.73 3.46 2.40 3.72 3.29 2.67 2.69 4.24 2.90 2.73 3.18 2.89 2.37 2.77 2.98 4.58 3.61\n\
                       0.12 5.22 2.16 0.61 0.77 0.00 *\n",
        );
        for (pos, &aa) in target_aa.iter().enumerate() {
            let idx = crate::marker_db::encode_aa(aa) as usize;
            hmm.push_str(&format!("  {:>5}", pos + 1));
            for a in 0..20 {
                let nll = if a == idx { 0.35 } else { 5.20 };
                hmm.push_str(&format!("  {:.5}", nll));
            }
            hmm.push_str(&format!("  {} {} - - X\n", pos + 1, aa as char));
            hmm.push_str("          2.68 4.42 2.77 2.73 3.46 2.40 3.72 3.29 2.67 2.69 4.24 2.90 2.73 3.18 2.89 2.37 2.77 2.98 4.58 3.61\n");
            hmm.push_str("          0.01 5.10 5.80 0.61 0.77 0.40 1.11\n");
        }
        hmm.push_str("//\n");
        fs::write(&hmm_path, hmm).unwrap();

        let db = MarkerDb::build_from_hmm_path(&hmm_path, 1).unwrap();
        assert!(db.has_pssm);
        assert_eq!(db.len(), 1);
        let mgedb_path = dir.join("mini.cvdb");
        db.save(&mgedb_path).unwrap();
        let loaded = MarkerDb::load(&mgedb_path).unwrap();
        assert!(loaded.has_pssm);
        let mut ws = SearchWorkspace::new(loaded.len());
        let hit = loaded.search_protein(target_aa, 15.0, 1e-2, &mut ws).unwrap();
        assert_eq!(hit.marker_idx, 0);
        assert!(hit.bitscore > 50.0, "expected high PSSM bitscore, got {}", hit.bitscore);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_classify_and_checkv_thread_determinism() {
        use crate::marker_db::{
            DbKind, MarkerDb, SpecClass, FLAG_CHECKV_VIRAL, FLAG_PLASMID_HALLMARK, FLAG_USCG,
            FLAG_VIRUS_HALLMARK,
        };
        let dir = std::env::temp_dir().join("mge_scan_rs_test_det");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let p_v = gen_protein(130, 801);
        let p_p = gen_protein(130, 802);
        let p_c = gen_protein(130, 803);
        let db = MarkerDb::build_synthetic(
            DbKind::GeNomad,
            &[
                ("MV1", "Capsid", &p_v, 0.0, 0.0, 1.0, FLAG_VIRUS_HALLMARK | FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 4000.0),
                ("MP1", "Relaxase", &p_p, 0.0, 1.0, 0.0, FLAG_PLASMID_HALLMARK, SpecClass::Pp, 25.0, 0.0),
                ("MC1", "RpsC", &p_c, 1.0, 0.0, 0.0, FLAG_USCG, SpecClass::Cc, 25.0, 0.0),
            ],
        )
        .unwrap();
        let db_path = dir.join("det.mgedb");
        db.save(&db_path).unwrap();

        let mut fa_txt = String::new();
        for i in 0..8 {
            let p = match i % 3 {
                0 => &p_v,
                1 => &p_p,
                _ => &p_c,
            };
            let mut s = aa_to_orf_dna(p);
            s.extend_from_slice(&gen_coding_orf(260, 0.50, 900 + i as u64));
            fa_txt.push_str(&format!(">ctg_{}\n{}\n", i, String::from_utf8(s).unwrap()));
        }
        let fa_path = dir.join("in.fa");
        fs::write(&fa_path, fa_txt).unwrap();

        let out1 = dir.join("cls_t1.tsv");
        let out2 = dir.join("cls_t2.tsv");
        for (threads, out) in [(1usize, &out1), (2usize, &out2)] {
            crate::classify::run_classify(&crate::classify::ClassifyConfig {
                input: fa_path.clone(),
                output: out.clone(),
                marker_db: Some(db_path.clone()),
                mini_db: false,
                seq_only: false,
                faa: None,
                gff: None,
                tsv: None,
                depths: None,
                circular_ids: None,
                markers_out: None,
                provirus_out: None,
                provirus_fasta: None,
                out_dir: None,
                min_len: 500,
                min_provirus_contig: 10_000,
                min_provirus_len: 5_000,
                min_bitscore: 38.0,
                max_evalue: 1e-3,
                threads,
            })
            .unwrap();
        }
        assert_eq!(fs::read_to_string(&out1).unwrap(), fs::read_to_string(&out2).unwrap());

        let cv1 = dir.join("cv_t1.tsv");
        let cv2 = dir.join("cv_t2.tsv");
        for (threads, out) in [(1usize, &cv1), (2usize, &cv2)] {
            crate::checkv::run_checkv(&crate::checkv::CheckvConfig {
                input: fa_path.clone(),
                output: out.clone(),
                checkv_db: db_path.clone(),
                faa: None,
                circular_ids: None,
                provirus_fasta: None,
                contamination_out: None,
                out_dir: None,
                min_len: 500,
                min_bitscore: 20.0,
                max_evalue: 1e-3,
                threads,
            })
            .unwrap();
        }
        assert_eq!(fs::read_to_string(&cv1).unwrap(), fs::read_to_string(&cv2).unwrap());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_long_terminal_repeats_above_500bp_and_topology_labels() {
        use crate::features::{detect_terminal_repeats, Topology};
        use crate::fasta::comp_base;

        for &rep_len in &[300usize, 480, 600, 800, 1500] {
            let rep = gen_dna(rep_len, 0.50, 9000 + rep_len as u64);
            let mut body = gen_dna(15_000, 0.48, 12_000 + rep_len as u64);
            // Ensure body ends do not accidentally extend the synthetic ITR by 1+ bp.
            let last_idx = body.len() - 1;
            if comp_base(body[0]) == body[last_idx] {
                body[last_idx] = if body[last_idx] == b'A' { b'C' } else { b'A' };
            }
            let mut dtr_seq = Vec::with_capacity(body.len() + 2 * rep_len);
            dtr_seq.extend_from_slice(&rep);
            dtr_seq.extend_from_slice(&body);
            dtr_seq.extend_from_slice(&rep);
            let (topo, detected_len) = detect_terminal_repeats(&dtr_seq);
            assert_eq!(topo, Topology::Dtr, "expected DTR for {}-bp repeat", rep_len);
            assert_eq!(detected_len, rep_len);

            let rc_rep: Vec<u8> = rep.iter().rev().map(|&b| comp_base(b)).collect();
            let mut itr_seq = Vec::with_capacity(body.len() + 2 * rep_len);
            itr_seq.extend_from_slice(&rep);
            itr_seq.extend_from_slice(&body);
            itr_seq.extend_from_slice(&rc_rep);
            let (itr_topo, itr_len) = detect_terminal_repeats(&itr_seq);
            assert_eq!(itr_topo, Topology::Itr, "expected ITR for {}-bp repeat", rep_len);
            assert_eq!(itr_len, rep_len);
        }

        let lin = gen_dna(5000, 0.50, 77777);
        let (lin_topo, lin_len) = detect_terminal_repeats(&lin);
        assert_eq!(lin_topo, Topology::NoTerminalRepeats);
        assert_eq!(lin_len, 0);
        assert_eq!(lin_topo.as_str(), "No terminal repeats");
    }

    #[test]
    fn test_checkv_dtr_confidence_grading_and_missing_faa_coords_warning() {
        use crate::checkv::{evaluate_checkv_contig, CheckvQuality};
        use crate::fasta::{Contig, ProteinRecord};
        use crate::marker_db::{DbKind, MarkerDb, SearchWorkspace, SpecClass, FLAG_CHECKV_VIRAL};

        let p1 = gen_protein(140, 801);
        let db_with_len = MarkerDb::build_synthetic(
            DbKind::CheckV,
            &[("VOG100", "Capsid", &p1, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 40_000.0)],
        )
        .unwrap();

        let dtr = gen_dna(700, 0.50, 802);
        let mut short_dtr = Vec::new();
        short_dtr.extend_from_slice(&dtr);
        short_dtr.extend_from_slice(&aa_to_orf_dna(&p1));
        short_dtr.extend_from_slice(&gen_coding_orf(200, 0.50, 803));
        short_dtr.extend_from_slice(&dtr);

        // ~2.4 kb DTR fragment of a 40 kb expected genome (~6% completeness) must NOT be called Complete.
        let mut ws = SearchWorkspace::new(db_with_len.len());
        let res_frag = evaluate_checkv_contig(
            &Contig { id: "short_dtr_frag".into(), seq: short_dtr.clone() },
            &db_with_len,
            None,
            false,
            20.0,
            1e-3,
            &mut ws,
        );
        assert_eq!(res_frag.topology, "DTR");
        assert_eq!(res_frag.repeat_len, 700);
        assert_eq!(res_frag.checkv_quality, CheckvQuality::LowQuality);
        assert!(res_frag.completeness.unwrap() < 20.0);
        assert!(res_frag.warnings.contains("low-confidence terminal repeat"));

        // Single viral gene with no expected-length model must also NOT be called Complete.
        let db_no_len = MarkerDb::build_synthetic(
            DbKind::CheckV,
            &[("VOG101", "Capsid", &p1, 0.0, 0.0, 1.0, FLAG_CHECKV_VIRAL, SpecClass::Vv, 25.0, 0.0)],
        )
        .unwrap();
        let mut ws2 = SearchWorkspace::new(db_no_len.len());
        let res_nolen = evaluate_checkv_contig(
            &Contig { id: "short_dtr_nolen".into(), seq: short_dtr.clone() },
            &db_no_len,
            None,
            false,
            20.0,
            1e-3,
            &mut ws2,
        );
        assert_eq!(res_nolen.checkv_quality, CheckvQuality::NotDetermined);
        assert!(res_nolen.completeness.is_none());
        assert!(res_nolen.warnings.contains("low-confidence terminal repeat"));

        // Missing --faa coordinates must record a warning and skip provirus trimming.
        let prots = vec![ProteinRecord {
            start: 0,
            end: 0,
            strand: 1,
            seq: p1,
        }];
        let res_faa = evaluate_checkv_contig(
            &Contig { id: "short_dtr_frag".into(), seq: short_dtr },
            &db_with_len,
            Some(&prots),
            false,
            20.0,
            1e-3,
            &mut ws,
        );
        assert!(res_faa.warnings.contains("missing --faa protein coordinates"));
        assert!(!res_faa.provirus);
    }

    #[test]
    fn test_missing_input_preserves_output_and_rejects_aliases_and_overlaps() {
        use super::{
            run_classify, run_integrons, run_islands, ClassifyConfig, IntegronConfig, IslandConfig,
            IslandFormat,
        };
        let dir = std::env::temp_dir().join(format!("mge_scan_safety_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let prior = dir.join("prior.tsv");
        fs::write(&prior, "prior_sentinel_content\n").unwrap();
        let absent = dir.join("does_not_exist.fa");

        // Missing input must preserve existing output across islands, integrons, and classify.
        let isl_cfg = IslandConfig {
            input: absent.clone(),
            output: prior.clone(),
            gff: None,
            tsv: None,
            format: IslandFormat::Tsv,
            window: 8000,
            step: 1000,
            min_island_len: 8000,
            min_contig_len: 16000,
            z_thresh: 1.5,
            min_delta: 35.0,
            require_mobility: true,
            threads: 1,
        };
        assert!(run_islands(&isl_cfg).is_err());
        assert_eq!(fs::read_to_string(&prior).unwrap(), "prior_sentinel_content\n");

        let int_cfg = IntegronConfig {
            input: absent.clone(),
            output: prior.clone(),
            summary_out: None,
            attc_out: None,
            gff: None,
            tsv: None,
            max_dist: 4000,
            calin_threshold: 2,
            max_evalue: 1e-2,
            min_len: 200,
            threads: 1,
        };
        assert!(run_integrons(&int_cfg).is_err());
        assert_eq!(fs::read_to_string(&prior).unwrap(), "prior_sentinel_content\n");

        let cls_cfg = ClassifyConfig {
            input: absent.clone(),
            output: prior.clone(),
            marker_db: None,
            mini_db: false,
            seq_only: true,
            faa: None,
            gff: None,
            tsv: None,
            depths: None,
            circular_ids: None,
            markers_out: None,
            provirus_out: None,
            provirus_fasta: None,
            out_dir: None,
            min_len: 1000,
            min_provirus_contig: 10000,
            min_provirus_len: 5000,
            min_bitscore: 38.0,
            max_evalue: 1e-3,
            threads: 1,
        };
        assert!(run_classify(&cls_cfg).is_err());
        assert_eq!(fs::read_to_string(&prior).unwrap(), "prior_sentinel_content\n");

        // Hard-link input/output alias must be rejected and input preserved.
        #[cfg(unix)]
        {
            let orig = dir.join("orig.fa");
            let link = dir.join("hardlink.fa");
            fs::write(&orig, ">c1\nACGTACGT\n").unwrap();
            fs::hard_link(&orig, &link).unwrap();
            let alias_cfg = IslandConfig {
                input: orig.clone(),
                output: link.clone(),
                ..isl_cfg.clone()
            };
            assert!(run_islands(&alias_cfg).is_err());
            assert_eq!(fs::read_to_string(&orig).unwrap(), ">c1\nACGTACGT\n");
        }

        // Overlapping outputs in integrons and classify must be rejected before creating files.
        let empty = dir.join("empty.fa");
        fs::write(&empty, b"").unwrap();
        let overlap = dir.join("overlap.tsv");
        let ov_int = IntegronConfig {
            input: empty.clone(),
            output: overlap.clone(),
            summary_out: Some(overlap.clone()),
            ..int_cfg
        };
        assert!(run_integrons(&ov_int).is_err());
        assert!(!overlap.exists());

        let out_dir = dir.join("cls_out_dir");
        let ov_cls = ClassifyConfig {
            input: empty,
            output: out_dir.join("virus_summary.tsv"),
            out_dir: Some(out_dir.clone()),
            ..cls_cfg
        };
        assert!(run_classify(&ov_cls).is_err());
        assert!(!out_dir.exists());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_cli_rejects_nonfinite_numeric_options() {
        use super::{parse_classify, parse_integrons, parse_islands};
        for bad in ["NaN", "inf", "-inf"] {
            let isl = vec![
                "-i".into(),
                "a.fa".into(),
                "-o".into(),
                "b.tsv".into(),
                "--z-thresh".into(),
                bad.into(),
            ];
            assert!(parse_islands(&isl).is_err());

            let intg = vec![
                "-i".into(),
                "a.fa".into(),
                "-o".into(),
                "b.tsv".into(),
                "--evalue".into(),
                bad.into(),
            ];
            assert!(parse_integrons(&intg).is_err());

            let cls = vec![
                "-i".into(),
                "a.fa".into(),
                "-o".into(),
                "b.tsv".into(),
                "--max-evalue".into(),
                bad.into(),
            ];
            assert!(parse_classify(&cls).is_err());
        }
    }

    #[cfg(unix)]
    #[test]
    fn test_gzip_reader_preserves_magic_on_fifo_pipe() {
        use std::io::Write;
        use std::process::Command;

        const GZ_FASTA: &[u8] = &[
            31, 139, 8, 0, 0, 0, 0, 0, 2, 3, 179, 75, 41, 205, 205, 173, 228, 114, 116, 118, 15,
            65, 198, 92, 0, 202, 16, 249, 4, 24, 0, 0, 0,
        ];

        let dir = std::env::temp_dir().join(format!("mge_scan_fifo_gz_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fifo = dir.join("in.fa.gz");
        assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());

        let fifo_w = fifo.clone();
        let writer = std::thread::spawn(move || {
            let mut f = fs::File::create(&fifo_w).unwrap();
            f.write_all(GZ_FASTA).unwrap();
        });

        let mut stream = FastaStream::open(&fifo, 1).unwrap();
        let batch = stream.next_batch(16, 1024 * 1024).unwrap();
        writer.join().unwrap();

        assert_eq!(batch.len(), 1);
        assert_eq!(batch[0].id, "dummy");
        assert_eq!(batch[0].seq, b"ACGTACGTACGTACGT");

        let _ = fs::remove_dir_all(&dir);
    }
}
