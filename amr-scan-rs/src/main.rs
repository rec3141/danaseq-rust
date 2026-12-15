//! CLI entry point for `amr-scan-rs`.
//! Supports `amr` (AMRFinderPlus-compatible scanning), `cazy` (dbCAN-compatible CAZyme scanning),
//! and `--version`/`-V` (compatible with Bakta's AMRFinder version check).

use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use amr_scan_rs::amr::{run_amr, AmrConfig};
use amr_scan_rs::cazy::{run_cazy, CazyConfig};

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_help();
        process::exit(1);
    }

    match args[1].as_str() {
        "-V" | "--version" => {
            println!("Software version: 4.2.7 (amr-scan-rs 0.1.0)");
            return;
        }
        "-h" | "--help" => {
            print_help();
            return;
        }
        "amr" => {
            if let Err(e) = cmd_amr(&args[2..]) {
                eprintln!("[amr-scan-rs amr] error: {}", e);
                process::exit(1);
            }
        }
        "cazy" => {
            if let Err(e) = cmd_cazy(&args[2..]) {
                eprintln!("[amr-scan-rs cazy] error: {}", e);
                process::exit(1);
            }
        }
        other => {
            // Allow direct AMRFinderPlus-style invocation without subcommand (`amr-scan-rs -p ...`).
            if other.starts_with('-') {
                if let Err(e) = cmd_amr(&args[1..]) {
                    eprintln!("[amr-scan-rs] error: {}", e);
                    process::exit(1);
                }
            } else {
                eprintln!("Unknown subcommand: '{}'", other);
                print_help();
                process::exit(1);
            }
        }
    }
}

fn cmd_amr(args: &[String]) -> Result<(), String> {
    let mut cfg = AmrConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_amr_help();
                return Ok(());
            }
            "-V" | "--version" => {
                println!("Software version: 4.2.7 (amr-scan-rs 0.1.0)");
                return Ok(());
            }
            "-p" | "--protein" => {
                i += 1;
                cfg.protein_fasta = Some(PathBuf::from(need_arg(args, i, "--protein")?));
            }
            "-n" | "--nucleotide" => {
                i += 1;
                cfg.nucleotide_fasta = Some(PathBuf::from(need_arg(args, i, "--nucleotide")?));
            }
            "-g" | "--gff" => {
                i += 1;
                cfg.gff3 = Some(PathBuf::from(need_arg(args, i, "--gff")?));
            }
            "--bakta-tsv" | "--bakta" => {
                i += 1;
                cfg.bakta_tsv = Some(PathBuf::from(need_arg(args, i, "--bakta-tsv")?));
            }
            "-d" | "--db" | "--database" => {
                i += 1;
                cfg.db_fasta = Some(PathBuf::from(need_arg(args, i, "--db")?));
            }
            "--mutations" => {
                i += 1;
                cfg.mutations_tsv = Some(PathBuf::from(need_arg(args, i, "--mutations")?));
            }
            "--bins" => {
                i += 1;
                cfg.bins_tsv = Some(PathBuf::from(need_arg(args, i, "--bins")?));
            }
            "-o" | "--output" => {
                i += 1;
                cfg.output = Some(PathBuf::from(need_arg(args, i, "--output")?));
            }
            "--mag-summary" => {
                i += 1;
                cfg.mag_summary = Some(PathBuf::from(need_arg(args, i, "--mag-summary")?));
            }
            "--ident_min" | "--ident-min" => {
                i += 1;
                cfg.ident_min = parse_fraction(need_arg(args, i, "--ident_min")?, "--ident_min")?;
            }
            "--coverage_min" | "--coverage-min" => {
                i += 1;
                cfg.coverage_min =
                    parse_fraction(need_arg(args, i, "--coverage_min")?, "--coverage_min")?;
            }
            "--point-ident-min" => {
                i += 1;
                cfg.point_ident_min = parse_fraction(
                    need_arg(args, i, "--point-ident-min")?,
                    "--point-ident-min",
                )?;
            }
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = need_arg(args, i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads integer".to_string())?;
            }
            "--plus" => cfg.include_plus = true,
            "--core-only" => cfg.include_plus = false,
            "--no-builtin" => cfg.include_builtin = false,
            "--seq-only" => cfg.seq_only = true,
            "-O" | "--organism" => {
                i += 1;
                cfg.organism = Some(need_arg(args, i, "--organism")?.to_string());
            }
            "--translation_table" | "--annotation_format" | "--name" => {
                i += 1;
            }
            flag => return Err(format!("unrecognized flag '{}'", flag)),
        }
        i += 1;
    }

    if cfg.protein_fasta.is_none() && cfg.nucleotide_fasta.is_none() {
        return Err("provide at least -p <proteins.faa[.gz]> or -n <contigs.fa[.gz]>".to_string());
    }

    let t0 = Instant::now();
    let (_hits, summary) = run_amr(&cfg).map_err(|e| e.to_string())?;
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    eprintln!(
        "[amr-scan-rs amr] queries={} refs={} point_rules={} hits={} elapsed_ms={:.2}",
        summary.n_queries, summary.n_refs, summary.n_point_rules, summary.n_hits, elapsed_ms
    );
    if !summary.by_method.is_empty() {
        let methods: Vec<String> = summary
            .by_method
            .iter()
            .map(|(k, v)| format!("{}={}", k, v))
            .collect();
        eprintln!("[amr-scan-rs amr] methods: {}", methods.join(" "));
    }
    if !summary.by_class.is_empty() {
        let classes: Vec<String> = summary
            .by_class
            .iter()
            .map(|(k, v)| format!("{}={}", k, v))
            .collect();
        eprintln!("[amr-scan-rs amr] classes: {}", classes.join(" "));
    }
    Ok(())
}

fn cmd_cazy(args: &[String]) -> Result<(), String> {
    let mut cfg = CazyConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_cazy_help();
                return Ok(());
            }
            "-p" | "--protein" => {
                i += 1;
                cfg.protein_fasta = Some(PathBuf::from(need_arg(args, i, "--protein")?));
            }
            "-g" | "--gff" => {
                i += 1;
                cfg.gff3 = Some(PathBuf::from(need_arg(args, i, "--gff")?));
            }
            "--bakta-tsv" | "--bakta" => {
                i += 1;
                cfg.bakta_tsv = Some(PathBuf::from(need_arg(args, i, "--bakta-tsv")?));
            }
            "--cazy-db" | "-d" | "--db" => {
                i += 1;
                cfg.cazy_db = Some(PathBuf::from(need_arg(args, i, "--cazy-db")?));
            }
            "--hmmer" => {
                i += 1;
                cfg.hmmer_domtblout = Some(PathBuf::from(need_arg(args, i, "--hmmer")?));
            }
            "--dbcan-sub" => {
                i += 1;
                cfg.dbcan_sub_domtblout = Some(PathBuf::from(need_arg(args, i, "--dbcan-sub")?));
            }
            "--diamond" => {
                i += 1;
                cfg.diamond_tsv = Some(PathBuf::from(need_arg(args, i, "--diamond")?));
            }
            "--substrate-map" => {
                i += 1;
                cfg.substrate_map = Some(PathBuf::from(need_arg(args, i, "--substrate-map")?));
            }
            "--bins" => {
                i += 1;
                cfg.bins_tsv = Some(PathBuf::from(need_arg(args, i, "--bins")?));
            }
            "-o" | "--output" => {
                i += 1;
                cfg.output = Some(PathBuf::from(need_arg(args, i, "--output")?));
            }
            "--mag-summary" => {
                i += 1;
                cfg.mag_summary = Some(PathBuf::from(need_arg(args, i, "--mag-summary")?));
            }
            "--ident_min" | "--ident-min" => {
                i += 1;
                cfg.ident_min = parse_fraction(need_arg(args, i, "--ident-min")?, "--ident-min")?;
            }
            "--coverage_min" | "--coverage-min" => {
                i += 1;
                cfg.coverage_min =
                    parse_fraction(need_arg(args, i, "--coverage-min")?, "--coverage-min")?;
            }
            "--evalue" => {
                i += 1;
                cfg.max_evalue = parse_nonneg_finite(need_arg(args, i, "--evalue")?, "--evalue")?;
            }
            "--diamond-evalue" => {
                i += 1;
                cfg.diamond_evalue = parse_nonneg_finite(
                    need_arg(args, i, "--diamond-evalue")?,
                    "--diamond-evalue",
                )?;
            }
            "--min-tools" => {
                i += 1;
                cfg.min_tools = need_arg(args, i, "--min-tools")?
                    .parse()
                    .map_err(|_| "invalid --min-tools integer".to_string())?;
            }
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = need_arg(args, i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads integer".to_string())?;
            }
            flag => return Err(format!("unrecognized flag '{}'", flag)),
        }
        i += 1;
    }

    if cfg.protein_fasta.is_none()
        && cfg.bakta_tsv.is_none()
        && cfg.gff3.is_none()
        && cfg.hmmer_domtblout.is_none()
    {
        return Err("provide at least -p <proteins.faa>, --bakta-tsv, -g <gff3>, or --hmmer".to_string());
    }

    let t0 = Instant::now();
    let (_rows, summary) = run_cazy(&cfg).map_err(|e| e.to_string())?;
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    eprintln!(
        "[amr-scan-rs cazy] queries={} cazymes={} ge2_tools={} elapsed_ms={:.2}",
        summary.n_queries, summary.n_cazyme_genes, summary.n_high_conf_ge2, elapsed_ms
    );
    if !summary.by_class.is_empty() {
        let cls: Vec<String> = summary
            .by_class
            .iter()
            .map(|(k, v)| format!("{}={}", k, v))
            .collect();
        eprintln!("[amr-scan-rs cazy] classes: {}", cls.join(" "));
    }
    Ok(())
}

fn need_arg<'a>(args: &'a [String], idx: usize, flag: &str) -> Result<&'a str, String> {
    args.get(idx)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn parse_nonneg_finite(raw: &str, flag: &str) -> Result<f64, String> {
    let v: f64 = raw
        .parse()
        .map_err(|_| format!("invalid {} float", flag))?;
    if !v.is_finite() || v < 0.0 {
        return Err(format!("{} must be a finite number >= 0.0", flag));
    }
    Ok(v)
}

fn parse_fraction(raw: &str, flag: &str) -> Result<f64, String> {
    let mut v: f64 = raw
        .parse()
        .map_err(|_| format!("invalid {} float", flag))?;
    if !v.is_finite() || v < 0.0 {
        return Err(format!("{} must be a finite value in [0, 1] or [0, 100]", flag));
    }
    if v > 1.0 {
        v /= 100.0;
    }
    if v > 1.0 {
        return Err(format!("{} must be in [0, 1] or [0, 100]", flag));
    }
    Ok(v)
}

fn print_help() {
    eprintln!(
        "amr-scan-rs 0.1.0 — Pure-Rust AMR, point-mutation, virulence & CAZyme (dbCAN) scanner\n\n\
USAGE:\n\
  amr-scan-rs amr  [OPTIONS]   Scan proteins/contigs for AMR, efflux, virulence & point mutations\n\
  amr-scan-rs cazy [OPTIONS]   Annotate CAZymes (GH/GT/PL/CE/AA/CBM) & emit dbCAN overview.txt\n\
  amr-scan-rs --version        Print AMRFinderPlus-compatible version string\n"
    );
}

fn print_amr_help() {
    eprintln!(
        "USAGE: amr-scan-rs amr [OPTIONS]\n\
  -p, --protein <faa[.gz]>       Query protein FASTA\n\
  -n, --nucleotide <fa[.gz]>     Optional nucleotide FASTA (23S rRNA point mutations)\n\
  -g, --gff <gff3[.gz]>          Optional GFF3 annotation for coordinates & metadata\n\
      --bakta-tsv <tsv[.gz]>     Optional Bakta annotation TSV\n\
  -d, --db <amr.faa[.gz]>        Optional external AMR FASTA (NCBI AMRProt / CARD / generic)\n\
      --mutations <tsv[.gz]>     Optional point-mutation rules TSV\n\
      --bins <tsv>               Optional contig-to-MAG mapping TSV\n\
  -O, --organism <NAME>          Enable organism-specific point-mutation screening (e.g. Escherichia)
  -o, --output <tsv>             Output 22-col AMRFinderPlus 4.x TSV (default: stdout)\n\
      --mag-summary <tsv>        Optional per-MAG AMR rollup TSV\n\
      --ident_min <f64>          Min identity fraction [default: 0.90]\n\
      --coverage_min <f64>       Min reference coverage fraction [default: 0.50]\n\
      --point-ident-min <f64>    Min identity for point-mutation orthologs [default: 0.80]\n\
      --core-only                Restrict to core AMR (exclude efflux/stress)\n\
      --seq-only                 Sequence alignment only (disable Bakta/GFF3 HMM fallback)\n\
      --no-builtin               Use only external --db references\n\
  -t, --threads <N>              Worker threads [default: 2]"
    );
}

fn print_cazy_help() {
    eprintln!(
        "USAGE: amr-scan-rs cazy [OPTIONS]\n\
  -p, --protein <faa[.gz]>       Query protein FASTA\n\
  -g, --gff <gff3[.gz]>          Optional GFF3 annotation\n\
      --bakta-tsv <tsv[.gz]>     Optional Bakta annotation TSV\n\
      --cazy-db <faa[.gz]>       Optional CAZyme reference FASTA (DIAMOND track)\n\
      --hmmer <domtblout[.gz]>   Optional HMMER3 domtblout (HMMER track)\n\
      --dbcan-sub <domtblout>    Optional dbCAN-sub domtblout (dbCAN_sub track)\n\
      --diamond <m8.tsv[.gz]>    Optional precomputed DIAMOND/BLAST tabular hits\n\
      --substrate-map <tsv>      Optional dbCAN fam-substrate-mapping.tsv\n\
      --bins <tsv>               Optional contig-to-MAG mapping TSV\n\
  -o, --output <txt>             Output 6-col dbCAN overview.txt (default: stdout)\n\
      --mag-summary <tsv>        Optional per-MAG CAZyme & substrate rollup TSV\n\
      --evalue <f64>             Max HMMER/dbCAN-sub E-value [default: 1e-15]
      --diamond-evalue <f64>     Max DIAMOND/cazy-db E-value [default: 1e-102]
      --min-tools <N>            Minimum agreeing evidence tracks [default: 1]\n\
  -t, --threads <N>              Worker threads [default: 2]"
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn test_cli_rejects_nonfinite_numeric_options_before_writing() {
        let dir = std::env::temp_dir().join(format!("amr_scan_cli_nan_{}", process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let empty = dir.join("empty");
        fs::write(&empty, b"").unwrap();
        let out = dir.join("should_not_exist.tsv");

        for bad in ["NaN", "inf", "-inf", "-1e-5"] {
            let args = vec![
                "--hmmer".to_string(),
                empty.to_string_lossy().into_owned(),
                "--diamond-evalue".to_string(),
                bad.to_string(),
                "-o".to_string(),
                out.to_string_lossy().into_owned(),
            ];
            assert!(cmd_cazy(&args).is_err(), "expected error for --diamond-evalue {}", bad);
            assert!(!out.exists());

            let args_ev = vec![
                "--hmmer".to_string(),
                empty.to_string_lossy().into_owned(),
                "--evalue".to_string(),
                bad.to_string(),
                "-o".to_string(),
                out.to_string_lossy().into_owned(),
            ];
            assert!(cmd_cazy(&args_ev).is_err(), "expected error for --evalue {}", bad);
            assert!(!out.exists());
        }

        for bad in ["NaN", "inf", "-inf", "-0.1", "150"] {
            let args_amr = vec![
                "-p".to_string(),
                empty.to_string_lossy().into_owned(),
                "--ident_min".to_string(),
                bad.to_string(),
                "-o".to_string(),
                out.to_string_lossy().into_owned(),
            ];
            assert!(cmd_amr(&args_amr).is_err(), "expected error for --ident_min {}", bad);
            assert!(!out.exists());
        }

        let _ = fs::remove_dir_all(&dir);
    }
}
