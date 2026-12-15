//! `taxkmer-rs` — Zero-dependency pure-Rust exact minimizer + spaced-seed
//! Kraken2-inspired taxonomic classifier (DNA & 6-frame translated protein).
//!
//! Uses a custom binary `.tkdb` index (not binary-compatible with Kraken2 `hash.k2d`),
//! a strand-palindromic pre-canonicalization spaced-seed mask for exact reverse-complement
//! invariance, and 6-frame translated protein minimizer lookup (not Kaiju MEM search or
//! Bracken Bayesian re-estimation).

mod classify;
mod db;
mod gzip;
mod hashtable;
mod minimizer;
mod report_diff;
mod seqio;
mod taxonomy;

use std::env;
use std::io;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use classify::{run_classify, ClassifyOptions};
use db::{build_database, BuildOptions, Database, TaxonomySource};
use minimizer::{DbMode, MinimizerConfig};
use report_diff::run_report_diff;

fn print_usage() {
    eprintln!(
        "taxkmer-rs {} — pure-Rust Kraken2-inspired minimizer taxonomic classifier

USAGE:
  taxkmer-rs build [OPTIONS] <GENOMES...>
  taxkmer-rs classify --db <DB.tkdb> [OPTIONS] <INPUTS...>
  taxkmer-rs report-diff <REPORT_A> <REPORT_B> [--top N]
  taxkmer-rs inspect <DB.tkdb>

NOTES:
  - Uses a custom .tkdb index (cannot load Kraken2 hash.k2d) and a palindromic
    pre-canonicalization spaced-seed mask (defaults: k=31, l=25, s=2; Kraken2 uses
    k=35, l=31, s=7).
  - Protein mode uses 6-frame translated amino-acid minimizers (not Kaiju MEM search).
  - Bracken Bayesian abundance re-estimation is not implemented.

BUILD OPTIONS:
  --out, -o <PATH>          Output .tkdb database path (required)
  --lineage-tsv <PATH>      7/8-rank GTDB lineage TSV (genome_id\\tlineage[\\tfasta_path])
  --nodes <PATH>            NCBI nodes.dmp (paired with --names)
  --names <PATH>            NCBI names.dmp (paired with --nodes)
  --ktaxonomy <PATH>        Kraken2 ktaxonomy.tsv
  --seqid2taxid <PATH>      Optional seqid/stem -> taxid TSV
  --genomes <PATH>          Reference genome FASTA file or directory (repeatable)
  --allow-unmatched         Warn and skip reference sequences with no resolvable taxon (default: error)
  --protein                 Build protein k-mer index (6-frame amino-acid minimizer mode)
  --translate-refs          Translate DNA references in 6 frames when building --protein DB
  --kmer, -k <N>            k-mer length (default: 31 DNA, 15 protein; Kraken2 uses 35 DNA)
  --minimizer, -l <N>       Minimizer length (default: 25 DNA, 11 protein; Kraken2 uses 31 DNA)
  --spaces, -s <N>          Palindromic spaced-seed gaps in DNA minimizer (default: 2; Kraken2 uses 7)
  --gcode <N>               NCBI genetic code table for protein mode (default: 11; e.g. 1, 4, 6, 11, 15, 25)
  --max-load <F>            Target Robin-Hood hash table load factor (default: 0.65)
  --capacity <N>            Optional fixed power-of-2 hash table slot count
  --threads, -t <N>         Worker threads (default: 2)

CLASSIFY OPTIONS:
  --db, -d <PATH>           Path to .tkdb database (required)
  --output, -o <PATH>       Kraken2 5-column per-read/contig output ('-' for stdout)
  --report, -r <PATH>       Kraken2 6-column hierarchical abundance report
  --contig-tsv <PATH>       danaSeq 5-column contig taxonomy TSV (contig_id..lineage)
  --confidence <F>          Kraken2 confidence threshold in [0.0, 1.0] (default: 0.0)
  --minimum-hit-groups <N>  Minimum distinct minimizer hit groups (default: 2)
  --paired                  Classify paired-end FASTA/FASTQ (R1 and R2)
  -1 <PATH> -2 <PATH>       Paired-end R1 and R2 paths (implies --paired)
  --use-names               Format column 3 as 'Name (taxid N)' (matches kraken2 --use-names)
  --report-zero-counts      Include zero-count taxa in --report
  --query-protein           Treat query input as amino-acid FASTA when using a protein DB
  --max-reads <N>           Optional maximum number of reads/pairs to classify
  --threads, -t <N>         Worker threads (default: 2)
",
        env!("CARGO_PKG_VERSION")
    );
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("missing value for {flag}"))
}

fn cmd_build(args: &[String]) -> Result<(), String> {
    let mut out_db: Option<PathBuf> = None;
    let mut lineage_tsv: Option<PathBuf> = None;
    let mut nodes: Option<PathBuf> = None;
    let mut names: Option<PathBuf> = None;
    let mut ktaxonomy: Option<PathBuf> = None;
    let mut seqid2taxid: Option<PathBuf> = None;
    let mut genomes: Vec<PathBuf> = Vec::new();
    let mut allow_unmatched = false;
    let mut protein = false;
    let mut translate_refs = false;
    let mut k_opt: Option<u8> = None;
    let mut l_opt: Option<u8> = None;
    let mut spaces: u8 = 2;
    let mut gcode: u8 = 11;
    let mut max_load: f64 = 0.65;
    let mut capacity_override: Option<usize> = None;
    let mut threads: usize = 2;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-o" | "--out" | "--db" => out_db = Some(PathBuf::from(next_arg(args, &mut i, "--out")?)),
            "--lineage-tsv" => {
                lineage_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--lineage-tsv")?))
            }
            "--nodes" => nodes = Some(PathBuf::from(next_arg(args, &mut i, "--nodes")?)),
            "--names" => names = Some(PathBuf::from(next_arg(args, &mut i, "--names")?)),
            "--ktaxonomy" => {
                ktaxonomy = Some(PathBuf::from(next_arg(args, &mut i, "--ktaxonomy")?))
            }
            "--seqid2taxid" => {
                seqid2taxid = Some(PathBuf::from(next_arg(args, &mut i, "--seqid2taxid")?))
            }
            "--genomes" | "-i" => genomes.push(PathBuf::from(next_arg(args, &mut i, "--genomes")?)),
            "--allow-unmatched" => allow_unmatched = true,
            "--protein" => protein = true,
            "--translate-refs" => translate_refs = true,
            "-k" | "--kmer" => {
                let v = next_arg(args, &mut i, "--kmer")?;
                k_opt = Some(v.parse().map_err(|_| format!("invalid --kmer: {v}"))?);
            }
            "-l" | "--minimizer" => {
                let v = next_arg(args, &mut i, "--minimizer")?;
                l_opt = Some(v.parse().map_err(|_| format!("invalid --minimizer: {v}"))?);
            }
            "-s" | "--spaces" => {
                let v = next_arg(args, &mut i, "--spaces")?;
                spaces = v.parse().map_err(|_| format!("invalid --spaces: {v}"))?;
            }
            "--gcode" => {
                let v = next_arg(args, &mut i, "--gcode")?;
                gcode = v.parse().map_err(|_| format!("invalid --gcode: {v}"))?;
            }
            "--max-load" => {
                let v = next_arg(args, &mut i, "--max-load")?;
                max_load = v.parse().map_err(|_| format!("invalid --max-load: {v}"))?;
            }
            "--capacity" => {
                let v = next_arg(args, &mut i, "--capacity")?;
                capacity_override = Some(v.parse().map_err(|_| format!("invalid --capacity: {v}"))?);
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads")?;
                threads = v.parse().map_err(|_| format!("invalid --threads: {v}"))?;
            }
            other if other.starts_with('-') => return Err(format!("unknown build flag: {other}")),
            pos => genomes.push(PathBuf::from(pos)),
        }
        i += 1;
    }

    let out_db = out_db.ok_or_else(|| "build requires --out <DB.tkdb>".to_string())?;
    let taxonomy_source = if let Some(p) = lineage_tsv {
        TaxonomySource::LineageTsv(p)
    } else if let (Some(nd), Some(nm)) = (nodes, names) {
        TaxonomySource::NcbiDmp {
            nodes: nd,
            names: nm,
        }
    } else if let Some(kt) = ktaxonomy {
        TaxonomySource::Ktaxonomy(kt)
    } else {
        return Err(
            "build requires --lineage-tsv, or --nodes + --names, or --ktaxonomy".to_string(),
        );
    };

    let config = if protein {
        MinimizerConfig::protein(k_opt.unwrap_or(15), l_opt.unwrap_or(11), gcode)?
    } else {
        MinimizerConfig::dna(k_opt.unwrap_or(31), l_opt.unwrap_or(25), spaces)?
    };

    let t0 = Instant::now();
    let opts = BuildOptions {
        taxonomy_source,
        genomes,
        seqid2taxid,
        config,
        translate_refs,
        allow_unmatched,
        threads,
        max_load,
        capacity_override,
        out_db: out_db.clone(),
    };
    let (_db, stats) = build_database(&opts).map_err(|e| format!("build failed: {e}"))?;
    let elapsed = t0.elapsed().as_secs_f64();
    let mode_str = match config.mode {
        DbMode::Dna => "DNA",
        DbMode::Protein => "Protein",
    };
    eprintln!(
        "[taxkmer-rs] built {mode_str} DB {} in {:.3}s | files={} seqs={} skipped={} residues={:.2}M | nodes={} | slots={}/{} (load={:.3}, max_psl={}, hll={})",
        out_db.display(),
        elapsed,
        stats.num_files,
        stats.num_seqs,
        stats.skipped_seqs,
        stats.total_residues as f64 / 1e6,
        stats.taxonomy_nodes,
        stats.occupied_slots,
        stats.table_capacity,
        stats.load_factor,
        stats.max_psl,
        stats.hll_estimate,
    );
    Ok(())
}

fn cmd_classify(args: &[String]) -> Result<(), String> {
    let mut db_path: Option<PathBuf> = None;
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut r1: Option<PathBuf> = None;
    let mut r2: Option<PathBuf> = None;
    let mut paired = false;
    let mut query_protein = false;
    let mut threads: usize = 2;
    let mut confidence: f64 = 0.0;
    let mut min_hit_groups: u32 = 2;
    let mut use_names = false;
    let mut output: Option<PathBuf> = None;
    let mut report: Option<PathBuf> = None;
    let mut report_zero_counts = false;
    let mut contig_tsv: Option<PathBuf> = None;
    let mut max_reads: Option<u64> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-d" | "--db" => db_path = Some(PathBuf::from(next_arg(args, &mut i, "--db")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "-r" | "--report" => report = Some(PathBuf::from(next_arg(args, &mut i, "--report")?)),
            "--contig-tsv" => {
                contig_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--contig-tsv")?))
            }
            "--confidence" => {
                let v = next_arg(args, &mut i, "--confidence")?;
                confidence = v.parse().map_err(|_| format!("invalid --confidence: {v}"))?;
                if !(0.0..=1.0).contains(&confidence) {
                    return Err(format!("--confidence must be in [0.0, 1.0], got {confidence}"));
                }
            }
            "--minimum-hit-groups" => {
                let v = next_arg(args, &mut i, "--minimum-hit-groups")?;
                min_hit_groups = v
                    .parse()
                    .map_err(|_| format!("invalid --minimum-hit-groups: {v}"))?;
            }
            "--paired" => paired = true,
            "-1" => {
                r1 = Some(PathBuf::from(next_arg(args, &mut i, "-1")?));
                paired = true;
            }
            "-2" => {
                r2 = Some(PathBuf::from(next_arg(args, &mut i, "-2")?));
                paired = true;
            }
            "--use-names" => use_names = true,
            "--report-zero-counts" => report_zero_counts = true,
            "--query-protein" => query_protein = true,
            "--max-reads" => {
                let v = next_arg(args, &mut i, "--max-reads")?;
                max_reads = Some(v.parse().map_err(|_| format!("invalid --max-reads: {v}"))?);
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads")?;
                threads = v.parse().map_err(|_| format!("invalid --threads: {v}"))?;
            }
            other if other.starts_with('-') => {
                return Err(format!("unknown classify flag: {other}"))
            }
            pos => inputs.push(PathBuf::from(pos)),
        }
        i += 1;
    }

    if let (Some(p1), Some(p2)) = (r1, r2) {
        inputs = vec![p1, p2];
    }

    let db_path = db_path.ok_or_else(|| "classify requires --db <DB.tkdb>".to_string())?;
    let t0 = Instant::now();
    let opts = ClassifyOptions {
        db_path,
        inputs,
        paired,
        query_protein,
        threads,
        confidence,
        min_hit_groups,
        use_names,
        output,
        report,
        report_zero_counts,
        contig_tsv,
        max_reads,
    };
    let stats = run_classify(&opts).map_err(|e| format!("classify failed: {e}"))?;
    let elapsed = t0.elapsed().as_secs_f64();
    let mbp_s = (stats.total_bp as f64 / 1e6) / elapsed.max(1e-9);
    let items_s = (stats.total_items as f64) / elapsed.max(1e-9);
    let pct = if stats.total_items > 0 {
        100.0 * (stats.classified_items as f64) / (stats.total_items as f64)
    } else {
        0.0
    };
    eprintln!(
        "[taxkmer-rs] classified {}/{} ({:.2}%) in {:.3}s | {:.2} Mbp ({:.2} Mbp/s, {:.0} seqs/s)",
        stats.classified_items,
        stats.total_items,
        pct,
        elapsed,
        stats.total_bp as f64 / 1e6,
        mbp_s,
        items_s,
    );
    Ok(())
}

fn cmd_report_diff(args: &[String]) -> Result<(), String> {
    let mut paths: Vec<PathBuf> = Vec::new();
    let mut top_n: usize = 25;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "--top" => {
                let v = next_arg(args, &mut i, "--top")?;
                top_n = v.parse().map_err(|_| format!("invalid --top: {v}"))?;
            }
            other if other.starts_with('-') => {
                return Err(format!("unknown report-diff flag: {other}"))
            }
            pos => paths.push(PathBuf::from(pos)),
        }
        i += 1;
    }
    if paths.len() != 2 {
        return Err("report-diff requires two report paths: <REPORT_A> <REPORT_B>".to_string());
    }
    let mut stdout = io::stdout();
    run_report_diff(&paths[0], &paths[1], top_n, &mut stdout)
        .map_err(|e| format!("report-diff failed: {e}"))
}

fn cmd_inspect(args: &[String]) -> Result<(), String> {
    let path = args
        .first()
        .map(PathBuf::from)
        .ok_or_else(|| "inspect requires <DB.tkdb>".to_string())?;
    let db = Database::load(&path).map_err(|e| format!("failed to load DB: {e}"))?;
    let mode_str = match db.config.mode {
        DbMode::Dna => "DNA",
        DbMode::Protein => "Protein",
    };
    println!("db_path\t{}", path.display());
    println!("mode\t{mode_str}");
    println!("kmer\t{}", db.config.k);
    println!("minimizer\t{}", db.config.l);
    println!("spaces\t{}", db.config.spaces);
    println!("gcode\t{}", db.config.gcode);
    println!("spaced_mask\t0x{:016x}", db.config.spaced_mask);
    println!("taxonomy_nodes\t{}", db.taxonomy.num_nodes());
    println!("table_capacity\t{}", db.table.capacity());
    println!("occupied_slots\t{}", db.table.occupied);
    println!("load_factor\t{:.4}", db.table.load_factor());
    println!("max_psl\t{}", db.table.max_psl);
    println!("table_bytes\t{}", db.table.capacity() * 8);
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }
    let res = match args[1].as_str() {
        "build" => cmd_build(&args[2..]),
        "classify" => cmd_classify(&args[2..]),
        "report-diff" => cmd_report_diff(&args[2..]),
        "inspect" => cmd_inspect(&args[2..]),
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "--version" | "-V" => {
            println!("taxkmer-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        other => Err(format!("unknown subcommand: {other}")),
    };
    if let Err(msg) = res {
        eprintln!("[ERROR] {msg}");
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;
    use std::fs;
    use std::io::Write;

    use crate::classify::score_and_climb;
    use crate::hashtable::{mix64, CompactHashTable, HllSketch, Slot};
    use crate::minimizer::{
        build_palindromic_spaced_mask, for_each_dna_minimizer_hash, scan_dna_sequence,
        MinimizerConfig, MinimizerScratch,
    };
    use crate::report_diff::{compare_reports, parse_kraken_report};
    use crate::taxonomy::Taxonomy;

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' | b'a' => b'T',
                b'T' | b't' => b'A',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                other => other,
            })
            .collect()
    }

    fn temp_dir(tag: &str) -> PathBuf {
        let mut p = env::temp_dir();
        p.push(format!("taxkmer_rs_test_{tag}_{}", process::id()));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        p
    }

    fn make_synthetic_dna(seed: u64, len: usize) -> Vec<u8> {
        let mut x = seed;
        let bases = b"ACGT";
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x = mix64(x);
            out.push(bases[(x & 3) as usize]);
        }
        out
    }

    #[test]
    fn test_slot_is_8_bytes() {
        assert_eq!(std::mem::size_of::<Slot>(), 8);
    }

    #[test]
    fn test_palindromic_spaced_mask_and_rc_invariance() {
        for &(l, spaces) in &[(21u8, 0u8), (21, 3), (25, 4), (25, 5), (31, 7)] {
            let m = build_palindromic_spaced_mask(l, spaces);
            // Verify bit-pair symmetry: position i matches position l - 1 - i.
            for i in 0..(l as usize) {
                let left = (m >> (2 * (l as usize - 1 - i))) & 0b11;
                let right = (m >> (2 * i)) & 0b11;
                assert_eq!(left, right, "mask not palindromic for l={l}, spaces={spaces} at pos {i}");
            }
            // Verify exact reverse-complement minimizer multiset equality.
            let cfg = MinimizerConfig::dna(31, l, spaces).unwrap();
            let seq = make_synthetic_dna(12345 + l as u64, 500);
            let rc = revcomp(&seq);
            let mut s1 = MinimizerScratch::new(16);
            let mut h1 = Vec::new();
            let mut h2 = Vec::new();
            for_each_dna_minimizer_hash(&seq, &cfg, &mut s1, |h| h1.push(h));
            for_each_dna_minimizer_hash(&rc, &cfg, &mut s1, |h| h2.push(h));
            h1.sort_unstable();
            h2.sort_unstable();
            assert_eq!(h1, h2, "minimizers differ on reverse complement for l={l}, spaces={spaces}");
        }
    }

    #[test]
    fn test_online_lca_and_robin_hood_collisions() {
        let dir = temp_dir("lca_rh");
        let tsv = dir.join("lineage.tsv");
        fs::write(
            &tsv,
            "ecoli_a\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli;t__B1109\n\
             ecoli_b\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli;t__B3008\n\
             salm\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Salmonella;s__Salmonella enterica\n\
             bacillus\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis\n",
        )
        .unwrap();

        let (tax, entries) = Taxonomy::from_lineage_tsv(&tsv).unwrap();
        let e_a = entries[0].dense_id;
        let e_b = entries[1].dense_id;
        let salm = entries[2].dense_id;
        let bac = entries[3].dense_id;

        let sp_ecoli = tax.lca(e_a, e_b);
        assert_eq!(tax.name_of(sp_ecoli), "Escherichia coli");
        assert_eq!(tax.rank_of(sp_ecoli), "S");

        let fam_ent = tax.lca(e_a, salm);
        assert_eq!(tax.name_of(fam_ent), "Enterobacteriaceae");
        assert_eq!(tax.rank_of(fam_ent), "F");

        let dom_bac = tax.lca(salm, bac);
        assert_eq!(tax.name_of(dom_bac), "Bacteria");
        assert_eq!(tax.rank_of(dom_bac), "D");

        // Stress Robin-Hood probing with 700 keys in 1024-slot table (~68% load).
        let mut table = CompactHashTable::with_capacity_pow2(1024);
        for i in 0u64..700 {
            let h = mix64(i * 17 + 3);
            table.insert_lca(h, e_a, &tax).unwrap();
        }
        // Re-insert subset with e_b -> must merge to species Escherichia coli.
        for i in 0u64..200 {
            let h = mix64(i * 17 + 3);
            table.insert_lca(h, e_b, &tax).unwrap();
        }
        // Re-insert subset of that with salm -> must merge to Enterobacteriaceae.
        for i in 0u64..50 {
            let h = mix64(i * 17 + 3);
            table.insert_lca(h, salm, &tax).unwrap();
        }

        for i in 0u64..700 {
            let h = mix64(i * 17 + 3);
            let got = table.lookup(h);
            if i < 50 {
                assert_eq!(got, fam_ent);
            } else if i < 200 {
                assert_eq!(got, sp_ecoli);
            } else {
                assert_eq!(got, e_a);
            }
        }
        // Unseen keys return 0.
        for i in 10_000u64..10_500 {
            assert_eq!(table.lookup(mix64(i * 31 + 7)), 0);
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_weighted_path_scoring_and_confidence_climbing() {
        let dir = temp_dir("conf_climb");
        let tsv = dir.join("lineage.tsv");
        fs::write(
            &tsv,
            "ecoli_a\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli;t__B1109\n\
             ecoli_b\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli;t__B3008\n\
             salm\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Salmonella;s__Salmonella enterica\n",
        )
        .unwrap();
        let (tax, entries) = Taxonomy::from_lineage_tsv(&tsv).unwrap();
        let e_a = entries[0].dense_id;
        let e_b = entries[1].dense_id;
        let salm = entries[2].dense_id;
        let sp_ecoli = tax.lca(e_a, e_b);
        let fam_ent = tax.lca(e_a, salm);

        // 100 total k-mers: B1109=4, B3008=3, E.coli(species)=20, Enterobacteriaceae=10.
        let mut hits = HashMap::new();
        hits.insert(e_a, 4);
        hits.insert(e_b, 3);
        hits.insert(sp_ecoli, 20);
        hits.insert(fam_ent, 10);

        // Confidence 0.0 -> winning leaf B1109 (path score 4+20+10=34 > 33).
        assert_eq!(score_and_climb(&hits, 100, 10, 0.0, 1, &tax), e_a);
        // Confidence 0.25 -> B1109 clade_hits=4 < 25, climbs to E. coli (clade=4+3+20=27 >= 25).
        assert_eq!(score_and_climb(&hits, 100, 10, 0.25, 1, &tax), sp_ecoli);
        // Confidence 0.35 -> climbs to Enterobacteriaceae (clade=37 >= 35).
        assert_eq!(score_and_climb(&hits, 100, 10, 0.35, 1, &tax), fam_ent);
        // Confidence 0.50 -> even root has 37 < 50 -> unclassified (0).
        assert_eq!(score_and_climb(&hits, 100, 10, 0.50, 1, &tax), 0);

        // Exact tie between B1109 and B3008 -> LCA is species E. coli.
        hits.insert(e_b, 4);
        assert_eq!(score_and_climb(&hits, 100, 10, 0.0, 1, &tax), sp_ecoli);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_tkdb_roundtrip_paired_end_and_exact_kraken2_formats() {
        let dir = temp_dir("roundtrip_pe");
        let seq_a = make_synthetic_dna(101, 4000);
        let seq_b = make_synthetic_dna(202, 4000);
        let seq_decoy = make_synthetic_dna(999, 4000);

        let fa_a = dir.join("sp_alpha.fasta");
        let fa_b = dir.join("sp_beta.fasta");
        fs::write(&fa_a, format!(">alpha_chr\n{}\n", String::from_utf8_lossy(&seq_a))).unwrap();
        fs::write(&fa_b, format!(">beta_chr\n{}\n", String::from_utf8_lossy(&seq_b))).unwrap();

        let lineage_tsv = dir.join("lineage.tsv");
        fs::write(
            &lineage_tsv,
            format!(
                "genome_id\tlineage\tfasta_path\n\
                 sp_alpha\td__Bacteria;p__Firmicutes;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus alpha\t{}\n\
                 sp_beta\td__Bacteria;p__Proteobacteria;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia beta\t{}\n",
                fa_a.display(),
                fa_b.display()
            ),
        )
        .unwrap();

        let db_path = dir.join("test.tkdb");
        let cfg = MinimizerConfig::dna(31, 21, 3).unwrap();
        let (built_db, stats) = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv),
            genomes: vec![],
            seqid2taxid: None,
            config: cfg,
            translate_refs: false,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();
        assert!(stats.occupied_slots > 500);

        // Reload .tkdb and verify exact roundtrip equality.
        let loaded = Database::load(&db_path).unwrap();
        assert_eq!(loaded.config.k, built_db.config.k);
        assert_eq!(loaded.config.l, built_db.config.l);
        assert_eq!(loaded.config.spaced_mask, built_db.config.spaced_mask);
        assert_eq!(loaded.taxonomy.num_nodes(), built_db.taxonomy.num_nodes());
        assert_eq!(loaded.table.occupied, built_db.table.occupied);
        assert_eq!(loaded.table.slots, built_db.table.slots);

        // Create paired-end FASTQ reads: pair 1 = alpha (fwd + revcomp), pair 2 = beta with N, pair 3 = decoy.
        let r1_path = dir.join("reads_R1.fastq");
        let r2_path = dir.join("reads_R2.fastq");
        let a_r1 = &seq_a[100..250];
        let a_r2 = revcomp(&seq_a[300..450]);
        let mut b_r1 = seq_b[500..650].to_vec();
        b_r1[75] = b'N';
        let b_r2 = revcomp(&seq_b[700..850]);
        let d_r1 = &seq_decoy[100..250];
        let d_r2 = &seq_decoy[300..450];
        let q150 = "I".repeat(150);

        let mut f1 = fs::File::create(&r1_path).unwrap();
        let mut f2 = fs::File::create(&r2_path).unwrap();
        writeln!(f1, "@read_alpha/1\n{}\n+\n{q150}", String::from_utf8_lossy(a_r1)).unwrap();
        writeln!(f2, "@read_alpha/2\n{}\n+\n{q150}", String::from_utf8_lossy(&a_r2)).unwrap();
        writeln!(f1, "@read_beta/1\n{}\n+\n{q150}", String::from_utf8_lossy(&b_r1)).unwrap();
        writeln!(f2, "@read_beta/2\n{}\n+\n{q150}", String::from_utf8_lossy(&b_r2)).unwrap();
        writeln!(f1, "@read_decoy/1\n{}\n+\n{q150}", String::from_utf8_lossy(d_r1)).unwrap();
        writeln!(f2, "@read_decoy/2\n{}\n+\n{q150}", String::from_utf8_lossy(d_r2)).unwrap();
        drop(f1);
        drop(f2);

        let out_path = dir.join("out.tsv");
        let rep_path = dir.join("report.txt");
        let ctsv_path = dir.join("contigs.tsv");
        let cstats = run_classify(&ClassifyOptions {
            db_path: db_path.clone(),
            inputs: vec![r1_path, r2_path],
            paired: true,
            query_protein: false,
            threads: 2,
            confidence: 0.1,
            min_hit_groups: 1,
            use_names: false,
            output: Some(out_path.clone()),
            report: Some(rep_path.clone()),
            report_zero_counts: false,
            contig_tsv: Some(ctsv_path.clone()),
            max_reads: None,
        })
        .unwrap();
        assert_eq!(cstats.total_items, 3);
        assert_eq!(cstats.classified_items, 2);
        assert_eq!(cstats.unclassified_items, 1);

        let out_text = fs::read_to_string(&out_path).unwrap();
        let out_lines: Vec<&str> = out_text.lines().collect();
        assert_eq!(out_lines.len(), 3);
        let c0: Vec<&str> = out_lines[0].split('\t').collect();
        assert_eq!(c0.len(), 5);
        assert_eq!(c0[0], "C");
        assert_eq!(c0[1], "read_alpha");
        assert_eq!(c0[3], "150|150");
        assert!(c0[4].contains(" |:| "), "missing paired separator in {}", c0[4]);

        // Verify ambiguous base N produces `A:` token in RLE string.
        let c1: Vec<&str> = out_lines[1].split('\t').collect();
        assert_eq!(c1[0], "C");
        assert!(c1[4].contains("A:"), "expected A: run for N base in {}", c1[4]);

        let c2: Vec<&str> = out_lines[2].split('\t').collect();
        assert_eq!(c2[0], "U");
        assert_eq!(c2[2], "0");

        // Verify 6-column Kraken2 report format and exact counts.
        let rows = parse_kraken_report(&rep_path).unwrap();
        assert_eq!(rows[0].rank_code, "U");
        assert_eq!(rows[0].clade_reads, 1);
        assert_eq!(rows[1].rank_code, "R");
        assert_eq!(rows[1].clade_reads, 2);
        assert_eq!(rows[1].depth, 0);
        let sp_rows: Vec<_> = rows.iter().filter(|r| r.rank_code == "S").collect();
        assert_eq!(sp_rows.len(), 2);
        assert_eq!(sp_rows[0].depth, 7);

        // Verify report-diff on identical reports gives 0 L1 and 0 Bray-Curtis.
        let (summaries, deltas) = compare_reports(&rows, &rows, &["U", "D", "G", "S"]);
        for s in &summaries {
            assert!(s.l1_pct < 1e-9);
            assert!(s.bray_curtis < 1e-9);
        }
        assert!(deltas.is_empty());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_protein_6frame_kaiju_mode() {
        let dir = temp_dir("protein_6frame");
        // Encode two distinct 60-AA reference proteins from known coding DNA.
        let dna_coding_1 = b"ATGAAACTGATTGCTGTTCGTGAACTGGCGAAAGATCCGCTGTTTACCGTTCAGGAAATGGCGAAAGTTCTGGAAGCGCCGCTGCTGGATGCGATTAAACCGCTGGCGGAAGTTGCGCTGGATAAACCGCTGGCGTTTGATGTTCAGGAAATGGCGAAATAA";
        let dna_coding_2 = b"ATGCGTTATACCGGTGAACTGTTTGATCCGCGTCTGGAAGATACCATTAAACAGCTGGTTCCGGAAGGTCGTCTGGTGGATTGGGCGAAACCGGATCGTACCATTGGTCAGGATCTGTTTGCCGAAGCGGATCTGAAACGTACCGAAGAAGTGTTTGATTAA";

        let fa1 = dir.join("prot_a.fasta");
        let fa2 = dir.join("prot_b.fasta");
        fs::write(&fa1, format!(">p1\n{}\n", String::from_utf8_lossy(dna_coding_1))).unwrap();
        fs::write(&fa2, format!(">p2\n{}\n", String::from_utf8_lossy(dna_coding_2))).unwrap();

        let lineage_tsv = dir.join("lineage.tsv");
        fs::write(
            &lineage_tsv,
            format!(
                "prot_a\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__GenA;s__GenA one\t{}\n\
                 prot_b\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__GenB;s__GenB two\t{}\n",
                fa1.display(),
                fa2.display()
            ),
        )
        .unwrap();

        let db_path = dir.join("prot.tkdb");
        let cfg = MinimizerConfig::protein(12, 9, 11).unwrap();
        let (_db, stats) = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv),
            genomes: vec![],
            seqid2taxid: None,
            config: cfg,
            translate_refs: true,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();
        assert!(stats.occupied_slots > 20);

        // Query with reverse-complement of dna_coding_1 (tests reverse 3 frames!) and fwd of dna_coding_2.
        let q_path = dir.join("queries.fasta");
        let rc1 = revcomp(dna_coding_1);
        fs::write(
            &q_path,
            format!(
                ">q1_rc\n{}\n>q2_fwd\n{}\n",
                String::from_utf8_lossy(&rc1),
                String::from_utf8_lossy(dna_coding_2)
            ),
        )
        .unwrap();

        let ctsv = dir.join("prot_out.tsv");
        let cstats = run_classify(&ClassifyOptions {
            db_path,
            inputs: vec![q_path],
            paired: false,
            query_protein: false,
            threads: 2,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: None,
            report: None,
            report_zero_counts: false,
            contig_tsv: Some(ctsv.clone()),
            max_reads: None,
        })
        .unwrap();
        assert_eq!(cstats.classified_items, 2);
        let text = fs::read_to_string(&ctsv).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert!(lines[1].contains("GenA one"), "q1_rc mismatch: {}", lines[1]);
        assert!(lines[2].contains("GenB two"), "q2_fwd mismatch: {}", lines[2]);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_ncbi_dmp_and_ktaxonomy_loaders() {
        let dir = temp_dir("ncbi_dmp");
        let nodes = dir.join("nodes.dmp");
        let names = dir.join("names.dmp");
        fs::write(
            &nodes,
            "1\t|\t1\t|\tno rank\t|\n\
             2\t|\t1\t|\tsuperkingdom\t|\n\
             561\t|\t2\t|\tgenus\t|\n\
             562\t|\t561\t|\tspecies\t|\n\
             511145\t|\t562\t|\tstrain\t|\n",
        )
        .unwrap();
        fs::write(
            &names,
            "1\t|\troot\t|\t\t|\tscientific name\t|\n\
             2\t|\tBacteria\t|\t\t|\tscientific name\t|\n\
             561\t|\tEscherichia\t|\t\t|\tscientific name\t|\n\
             562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n\
             511145\t|\tEscherichia coli K-12\t|\t\t|\tscientific name\t|\n",
        )
        .unwrap();

        let tax = Taxonomy::from_ncbi_dmp(&nodes, &names).unwrap();
        let d_strain = tax.dense_of(511145).unwrap();
        assert_eq!(tax.rank_of(d_strain), "S1");
        assert_eq!(
            tax.build_gtdb_lineage(d_strain),
            "d__Bacteria;g__Escherichia;s__Escherichia coli"
        );

        let ktax = dir.join("ktaxonomy.tsv");
        fs::write(
            &ktax,
            "1\t|\t1\t|\tR\t|\t0\t|\troot\n\
             2\t|\t1\t|\tD\t|\t1\t|\tBacteria\n\
             562\t|\t2\t|\tS\t|\t2\t|\tEscherichia coli\n",
        )
        .unwrap();
        let tax2 = Taxonomy::from_ktaxonomy(&ktax).unwrap();
        let d_sp = tax2.dense_of(562).unwrap();
        assert_eq!(tax2.name_of(d_sp), "Escherichia coli");
        assert_eq!(tax2.rank_of(d_sp), "S");

        // Quick HLL cardinality sanity check.
        let mut hll = HllSketch::new();
        for i in 0u64..50_000 {
            hll.add_hash(mix64(i));
        }
        let est = hll.estimate();
        assert!(
            (47_000..=53_000).contains(&est),
            "HLL estimate {est} outside +/-6% of 50000"
        );

        // Quick RLE scan check on short sequence (< k).
        let cfg = MinimizerConfig::dna(31, 21, 0).unwrap();
        let tbl = CompactHashTable::with_capacity_pow2(1024);
        let mut scratch = MinimizerScratch::new(16);
        let mut hmap = HashMap::new();
        let mut rle = String::new();
        let s = scan_dna_sequence(b"ACGTACGT", &cfg, &tbl, &tax2, &mut scratch, &mut hmap, &mut rle, true);
        assert_eq!(s.total_kmers, 0);
        assert_eq!(rle, "0:0");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_use_names_and_spaced_seed_snp_tolerance() {
        let dir = temp_dir("use_names_snp");
        let seq = make_synthetic_dna(777, 2000);
        let fa = dir.join("sp_one.fasta");
        fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8_lossy(&seq))).unwrap();

        let lineage_tsv = dir.join("lineage.tsv");
        fs::write(
            &lineage_tsv,
            format!(
                "sp_one\td__Bacteria;p__P;c__C;o__O;f__F;g__GenOne;s__GenOne alpha\t{}\n",
                fa.display()
            ),
        )
        .unwrap();

        let db_path = dir.join("snp.tkdb");
        let cfg = MinimizerConfig::dna(31, 25, 4).unwrap();
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv),
            genomes: vec![],
            seqid2taxid: None,
            config: cfg,
            translate_refs: false,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();

        // Introduce 5% random point mutations into a 1000 bp query; spaced seeds still classify accurately.
        let mut mutated = seq[200..1200].to_vec();
        for pos in (10..mutated.len()).step_by(20) {
            mutated[pos] = match mutated[pos] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let q_fa = dir.join("mutated.fasta");
        fs::write(&q_fa, format!(">q_mut\n{}\n", String::from_utf8_lossy(&mutated))).unwrap();

        let out_path = dir.join("use_names.tsv");
        let cstats = run_classify(&ClassifyOptions {
            db_path,
            inputs: vec![q_fa],
            paired: false,
            query_protein: false,
            threads: 2,
            confidence: 0.1,
            min_hit_groups: 2,
            use_names: true,
            output: Some(out_path.clone()),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        })
        .unwrap();
        assert_eq!(cstats.classified_items, 1);
        let text = fs::read_to_string(&out_path).unwrap();
        let cols: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
        assert_eq!(cols[0], "C");
        assert!(
            cols[2].starts_with("GenOne alpha (taxid "),
            "unexpected --use-names column 3: {}",
            cols[2]
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_report_diff_shifted_abundances() {
        let dir = temp_dir("rep_diff");
        let rep_a = dir.join("a.report");
        let rep_b = dir.join("b.report");
        fs::write(
            &rep_a,
            " 10.00\t10\t10\tU\t0\tunclassified\n\
              90.00\t90\t0\tR\t1\troot\n\
              90.00\t90\t0\tD\t2\t  Bacteria\n\
              60.00\t60\t60\tS\t10\t    Species A\n\
              30.00\t30\t30\tS\t11\t    Species B\n",
        )
        .unwrap();
        fs::write(
            &rep_b,
            " 10.00\t10\t10\tU\t0\tunclassified\n\
              90.00\t90\t0\tR\t1\troot\n\
              90.00\t90\t0\tD\t2\t  Bacteria\n\
              30.00\t30\t30\tS\t10\t    Species A\n\
              60.00\t60\t60\tS\t11\t    Species B\n",
        )
        .unwrap();
        let ra = parse_kraken_report(&rep_a).unwrap();
        let rb = parse_kraken_report(&rep_b).unwrap();
        let (summaries, deltas) = compare_reports(&ra, &rb, &["S"]);
        assert_eq!(summaries.len(), 1);
        assert!((summaries[0].l1_pct - 60.0).abs() < 1e-6);
        assert!((summaries[0].bray_curtis - (1.0 / 3.0)).abs() < 1e-6);
        assert_eq!(deltas.len(), 2);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_build_auto_retries_on_undersized_capacity() {
        let dir = temp_dir("auto_retry");
        let seq = make_synthetic_dna(4242, 8000);
        let fa = dir.join("big.fasta");
        fs::write(&fa, format!(">c1\n{}\n", String::from_utf8_lossy(&seq))).unwrap();
        let lineage_tsv = dir.join("lineage.tsv");
        fs::write(
            &lineage_tsv,
            format!("big\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G one\t{}\n", fa.display()),
        )
        .unwrap();
        let db_path = dir.join("retry.tkdb");
        let cfg = MinimizerConfig::dna(31, 21, 0).unwrap();
        // Force initial capacity=1024 on ~1400 distinct minimizers -> triggers TableFull retry to 2048+.
        let (_db, stats) = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv),
            genomes: vec![],
            seqid2taxid: None,
            config: cfg,
            translate_refs: false,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: Some(1024),
            out_db: db_path,
        })
        .unwrap();
        assert!(stats.table_capacity >= 2048);
        assert!(stats.occupied_slots > 1000);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_classify_write_failure_does_not_hang() {
        let dir = temp_dir("write_fail_no_hang");
        let seq = make_synthetic_dna(1337, 4000);
        let fa = dir.join("ref_a.fasta");
        fs::write(&fa, format!(">c1\n{}\n", String::from_utf8_lossy(&seq))).unwrap();
        let lineage_tsv = dir.join("lineage.tsv");
        fs::write(
            &lineage_tsv,
            format!(
                "ref_a\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G one\t{}\n",
                fa.display()
            ),
        )
        .unwrap();
        let db_path = dir.join("wf.tkdb");
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();

        // Emit 35,000 reads (> 17 batches of 2048) so both bounded channels fill completely.
        let reads_path = dir.join("many_reads.fasta");
        {
            let mut f = std::io::BufWriter::new(fs::File::create(&reads_path).unwrap());
            let read_str = std::str::from_utf8(&seq[0..80]).unwrap();
            for i in 0..35_000usize {
                writeln!(f, ">r{i}\n{read_str}").unwrap();
            }
        }

        let dev_full = PathBuf::from("/dev/full");
        if dev_full.exists() {
            let t0 = Instant::now();
            let res = run_classify(&ClassifyOptions {
                db_path,
                inputs: vec![reads_path],
                paired: false,
                query_protein: false,
                threads: 2,
                confidence: 0.0,
                min_hit_groups: 1,
                use_names: false,
                output: Some(dev_full),
                report: None,
                report_zero_counts: false,
                contig_tsv: None,
                max_reads: None,
            });
            assert!(res.is_err(), "expected write error to /dev/full");
            assert!(
                t0.elapsed().as_secs() < 10,
                "classify took too long on write error: {:?}",
                t0.elapsed()
            );
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_build_gtdb_ncbi_stem_matching_and_unmatched_rejection() {
        let dir = temp_dir("stem_match");
        let fa1 = dir.join("GCF_000005845.2_ASM584v2_genomic.fna");
        let fa2 = dir.join("GCF_C_genomic.fna");
        let fa_unmatched = dir.join("mystery_genome.fna");
        fs::write(
            &fa1,
            format!(">c1\n{}\n", String::from_utf8_lossy(&make_synthetic_dna(11, 1500))),
        )
        .unwrap();
        fs::write(
            &fa2,
            format!(">c2\n{}\n", String::from_utf8_lossy(&make_synthetic_dna(22, 1500))),
        )
        .unwrap();
        fs::write(
            &fa_unmatched,
            format!(">c3\n{}\n", String::from_utf8_lossy(&make_synthetic_dna(33, 1500))),
        )
        .unwrap();

        let lineage_tsv = dir.join("lin.tsv");
        fs::write(
            &lineage_tsv,
            "RS_GCF_000005845.2\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 one\n\
             GCF_C\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G2;s__G2 two\n",
        )
        .unwrap();

        // NCBI/GTDB assembly stems resolve automatically without dropping files.
        let db_ok = dir.join("ok.tkdb");
        let (_db, stats) = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv.clone()),
            genomes: vec![fa1.clone(), fa2.clone()],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_ok,
        })
        .unwrap();
        assert_eq!(stats.num_files, 2);
        assert_eq!(stats.num_seqs, 2);
        assert_eq!(stats.skipped_seqs, 0);

        // Unmatched genome file fails loudly by default.
        let db_fail = dir.join("fail.tkdb");
        let err = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv.clone()),
            genomes: vec![fa1.clone(), fa_unmatched.clone()],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_fail,
        });
        assert!(err.is_err(), "expected error on unmatched reference file");

        // Explicit allow_unmatched warns and records skipped_seqs.
        let db_allow = dir.join("allow.tkdb");
        let (_db, stats2) = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lineage_tsv),
            genomes: vec![fa1, fa_unmatched],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: true,
            threads: 2,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_allow,
        })
        .unwrap();
        assert_eq!(stats2.num_seqs, 1);
        assert_eq!(stats2.skipped_seqs, 1);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_protein_gcode_4_and_25_translation_and_rejection() {
        assert!(MinimizerConfig::protein(10, 7, 99).is_err());

        let dir = temp_dir("gcode_4_25");
        // 18 codons with internal TGA at codon positions 6 and 12:
        // Under table 11, every contiguous ORF segment is <= 6 aa (< k=10), so 0 protein k-mers exist.
        // Under table 4 (TGA->W) and table 25 (TGA->G), full 18-aa peptide is continuous.
        let dna = b"ATGAAACTGATTGCTGTTTGAGAACTGGCGAAAGATTGACTGTTTACCGTTCAG";
        let aa_g4 = "MKLIAVWELAKDWLFTVQ";
        let aa_g25 = "MKLIAVGELAKDGLFTVQ";

        let fa = dir.join("myco.fna");
        fs::write(&fa, format!(">m1\n{}\n", std::str::from_utf8(dna).unwrap())).unwrap();
        let lin = dir.join("lin.tsv");
        fs::write(
            &lin,
            format!(
                "myco\td__Bacteria;p__P;c__C;o__O;f__F;g__Mycoplasma;s__Mycoplasma sp\t{}\n",
                fa.display()
            ),
        )
        .unwrap();

        let q4 = dir.join("q4.faa");
        let q25 = dir.join("q25.faa");
        fs::write(&q4, format!(">q4\n{aa_g4}\n")).unwrap();
        fs::write(&q25, format!(">q25\n{aa_g25}\n")).unwrap();

        let db4 = dir.join("g4.tkdb");
        let (_d4, s4) = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin.clone()),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::protein(10, 7, 4).unwrap(),
            translate_refs: true,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: None,
            out_db: db4.clone(),
        })
        .unwrap();
        assert!(s4.occupied_slots > 0);

        let c4_hit = run_classify(&ClassifyOptions {
            db_path: db4.clone(),
            inputs: vec![q4.clone()],
            paired: false,
            query_protein: true,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dir.join("c4_hit.out")),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        })
        .unwrap();
        assert_eq!(c4_hit.classified_items, 1, "gcode 4 must translate TGA as W");

        let c4_miss = run_classify(&ClassifyOptions {
            db_path: db4,
            inputs: vec![q25.clone()],
            paired: false,
            query_protein: true,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dir.join("c4_miss.out")),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        })
        .unwrap();
        assert_eq!(c4_miss.classified_items, 0, "gcode 4 must not match G translation");

        let db25 = dir.join("g25.tkdb");
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::protein(10, 7, 25).unwrap(),
            translate_refs: true,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: None,
            out_db: db25.clone(),
        })
        .unwrap();

        let c25_hit = run_classify(&ClassifyOptions {
            db_path: db25,
            inputs: vec![q25],
            paired: false,
            query_protein: true,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dir.join("c25_hit.out")),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        })
        .unwrap();
        assert_eq!(c25_hit.classified_items, 1, "gcode 25 must translate TGA as G");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_protein_without_translate_refs_rejects_nucleotide_fasta() {
        let dir = temp_dir("prot_reject_dna");
        let fa_dna = dir.join("dna_ref.fna");
        fs::write(
            &fa_dna,
            format!(">dna1\n{}\n", String::from_utf8_lossy(&make_synthetic_dna(555, 500))),
        )
        .unwrap();
        let lin = dir.join("lin.tsv");
        fs::write(
            &lin,
            format!(
                "dna_ref\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G one\t{}\n",
                fa_dna.display()
            ),
        )
        .unwrap();

        let res = build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::protein(12, 9, 11).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: None,
            out_db: dir.join("bad.tkdb"),
        });
        assert!(res.is_err(), "DNA FASTA without --translate-refs must fail in protein mode");
        let msg = res.err().unwrap().to_string();
        assert!(
            msg.contains("--translate-refs"),
            "error should advise --translate-refs, got: {msg}"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_tkdb_byte_reproducible_across_threads() {
        let dir = temp_dir("tkdb_repro");
        let mut lin_body = String::new();
        for g in 0..6usize {
            let fa = dir.join(format!("gen_{g}.fna"));
            let seq = make_synthetic_dna(9000 + g as u64, 12_000);
            fs::write(&fa, format!(">c{g}\n{}\n", String::from_utf8_lossy(&seq))).unwrap();
            lin_body.push_str(&format!(
                "gen_{g}\td__Bacteria;p__P;c__C;o__O;f__F;g__G{g};s__G{g} sp\t{}\n",
                fa.display()
            ));
        }
        let lin = dir.join("lin.tsv");
        fs::write(&lin, lin_body).unwrap();

        let db_t1 = dir.join("t1.tkdb");
        let db_t4a = dir.join("t4a.tkdb");
        let db_t4b = dir.join("t4b.tkdb");
        for (path, thr) in [(&db_t1, 1usize), (&db_t4a, 4usize), (&db_t4b, 4usize)] {
            build_database(&BuildOptions {
                taxonomy_source: TaxonomySource::LineageTsv(lin.clone()),
                genomes: vec![],
                seqid2taxid: None,
                config: MinimizerConfig::dna(31, 21, 2).unwrap(),
                translate_refs: false,
                allow_unmatched: false,
                threads: thr,
                max_load: 0.65,
                capacity_override: None,
                out_db: path.clone(),
            })
            .unwrap();
        }

        let b1 = fs::read(&db_t1).unwrap();
        let b4a = fs::read(&db_t4a).unwrap();
        let b4b = fs::read(&db_t4b).unwrap();
        assert_eq!(b1, b4a, ".tkdb differed between -t 1 and -t 4");
        assert_eq!(b4a, b4b, ".tkdb differed between repeated -t 4 runs");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_conflicting_aliases_rejected_and_exact_filename_wins() {
        let dir = temp_dir("alias_conflict");
        let seq = make_synthetic_dna(1234, 1500);
        let fa = dir.join("x_genomic.fa");
        fs::write(&fa, format!(">c1\n{}\n", String::from_utf8_lossy(&seq))).unwrap();

        // Two rows colliding on derived alias "x" must fail in both row orders.
        let alias_ab = dir.join("alias_ab.tsv");
        fs::write(
            &alias_ab,
            "x_protein\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Alpha\n\
             RS_x\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Beta\n",
        )
        .unwrap();
        let alias_ba = dir.join("alias_ba.tsv");
        fs::write(
            &alias_ba,
            "RS_x\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Beta\n\
             x_protein\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Alpha\n",
        )
        .unwrap();

        for (tag, lin) in [("ab", &alias_ab), ("ba", &alias_ba)] {
            let res = build_database(&BuildOptions {
                taxonomy_source: TaxonomySource::LineageTsv(lin.clone()),
                genomes: vec![fa.clone()],
                seqid2taxid: None,
                config: MinimizerConfig::dna(31, 21, 0).unwrap(),
                translate_refs: false,
                allow_unmatched: false,
                threads: 1,
                max_load: 0.65,
                capacity_override: None,
                out_db: dir.join(format!("conflict_{tag}.tkdb")),
            });
            assert!(
                res.is_err(),
                "expected conflicting alias error for row order {tag}"
            );
        }

        // Literal filename must take precedence over derived alias regardless of row order.
        let exact_ab = dir.join("exact_ab.tsv");
        fs::write(
            &exact_ab,
            "x\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Alpha\n\
             x_genomic.fa\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Beta\n",
        )
        .unwrap();
        let exact_ba = dir.join("exact_ba.tsv");
        fs::write(
            &exact_ba,
            "x_genomic.fa\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Beta\n\
             x\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__Alpha\n",
        )
        .unwrap();

        for (tag, lin) in [("ab", &exact_ab), ("ba", &exact_ba)] {
            let db_path = dir.join(format!("exact_{tag}.tkdb"));
            build_database(&BuildOptions {
                taxonomy_source: TaxonomySource::LineageTsv(lin.clone()),
                genomes: vec![fa.clone()],
                seqid2taxid: None,
                config: MinimizerConfig::dna(31, 21, 0).unwrap(),
                translate_refs: false,
                allow_unmatched: false,
                threads: 1,
                max_load: 0.65,
                capacity_override: None,
                out_db: db_path.clone(),
            })
            .unwrap();
            let out = dir.join(format!("exact_{tag}.out"));
            run_classify(&ClassifyOptions {
                db_path,
                inputs: vec![fa.clone()],
                paired: false,
                query_protein: false,
                threads: 1,
                confidence: 0.0,
                min_hit_groups: 1,
                use_names: true,
                output: Some(out.clone()),
                report: None,
                report_zero_counts: false,
                contig_tsv: None,
                max_reads: None,
            })
            .unwrap();
            let text = fs::read_to_string(&out).unwrap();
            assert!(
                text.contains("Beta"),
                "literal filename must resolve to Beta for order {tag}, got: {text}"
            );
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_classify_rejects_input_output_path_and_inode_collisions() {
        let dir = temp_dir("io_collision");
        let seq = make_synthetic_dna(2222, 1500);
        let fa = dir.join("input.fa");
        let fa_content = format!(">r1\n{}\n", String::from_utf8_lossy(&seq));
        fs::write(&fa, &fa_content).unwrap();

        let lin = dir.join("lin.tsv");
        fs::write(
            &lin,
            format!("input\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G one\t{}\n", fa.display()),
        )
        .unwrap();
        let db_path = dir.join("col.tkdb");
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();

        // Direct path collision.
        let r_same = run_classify(&ClassifyOptions {
            db_path: db_path.clone(),
            inputs: vec![fa.clone()],
            paired: false,
            query_protein: false,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(fa.clone()),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        });
        assert!(r_same.is_err(), "same input/output path must be rejected");
        assert_eq!(fs::read_to_string(&fa).unwrap(), fa_content, "input must stay intact");

        // Hardlink and symlink inode collisions.
        let hard = dir.join("hard_alias.fa");
        fs::hard_link(&fa, &hard).unwrap();
        let r_hard = run_classify(&ClassifyOptions {
            db_path: db_path.clone(),
            inputs: vec![fa.clone()],
            paired: false,
            query_protein: false,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(hard.clone()),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        });
        assert!(r_hard.is_err(), "hardlink input/output collision must be rejected");
        assert_eq!(fs::read_to_string(&fa).unwrap(), fa_content);

        #[cfg(unix)]
        {
            let sym = dir.join("sym_alias.fa");
            std::os::unix::fs::symlink(&fa, &sym).unwrap();
            let r_sym = run_classify(&ClassifyOptions {
                db_path: db_path.clone(),
                inputs: vec![fa.clone()],
                paired: false,
                query_protein: false,
                threads: 1,
                confidence: 0.0,
                min_hit_groups: 1,
                use_names: false,
                output: None,
                report: None,
                report_zero_counts: false,
                contig_tsv: Some(sym),
                max_reads: None,
            });
            assert!(r_sym.is_err(), "symlink input/contig-tsv collision must be rejected");
            assert_eq!(fs::read_to_string(&fa).unwrap(), fa_content);
        }

        // Report colliding with output.
        let dup_out = dir.join("dup.tsv");
        let r_dup = run_classify(&ClassifyOptions {
            db_path,
            inputs: vec![fa],
            paired: false,
            query_protein: false,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dup_out.clone()),
            report: Some(dup_out),
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        });
        assert!(r_dup.is_err(), "colliding output and report paths must be rejected");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_paired_unequal_length_rejected_and_max_reads_zero() {
        let dir = temp_dir("paired_and_max_reads");
        let seq = make_synthetic_dna(3333, 1500);
        let ref_fa = dir.join("ref.fa");
        fs::write(&ref_fa, format!(">c1\n{}\n", String::from_utf8_lossy(&seq))).unwrap();
        let lin = dir.join("lin.tsv");
        fs::write(
            &lin,
            format!("ref\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G one\t{}\n", ref_fa.display()),
        )
        .unwrap();
        let db_path = dir.join("pm.tkdb");
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();

        let s1 = std::str::from_utf8(&seq[0..120]).unwrap();
        let s2 = std::str::from_utf8(&seq[120..240]).unwrap();
        let two_rec = dir.join("both.fa");
        let one_rec = dir.join("single.fa");
        fs::write(&two_rec, format!(">r1/1\n{s1}\n>r2/1\n{s2}\n")).unwrap();
        fs::write(&one_rec, format!(">r1/2\n{s1}\n")).unwrap();

        // Unequal paired files must fail with pair number and offending file.
        let err_r2_short = run_classify(&ClassifyOptions {
            db_path: db_path.clone(),
            inputs: vec![two_rec.clone(), one_rec.clone()],
            paired: true,
            query_protein: false,
            threads: 2,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dir.join("p1.out")),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        });
        assert!(err_r2_short.is_err(), "unequal paired inputs (R2 short) must fail");
        let msg1 = err_r2_short.err().unwrap().to_string();
        assert!(msg1.contains("pair 2") && msg1.contains("single.fa"), "unexpected error: {msg1}");

        let err_r1_short = run_classify(&ClassifyOptions {
            db_path: db_path.clone(),
            inputs: vec![one_rec.clone(), two_rec.clone()],
            paired: true,
            query_protein: false,
            threads: 2,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dir.join("p2.out")),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        });
        assert!(err_r1_short.is_err(), "unequal paired inputs (R1 short) must fail");
        let msg2 = err_r1_short.err().unwrap().to_string();
        assert!(msg2.contains("pair 2") && msg2.contains("single.fa"), "unexpected error: {msg2}");

        // --max-reads 0 emits 0 records for both single-end and paired-end.
        let out_zero_se = dir.join("zero_se.out");
        let st_se = run_classify(&ClassifyOptions {
            db_path: db_path.clone(),
            inputs: vec![two_rec.clone()],
            paired: false,
            query_protein: false,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(out_zero_se.clone()),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: Some(0),
        })
        .unwrap();
        assert_eq!(st_se.total_items, 0);
        assert!(fs::read_to_string(&out_zero_se).unwrap().is_empty());

        let out_zero_pe = dir.join("zero_pe.out");
        let st_pe = run_classify(&ClassifyOptions {
            db_path,
            inputs: vec![two_rec, one_rec],
            paired: true,
            query_protein: false,
            threads: 1,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(out_zero_pe.clone()),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: Some(0),
        })
        .unwrap();
        assert_eq!(st_pe.total_items, 0);
        assert!(fs::read_to_string(&out_zero_pe).unwrap().is_empty());

        let _ = fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn test_deterministic_build_bounded_buffering_when_job0_stalls() {
        let dir = temp_dir("bounded_build");
        let n_files = 24usize;
        let fifo0 = dir.join("gen_00.fa");
        let fifo16 = dir.join("gen_16.fa");
        assert!(process::Command::new("mkfifo").arg(&fifo0).status().unwrap().success());
        assert!(process::Command::new("mkfifo").arg(&fifo16).status().unwrap().success());

        let seq0 = make_synthetic_dna(7000, 1200);
        let seq16 = make_synthetic_dna(7016, 1200);
        let mut lin_body = String::new();
        let mut lin_ref_body = String::new();
        let reg0 = dir.join("ref_00.fa");
        let reg16 = dir.join("ref_16.fa");
        fs::write(&reg0, format!(">c0\n{}\n", String::from_utf8_lossy(&seq0))).unwrap();
        fs::write(&reg16, format!(">c16\n{}\n", String::from_utf8_lossy(&seq16))).unwrap();

        for i in 0..n_files {
            let gid = format!("gen_{i:02}");
            let tax = format!("d__Bacteria;p__P;c__C;o__O;f__F;g__G{i};s__G{i} sp");
            if i == 0 {
                lin_body.push_str(&format!("{gid}\t{tax}\t{}\n", fifo0.display()));
                lin_ref_body.push_str(&format!("{gid}\t{tax}\t{}\n", reg0.display()));
            } else if i == 16 {
                lin_body.push_str(&format!("{gid}\t{tax}\t{}\n", fifo16.display()));
                lin_ref_body.push_str(&format!("{gid}\t{tax}\t{}\n", reg16.display()));
            } else {
                let fa = dir.join(format!("{gid}.fa"));
                let seq = make_synthetic_dna(7000 + i as u64, 1200);
                fs::write(&fa, format!(">c{i}\n{}\n", String::from_utf8_lossy(&seq))).unwrap();
                lin_body.push_str(&format!("{gid}\t{tax}\t{}\n", fa.display()));
                lin_ref_body.push_str(&format!("{gid}\t{tax}\t{}\n", fa.display()));
            }
        }

        let lin_fifo = dir.join("lin_fifo.tsv");
        let lin_ref = dir.join("lin_ref.tsv");
        fs::write(&lin_fifo, lin_body).unwrap();
        fs::write(&lin_ref, lin_ref_body).unwrap();

        let db_ref = dir.join("ref_t1.tkdb");
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin_ref),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: Some(16384),
            out_db: db_ref.clone(),
        })
        .unwrap();

        let db_fifo = dir.join("fifo_t2.tkdb");
        let db_fifo_cl = db_fifo.clone();
        let builder = std::thread::spawn(move || {
            build_database(&BuildOptions {
                taxonomy_source: TaxonomySource::LineageTsv(lin_fifo),
                genomes: vec![],
                seqid2taxid: None,
                config: MinimizerConfig::dna(31, 21, 0).unwrap(),
                translate_refs: false,
                allow_unmatched: false,
                threads: 2,
                max_load: 0.65,
                capacity_override: Some(16384),
                out_db: db_fifo_cl,
            })
        });

        // Open FIFO 0 for writing and stall it before writing any data.
        let mut w0 = fs::OpenOptions::new().write(true).open(&fifo0).unwrap();

        // Probe FIFO 16 in a helper thread: bounded lookahead must prevent worker 2
        // from opening job 16 while job 0 is stalled.
        let (tx16, rx16) = std::sync::mpsc::channel();
        let fifo16_cl = fifo16.clone();
        let t16 = std::thread::spawn(move || {
            let mut w16 = fs::OpenOptions::new().write(true).open(&fifo16_cl).unwrap();
            let _ = tx16.send(());
            writeln!(w16, ">c16\n{}", String::from_utf8_lossy(&seq16)).unwrap();
        });

        assert!(
            rx16.recv_timeout(std::time::Duration::from_millis(200)).is_err(),
            "worker opened job 16 while job 0 was stalled; build buffering is unbounded"
        );

        // Release job 0; job 16 must then open and the build must match the -t 1 reference.
        writeln!(w0, ">c0\n{}", String::from_utf8_lossy(&seq0)).unwrap();
        drop(w0);

        rx16.recv_timeout(std::time::Duration::from_secs(5))
            .expect("job 16 did not open after job 0 finished");
        t16.join().unwrap();
        builder.join().unwrap().unwrap();

        assert_eq!(
            fs::read(&db_ref).unwrap(),
            fs::read(&db_fifo).unwrap(),
            "bounded parallel build must remain byte-identical to single-threaded build"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn test_classify_write_error_returns_promptly_on_open_input_pipe() {
        let dev_full = PathBuf::from("/dev/full");
        if !dev_full.exists() {
            return;
        }
        let dir = temp_dir("open_pipe_write_err");
        let seq = make_synthetic_dna(4444, 1500);
        let fa = dir.join("ref.fa");
        fs::write(&fa, format!(">c1\n{}\n", String::from_utf8_lossy(&seq))).unwrap();
        let lin = dir.join("lin.tsv");
        fs::write(
            &lin,
            format!("ref\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G one\t{}\n", fa.display()),
        )
        .unwrap();
        let db_path = dir.join("pipe.tkdb");
        build_database(&BuildOptions {
            taxonomy_source: TaxonomySource::LineageTsv(lin),
            genomes: vec![],
            seqid2taxid: None,
            config: MinimizerConfig::dna(31, 21, 0).unwrap(),
            translate_refs: false,
            allow_unmatched: false,
            threads: 1,
            max_load: 0.65,
            capacity_override: None,
            out_db: db_path.clone(),
        })
        .unwrap();

        let fifo = dir.join("in.fa");
        assert!(process::Command::new("mkfifo").arg(&fifo).status().unwrap().success());

        let (release_tx, release_rx) = std::sync::mpsc::channel::<()>();
        let fifo_w = fifo.clone();
        let read_seq = std::str::from_utf8(&seq[0..80]).unwrap().to_string();
        let writer = std::thread::spawn(move || {
            let mut f = std::io::BufWriter::new(
                fs::OpenOptions::new().write(true).open(&fifo_w).unwrap(),
            );
            let long_prefix = "x".repeat(300);
            // Write 2049 FASTA records so record 2048 terminates and flushes the
            // 2048-record batch while the producer stays blocked on record 2049.
            for i in 0..2049usize {
                if writeln!(f, ">{long_prefix}_{i}\n{read_seq}").is_err() {
                    break;
                }
            }
            let _ = f.flush();
            // Keep write end open until run_classify returns on the write error.
            let _ = release_rx.recv();
        });

        let t0 = Instant::now();
        let res = run_classify(&ClassifyOptions {
            db_path,
            inputs: vec![fifo],
            paired: false,
            query_protein: false,
            threads: 2,
            confidence: 0.0,
            min_hit_groups: 1,
            use_names: false,
            output: Some(dev_full),
            report: None,
            report_zero_counts: false,
            contig_tsv: None,
            max_reads: None,
        });
        let elapsed = t0.elapsed();
        let _ = release_tx.send(());
        let _ = writer.join();

        assert!(res.is_err(), "expected /dev/full write error");
        assert!(
            elapsed < std::time::Duration::from_secs(3),
            "classify waited too long on open input pipe after write error: {:?}",
            elapsed
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
