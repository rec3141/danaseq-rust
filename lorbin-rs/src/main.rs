//! lorbin-rs: zero-dependency pure-Rust long-read and metagenomic binner implementing
//! the essence of LorBin (long-contig chromosome seed extraction + adaptive 4-mer/5-mer
//! multi-kmer CLR + coverage iterative Leiden/CPM clustering + marker splitting).

mod cluster;
mod features;
mod graph;
mod gzip;
mod io;
mod leiden;
mod markers;
mod rng;
mod seeds;

use crate::cluster::run_stage2_and_finalize;
use crate::features::{build_from_fasta, build_from_precomputed};
use crate::io::{
    read_depths, read_fasta, read_features_tsv, read_flye_circular, read_markers,
    write_bins_fasta, write_bins_tsv, Contig,
};
use crate::markers::MarkerIndex;
use crate::seeds::extract_chromosome_seeds;
use std::collections::HashSet;
use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

struct Config {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    assembly_info: Option<PathBuf>,
    features: Option<PathBuf>,
    markers: Option<PathBuf>,
    output: PathBuf,
    bins_dir: Option<PathBuf>,
    bin_length: usize,
    min_contig: usize,
    threads: usize,
    seed: u64,
    enable_seeds: bool,
}

fn print_usage() {
    eprintln!(
        "lorbin-rs 0.1.0 — Zero-dependency pure-Rust LorBin-inspired long-read metagenomic binner\n\
         \n\
         ALGORITHM NOTES:\n\
           Implements a LorBin-inspired two-stage pipeline: (1) long-contig (>= 500 kb) chromosome\n\
           seed extraction with protected recruitment, and (2) adaptive 4-mer/5-mer CLR + coverage\n\
           iterative Leiden (CPM/RB) clustering with optional marker-guided splitting and cosine\n\
           recruitment. Contigs with zero valid 4-mers or >50% ambiguous bases are left unbinned.\n\
         \n\
         USAGE:\n\
           lorbin-rs -fa <assembly.fa[.gz]> [-a <depths.txt|assembly_info.txt>] -o <lorbin_bins.tsv> [OPTIONS]\n\
           lorbin-rs --features <features.tsv> -o <lorbin_bins.tsv> [OPTIONS]\n\
         \n\
         OPTIONS:\n\
           -fa, --fasta <path>          Assembly FASTA (plain or .gz)\n\
           -a,  --depths <path>         JGI depths.txt, Flye assembly_info.txt, or contig-depth TSV\n\
                --assembly-info <path>  Optional Flye assembly_info.txt for circularity flags\n\
                --features <path>       Optional precomputed 4-mer CLR + depths TSV\n\
                --markers <path>        Optional SCG markers (JSON, HMMER tblout, or TSV)\n\
                --bin-length <bp>       Minimum total bin length in bp [default: 200000]\n\
                --min-contig <bp>       Minimum contig length in bp [default: 1500]\n\
           -t,  --threads <n>           Worker threads [default: 2]\n\
                --seed <u64>            Deterministic RNG seed [default: 42]\n\
           -o,  --output <path>         Output DAS_Tool TSV (contig\\tbin)\n\
                --bins-dir <dir>        Optional output directory for lorbin_rs_NNN.fa files\n\
                --no-seeds              Disable Stage 1 chromosome seed extraction\n\
           -h,  --help                  Print help\n\
           -V,  --version               Print version"
    );
}

fn parse_args() -> Result<Config, String> {
    let args: Vec<String> = env::args().collect();
    if args.len() <= 1 {
        print_usage();
        process::exit(1);
    }

    let mut fasta: Option<PathBuf> = None;
    let mut depths: Option<PathBuf> = None;
    let mut assembly_info: Option<PathBuf> = None;
    let mut features: Option<PathBuf> = None;
    let mut markers: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut bins_dir: Option<PathBuf> = None;
    let mut bin_length: usize = 200_000;
    let mut min_contig: usize = 1_500;
    let mut threads: usize = 2;
    let mut seed: u64 = 42;
    let mut enable_seeds = true;

    let mut i = 1usize;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("lorbin-rs 0.1.0");
                process::exit(0);
            }
            "-fa" | "--fasta" => {
                i += 1;
                fasta = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --fasta")?,
                ));
            }
            "-a" | "--depths" => {
                i += 1;
                depths = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --depths")?,
                ));
            }
            "--assembly-info" => {
                i += 1;
                assembly_info = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --assembly-info")?,
                ));
            }
            "--features" => {
                i += 1;
                features = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --features")?,
                ));
            }
            "--markers" => {
                i += 1;
                markers = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --markers")?,
                ));
            }
            "-o" | "--output" => {
                i += 1;
                output = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --output")?,
                ));
            }
            "--bins-dir" => {
                i += 1;
                bins_dir = Some(PathBuf::from(
                    args.get(i).ok_or("Missing value for --bins-dir")?,
                ));
            }
            "--bin-length" | "--bin_length" | "--min-bin-length" => {
                i += 1;
                bin_length = args
                    .get(i)
                    .ok_or("Missing value for --bin-length")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid integer for --bin-length")?;
            }
            "--min-contig" | "--min_contig" | "--min-len" => {
                i += 1;
                min_contig = args
                    .get(i)
                    .ok_or("Missing value for --min-contig")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid integer for --min-contig")?;
            }
            "-t" | "--threads" | "--num_process" => {
                i += 1;
                threads = args
                    .get(i)
                    .ok_or("Missing value for --threads")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid integer for --threads")?
                    .max(1);
            }
            "--seed" => {
                i += 1;
                seed = args
                    .get(i)
                    .ok_or("Missing value for --seed")?
                    .parse::<u64>()
                    .map_err(|_| "Invalid integer for --seed")?;
            }
            "--no-seeds" => {
                enable_seeds = false;
            }
            other => {
                return Err(format!("Unknown argument: {}", other));
            }
        }
        i += 1;
    }

    if fasta.is_none() && features.is_none() {
        return Err("Either -fa/--fasta or --features must be provided".to_string());
    }
    let output = output.ok_or("Missing required -o/--output path")?;

    Ok(Config {
        fasta,
        depths,
        assembly_info,
        features,
        markers,
        output,
        bins_dir,
        bin_length,
        min_contig,
        threads,
        seed,
        enable_seeds,
    })
}

fn run(cfg: Config) -> Result<(), String> {
    let t0 = Instant::now();

    let extra_circular: HashSet<String> = if let Some(ref info_path) = cfg.assembly_info {
        read_flye_circular(info_path)?
    } else {
        HashSet::new()
    };

    let mut raw_contigs: Vec<Contig> = Vec::new();
    let ds = if let Some(ref feat_path) = cfg.features {
        let pf = read_features_tsv(feat_path, cfg.min_contig)?;
        eprintln!(
            "[lorbin-rs] loaded {} contigs (>= {} bp), {} depth samples from features in {:.2}s",
            pf.names.len(),
            cfg.min_contig,
            pf.n_samples,
            t0.elapsed().as_secs_f64()
        );
        build_from_precomputed(pf, &extra_circular, cfg.seed)
    } else {
        let fa_path = cfg.fasta.as_ref().unwrap();
        raw_contigs = read_fasta(fa_path, cfg.min_contig)?;
        let depth_table = if let Some(ref d_path) = cfg.depths {
            Some(read_depths(d_path)?)
        } else {
            None
        };
        let ds = build_from_fasta(
            &raw_contigs,
            depth_table.as_ref(),
            &extra_circular,
            cfg.threads,
            cfg.seed,
        );
        let n_circ = ds.is_circular.iter().filter(|&&c| c).count();
        let n_invalid_kmer = ds.valid_kmer.iter().filter(|&&v| !v).count();
        if n_invalid_kmer > 0 {
            eprintln!(
                "[lorbin-rs] skipped {} contig(s) with zero valid 4-mers or >50% ambiguous bases (left unbinned)",
                n_invalid_kmer
            );
        }
        eprintln!(
            "[lorbin-rs] extracted 4-mer+5-mer CLR for {} contigs (>= {} bp, {} valid, {} circular, {} depth samples) in {:.2}s",
            ds.n_contigs,
            cfg.min_contig,
            ds.n_contigs - n_invalid_kmer,
            n_circ,
            ds.n_samples,
            t0.elapsed().as_secs_f64()
        );
        ds
    };

    if ds.n_contigs == 0 {
        write_bins_tsv(&cfg.output, &[], &[], &[])?;
        eprintln!("[lorbin-rs] no contigs >= {} bp; wrote empty TSV", cfg.min_contig);
        return Ok(());
    }

    let markers = if let Some(ref mk_path) = cfg.markers {
        let known: HashSet<String> = ds.names.iter().cloned().collect();
        let mk_map = read_markers(mk_path, &known)?;
        let idx = MarkerIndex::from_map(&ds.names, &mk_map);
        eprintln!(
            "[lorbin-rs] loaded markers: {} marked contigs, {} unique families (m_ref={:.1})",
            idx.n_marked_contigs, idx.n_unique_markers, idx.m_ref
        );
        idx
    } else {
        MarkerIndex::empty(ds.n_contigs)
    };

    // Stage 1: Long-contig self-binning & chromosome seed extraction.
    let t1 = Instant::now();
    let stage1 = extract_chromosome_seeds(&ds, &markers, cfg.enable_seeds);
    eprintln!(
        "[lorbin-rs] stage 1 seeds: {} chromosome seeds, {} companion contigs recruited in {:.2}s",
        stage1.n_initial_seeds,
        stage1.n_recruited,
        t1.elapsed().as_secs_f64()
    );

    // Stage 2: Adaptive multi-kmer + coverage Leiden/CPM clustering, marker splitting, recruitment.
    let t2 = Instant::now();
    let summary = run_stage2_and_finalize(
        &ds,
        &markers,
        stage1,
        cfg.bin_length,
        cfg.threads,
        cfg.seed,
    );
    eprintln!(
        "[lorbin-rs] stage 2 done in {:.2}s: mode={} res={:.2} splits={} s2_recruited={} -> {} bins (>= {} bp)",
        t2.elapsed().as_secs_f64(),
        summary.selected_mode,
        summary.selected_resolution,
        summary.n_stage2_splits,
        summary.n_stage2_recruited,
        summary.n_bins,
        cfg.bin_length
    );

    let n_written = write_bins_tsv(&cfg.output, &ds.names, &ds.lengths, &summary.assignments)?;
    if let Some(ref bdir) = cfg.bins_dir {
        if !raw_contigs.is_empty() {
            write_bins_fasta(bdir, &raw_contigs, &summary.assignments, summary.n_bins)?;
        } else {
            eprintln!("[lorbin-rs] warning: --bins-dir requested without -fa FASTA; skipping FASTA emission");
        }
    }

    eprintln!(
        "[lorbin-rs] finished in {:.2}s: {} bins, {} binned contigs -> {}",
        t0.elapsed().as_secs_f64(),
        summary.n_bins,
        n_written,
        cfg.output.display()
    );
    Ok(())
}

fn main() {
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("[lorbin-rs] error: {}", e);
            process::exit(2);
        }
    };
    if let Err(e) = run(cfg) {
        eprintln!("[lorbin-rs] error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::{extract_kmer_clr_single, length_w5, KmerMaps, TNF4_DIM, TNF5_DIM};
    use crate::io::DepthTable;
    use crate::rng::Rng;
    use std::collections::HashMap;
    use std::fs;

    /// Generates a synthetic DNA contig with a specified nucleotide distribution and dinucleotide bias.
    fn synth_dna(len: usize, probs: [f64; 4], bias_seed: u64, seq_seed: u64) -> Vec<u8> {
        let mut brng = Rng::from_seed(bias_seed);
        let mut trans = [[0.0f64; 4]; 4];
        for prev in 0..4 {
            let mut sum = 0.0;
            for nxt in 0..4 {
                let w = probs[nxt] * (0.4 + 1.2 * brng.next_f64());
                trans[prev][nxt] = w;
                sum += w;
            }
            for nxt in 0..4 {
                trans[prev][nxt] /= sum;
            }
        }
        let bases = [b'A', b'C', b'G', b'T'];
        let mut rng = Rng::from_seed(seq_seed);
        let mut seq = Vec::with_capacity(len);
        let mut prev = rng.gen_range_usize(4);
        for _ in 0..len {
            let r = rng.next_f64();
            let mut acc = 0.0;
            let mut nxt = 3;
            for b in 0..4 {
                acc += trans[prev][b];
                if r <= acc {
                    nxt = b;
                    break;
                }
            }
            seq.push(bases[nxt]);
            prev = nxt;
        }
        seq
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect()
    }

    #[test]
    fn test_kmer_4mer_5mer_clr_extraction() {
        let maps = KmerMaps::build();
        let seq = synth_dna(25_000, [0.30, 0.20, 0.20, 0.30], 11, 101);
        let rc = revcomp(&seq);

        let mut f4 = vec![0.0f32; TNF4_DIM];
        let mut f5 = vec![0.0f32; TNF5_DIM];
        let mut r4 = vec![0.0f32; TNF4_DIM];
        let mut r5 = vec![0.0f32; TNF5_DIM];

        extract_kmer_clr_single(&seq, &maps, &mut f4, &mut f5);
        extract_kmer_clr_single(&rc, &maps, &mut r4, &mut r5);

        // CLR must be zero-centered and strictly reverse-complement invariant.
        let mean4: f32 = f4.iter().sum::<f32>() / (TNF4_DIM as f32);
        let mean5: f32 = f5.iter().sum::<f32>() / (TNF5_DIM as f32);
        assert!(mean4.abs() < 1e-4, "4-mer CLR mean not zero: {}", mean4);
        assert!(mean5.abs() < 1e-4, "5-mer CLR mean not zero: {}", mean5);

        for i in 0..TNF4_DIM {
            assert!((f4[i] - r4[i]).abs() < 1e-5, "4-mer RC mismatch at {}", i);
        }
        for i in 0..TNF5_DIM {
            assert!((f5[i] - r5[i]).abs() < 1e-5, "5-mer RC mismatch at {}", i);
        }

        // Adaptive 5-mer length weighting schedule.
        assert_eq!(length_w5(2_000), 0.0);
        assert_eq!(length_w5(4_000), 0.0);
        assert!(length_w5(10_000) > 0.5 && length_w5(10_000) < 0.7);
        assert_eq!(length_w5(20_000), 1.0);
        assert_eq!(length_w5(500_000), 1.0);
    }

    #[test]
    fn test_single_chromosome_seed_protection() {
        // 1 complete bacterial chromosome (600 kb, 40/40 markers, cov=150) +
        // 1 conflicting sister-strain contig (250 kb, 20 shared markers, cov=150) +
        // 12 fragmented yeast contigs (50 kb each = 600 kb, 0 markers, cov=20).
        let mut contigs = Vec::new();
        let mut depth_map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        let mut mk_map: HashMap<String, Vec<String>> = HashMap::new();

        contigs.push(Contig {
            name: "bact_chr".to_string(),
            seq: synth_dna(600_000, [0.22, 0.28, 0.28, 0.22], 1, 10),
        });
        depth_map.insert("bact_chr".to_string(), (vec![150.0], vec![200.0]));
        mk_map.insert(
            "bact_chr".to_string(),
            (0..40).map(|k| format!("SCG_{:02}", k)).collect(),
        );

        // Sister strain with nearly identical composition & coverage, but conflicting markers.
        contigs.push(Contig {
            name: "sister_strain_1".to_string(),
            seq: synth_dna(250_000, [0.22, 0.28, 0.28, 0.22], 1, 11),
        });
        depth_map.insert("sister_strain_1".to_string(), (vec![152.0], vec![200.0]));
        mk_map.insert(
            "sister_strain_1".to_string(),
            (0..20).map(|k| format!("SCG_{:02}", k)).collect(),
        );

        // 12 fragmented yeast contigs.
        for i in 0..12 {
            let nm = format!("yeast_{:02}", i);
            contigs.push(Contig {
                name: nm.clone(),
                seq: synth_dna(50_000, [0.32, 0.18, 0.18, 0.32], 2, 100 + i as u64),
            });
            depth_map.insert(nm, (vec![20.0 + (i % 3) as f32], vec![25.0]));
        }

        let dt = DepthTable {
            n_samples: 1,
            has_var: true,
            map: depth_map,
            circular: HashSet::from(["bact_chr".to_string()]),
        };
        let ds = build_from_fasta(&contigs, Some(&dt), &HashSet::new(), 2, 42);
        let markers = MarkerIndex::from_map(&ds.names, &mk_map);

        let s1 = extract_chromosome_seeds(&ds, &markers, true);
        assert_eq!(s1.n_initial_seeds, 1, "expected exactly 1 bacterial seed");
        assert!(s1.assigned[0], "bact_chr must be seeded");
        assert!(!s1.assigned[1], "conflicting sister strain must not enter bact_chr seed");

        let summary = run_stage2_and_finalize(&ds, &markers, s1, 200_000, 2, 42);
        let bact_bin = summary.assignments[0].expect("bact_chr must be binned");
        assert_ne!(
            summary.assignments[1],
            Some(bact_bin),
            "conflicting sister strain must never merge with complete chromosome seed"
        );
        // All yeast contigs should cluster cleanly together and separate from bact_chr.
        let yeast_bin = summary.assignments[2].expect("yeast contigs must form a bin");
        assert_ne!(yeast_bin, bact_bin);
        let yeast_in_same = (2..14)
            .filter(|&i| summary.assignments[i] == Some(yeast_bin))
            .count();
        assert!(
            yeast_in_same >= 10,
            "expected yeast cloud to bin together, got {}/12",
            yeast_in_same
        );
    }

    #[test]
    fn test_single_sample_and_multi_sample_clustering() {
        // Multi-sample test: two genomes with IDENTICAL composition (same Markov model!)
        // separated strictly by 4-sample differential coverage profiles.
        let mut contigs = Vec::new();
        let mut depth_map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();

        for i in 0..10 {
            let nm = format!("gA_{:02}", i);
            contigs.push(Contig {
                name: nm.clone(),
                seq: synth_dna(35_000, [0.25, 0.25, 0.25, 0.25], 77, 1000 + i as u64),
            });
            depth_map.insert(
                nm,
                (
                    vec![80.0 + (i % 4) as f32, 2.0, 45.0, 0.5],
                    vec![0.0; 4],
                ),
            );
        }
        for i in 0..10 {
            let nm = format!("gB_{:02}", i);
            contigs.push(Contig {
                name: nm.clone(),
                seq: synth_dna(35_000, [0.25, 0.25, 0.25, 0.25], 77, 2000 + i as u64),
            });
            depth_map.insert(
                nm,
                (
                    vec![1.0, 90.0 + (i % 4) as f32, 0.5, 50.0],
                    vec![0.0; 4],
                ),
            );
        }

        let dt = DepthTable {
            n_samples: 4,
            has_var: false,
            map: depth_map,
            circular: HashSet::new(),
        };
        let ds = build_from_fasta(&contigs, Some(&dt), &HashSet::new(), 2, 42);
        let markers = MarkerIndex::empty(ds.n_contigs);
        let s1 = extract_chromosome_seeds(&ds, &markers, true);
        let summary = run_stage2_and_finalize(&ds, &markers, s1, 200_000, 2, 42);

        let bin_a = summary.assignments[0].expect("genome A binned");
        let bin_b = summary.assignments[10].expect("genome B binned");
        assert_ne!(bin_a, bin_b, "multi-sample coverage must separate genome A and B");
        assert!((0..10).all(|i| summary.assignments[i] == Some(bin_a)));
        assert!((10..20).all(|i| summary.assignments[i] == Some(bin_b)));

        // Single-sample test: two genomes separated by composition + depth.
        let mut s_contigs = Vec::new();
        let mut s_depth: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        for i in 0..8 {
            let nm = format!("s1_{:02}", i);
            s_contigs.push(Contig {
                name: nm.clone(),
                seq: synth_dna(40_000, [0.35, 0.15, 0.15, 0.35], 3, 300 + i as u64),
            });
            s_depth.insert(nm, (vec![120.0 + (i % 3) as f32], vec![0.0]));
        }
        for i in 0..8 {
            let nm = format!("s2_{:02}", i);
            s_contigs.push(Contig {
                name: nm.clone(),
                seq: synth_dna(40_000, [0.15, 0.35, 0.35, 0.15], 4, 400 + i as u64),
            });
            s_depth.insert(nm, (vec![15.0 + (i % 3) as f32], vec![0.0]));
        }
        let sdt = DepthTable {
            n_samples: 1,
            has_var: false,
            map: s_depth,
            circular: HashSet::new(),
        };
        let sds = build_from_fasta(&s_contigs, Some(&sdt), &HashSet::new(), 2, 42);
        let smk = MarkerIndex::empty(sds.n_contigs);
        let ss1 = extract_chromosome_seeds(&sds, &smk, true);
        let ssum = run_stage2_and_finalize(&sds, &smk, ss1, 200_000, 2, 42);
        let sb1 = ssum.assignments[0].expect("s1 binned");
        let sb2 = ssum.assignments[8].expect("s2 binned");
        assert_ne!(sb1, sb2);
        assert!((0..8).all(|i| ssum.assignments[i] == Some(sb1)));
        assert!((8..16).all(|i| ssum.assignments[i] == Some(sb2)));
    }

    #[test]
    fn test_marker_split_guard() {
        // Two closely related strains with identical coverage and very similar composition,
        // each spread across 6 contigs (50 kb each = 300 kb) and carrying duplicate SCG markers.
        let mut contigs = Vec::new();
        let mut depth_map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        let mut mk_map: HashMap<String, Vec<String>> = HashMap::new();

        for strain in 0..2usize {
            let base_probs = if strain == 0 {
                [0.24, 0.26, 0.26, 0.24]
            } else {
                [0.25, 0.25, 0.25, 0.25]
            };
            let cov = if strain == 0 { 100.0 } else { 108.0 };
            for part in 0..6usize {
                let nm = format!("st{}_{:02}", strain, part);
                contigs.push(Contig {
                    name: nm.clone(),
                    seq: synth_dna(50_000, base_probs, 50 + strain as u64, 500 + (strain * 20 + part) as u64),
                });
                depth_map.insert(nm.clone(), (vec![cov], vec![0.0]));
                // Each strain carries markers 0..36 split evenly (6 markers per contig).
                let ms: Vec<String> = (part * 6..(part + 1) * 6)
                    .map(|k| format!("PF{:05}", k))
                    .collect();
                mk_map.insert(nm, ms);
            }
        }

        let dt = DepthTable {
            n_samples: 1,
            has_var: false,
            map: depth_map,
            circular: HashSet::new(),
        };
        let ds = build_from_fasta(&contigs, Some(&dt), &HashSet::new(), 2, 42);
        let markers = MarkerIndex::from_map(&ds.names, &mk_map);
        let s1 = extract_chromosome_seeds(&ds, &markers, true);
        let summary = run_stage2_and_finalize(&ds, &markers, s1, 200_000, 2, 42);

        // Verify no single bin merges both strains (max contamination <= 10%).
        let mut by_bin: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, b) in summary.assignments.iter().enumerate() {
            if let Some(bid) = b {
                by_bin.entry(*bid).or_default().push(i);
            }
        }
        assert!(by_bin.len() >= 2, "expected >= 2 separate strain bins, got {}", by_bin.len());
        let mut scratch = vec![0u16; markers.n_unique_markers];
        for members in by_bin.values() {
            let st = markers.eval_bin(members, &mut scratch);
            assert!(
                st.contamination <= 0.10,
                "bin contamination too high ({:.3}) after marker split guard",
                st.contamination
            );
        }
    }

    #[test]
    fn test_fasta_and_tsv_output_roundtrip() {
        let tmp = std::env::temp_dir().join(format!("lorbin_rs_test_{}", process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();

        let fa_path = tmp.join("asm.fa");
        let info_path = tmp.join("assembly_info.txt");
        let mk_path = tmp.join("markers.json");
        let out_tsv = tmp.join("lorbin_bins.tsv");
        let bins_dir = tmp.join("bins");

        let seq1 = synth_dna(250_000, [0.30, 0.20, 0.20, 0.30], 9, 90);
        let seq2 = synth_dna(250_000, [0.18, 0.32, 0.32, 0.18], 10, 91);
        let fa_text = format!(
            ">ctg1 description\n{}\n>ctg2\n{}\n",
            String::from_utf8(seq1.clone()).unwrap(),
            String::from_utf8(seq2.clone()).unwrap()
        );
        fs::write(&fa_path, fa_text).unwrap();

        let info_text = "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n\
                         ctg1\t250000\t200\tY\tN\t1\t*\t1\n\
                         ctg2\t250000\t40\tN\tN\t1\t*\t2\n";
        fs::write(&info_path, info_text).unwrap();

        let mk_text = r#"{"ctg1": ["PF001", "PF002"], "ctg2": ["PF001", "PF002"]}"#;
        fs::write(&mk_path, mk_text).unwrap();

        let contigs = read_fasta(&fa_path, 1500).unwrap();
        assert_eq!(contigs.len(), 2);
        let dt = read_depths(&info_path).unwrap();
        assert!(dt.circular.contains("ctg1"));
        assert!(!dt.circular.contains("ctg2"));
        assert_eq!(dt.map.get("ctg1").unwrap().0[0], 200.0);

        let known: HashSet<String> = contigs.iter().map(|c| c.name.clone()).collect();
        let mk_map = read_markers(&mk_path, &known).unwrap();
        assert_eq!(mk_map.get("ctg1").unwrap().len(), 2);

        let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
        let lengths: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
        let assignments = vec![Some(0), Some(1)];
        let written = write_bins_tsv(&out_tsv, &names, &lengths, &assignments).unwrap();
        assert_eq!(written, 2);
        write_bins_fasta(&bins_dir, &contigs, &assignments, 2).unwrap();

        let tsv_content = fs::read_to_string(&out_tsv).unwrap();
        assert!(tsv_content.contains("ctg1\tlorbin_rs_001"));
        assert!(tsv_content.contains("ctg2\tlorbin_rs_002"));

        let b1 = read_fasta(&bins_dir.join("lorbin_rs_001.fa"), 1).unwrap();
        let b2 = read_fasta(&bins_dir.join("lorbin_rs_002.fa"), 1).unwrap();
        assert_eq!(b1.len(), 1);
        assert_eq!(b1[0].name, "ctg1");
        assert_eq!(b1[0].seq, seq1);
        assert_eq!(b2.len(), 1);
        assert_eq!(b2[0].name, "ctg2");
        assert_eq!(b2[0].seq, seq2);

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_zero_kmer_and_high_n_contigs_left_unbinned() {
        // 30 valid 50%-GC contigs (10 kb each = 300 kb) plus:
        // - a 5 kb all-N contig (0 valid 4-mers; zero-CLR vector must not merge with 50%-GC contigs)
        // - a 600 kb circular all-N contig (must also be skipped by Stage 1 seed extraction)
        // - a 10 kb >50% ambiguous contig (60% N, 40% ACGT)
        let mut contigs = Vec::new();
        let mut depth_map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        for i in 0..30 {
            let nm = format!("gc50_{:02}", i);
            contigs.push(Contig {
                name: nm.clone(),
                seq: synth_dna(10_000, [0.25, 0.25, 0.25, 0.25], 11, 1000 + i as u64),
            });
            depth_map.insert(nm, (vec![30.0], vec![0.0]));
        }

        let idx_all_n_5k = contigs.len();
        contigs.push(Contig {
            name: "all_n_5k".to_string(),
            seq: vec![b'N'; 5_000],
        });
        depth_map.insert("all_n_5k".to_string(), (vec![30.0], vec![0.0]));

        let idx_all_n_circ = contigs.len();
        contigs.push(Contig {
            name: "all_n_circ_600k".to_string(),
            seq: vec![b'N'; 600_000],
        });
        depth_map.insert("all_n_circ_600k".to_string(), (vec![30.0], vec![0.0]));

        let idx_mostly_n = contigs.len();
        let mut mostly_n = vec![b'N'; 6_000];
        mostly_n.extend_from_slice(&synth_dna(4_000, [0.25, 0.25, 0.25, 0.25], 11, 2000));
        contigs.push(Contig {
            name: "mostly_n_10k".to_string(),
            seq: mostly_n,
        });
        depth_map.insert("mostly_n_10k".to_string(), (vec![30.0], vec![0.0]));

        let mut circular = HashSet::new();
        circular.insert("all_n_circ_600k".to_string());
        let dt = DepthTable {
            n_samples: 1,
            has_var: false,
            map: depth_map,
            circular,
        };

        let ds = build_from_fasta(&contigs, Some(&dt), &HashSet::new(), 2, 42);
        assert!(ds.valid_kmer[0..30].iter().all(|&v| v));
        assert!(!ds.valid_kmer[idx_all_n_5k]);
        assert!(!ds.valid_kmer[idx_all_n_circ]);
        assert!(!ds.valid_kmer[idx_mostly_n]);

        let markers = MarkerIndex::empty(ds.n_contigs);
        let s1 = extract_chromosome_seeds(&ds, &markers, true);
        assert_eq!(s1.n_initial_seeds, 0, "all-N circular contig must not seed a bin");
        let summary = run_stage2_and_finalize(&ds, &markers, s1, 200_000, 2, 42);

        assert!(summary.n_bins >= 1, "valid 50%-GC contigs should form a bin");
        assert!(
            summary.assignments[idx_all_n_5k].is_none(),
            "all-N 5 kb contig must remain unbinned"
        );
        assert!(
            summary.assignments[idx_all_n_circ].is_none(),
            "all-N 600 kb circular contig must remain unbinned"
        );
        assert!(
            summary.assignments[idx_mostly_n].is_none(),
            ">50% ambiguous contig must remain unbinned"
        );
    }

    #[test]
    fn test_extreme_gc_genomes_cluster_cleanly() {
        // Two 3 kb-fragmented genomes with strongly skewed GC (32% vs 67%) at matching depth
        // must remain well-connected in the CLR kNN graph and separate cleanly into 2 bins.
        let mut contigs = Vec::new();
        let mut depth_map = HashMap::new();
        for c in 0..80 {
            let name_lo = format!("lo_gc_{}", c);
            contigs.push(Contig {
                name: name_lo.clone(),
                seq: synth_dna(3_500, [0.34, 0.16, 0.16, 0.34], 101, 5000 + c as u64),
            });
            depth_map.insert(name_lo, (vec![10.0], vec![10.0]));

            let name_hi = format!("hi_gc_{}", c);
            contigs.push(Contig {
                name: name_hi.clone(),
                seq: synth_dna(3_500, [0.165, 0.335, 0.335, 0.165], 201, 9000 + c as u64),
            });
            depth_map.insert(name_hi, (vec![10.0], vec![10.0]));
        }
        let dt = DepthTable {
            n_samples: 1,
            has_var: true,
            map: depth_map,
            circular: HashSet::new(),
        };
        let ds = build_from_fasta(&contigs, Some(&dt), &HashSet::new(), 2, 42);
        // Same-genome 67%-GC pair must have strong similarity well above the kNN gate (0.45).
        assert!(
            ds.comp_similarity(1, 3) > 0.55,
            "same-genome 67%-GC similarity too low: {}",
            ds.comp_similarity(1, 3)
        );
        // Cross-genome (32% vs 67% GC) pair must remain well below the gate.
        assert!(
            ds.comp_similarity(0, 1) < 0.25,
            "cross-genome 32%-vs-67%-GC similarity too high: {}",
            ds.comp_similarity(0, 1)
        );
        let markers = MarkerIndex::empty(ds.n_contigs);
        let s1 = extract_chromosome_seeds(&ds, &markers, false);
        let summary = run_stage2_and_finalize(&ds, &markers, s1, 200_000, 2, 42);
        assert_eq!(summary.n_bins, 2, "expected 2 bins for 32%-GC and 67%-GC genomes");
        let binned = summary.assignments.iter().filter(|a| a.is_some()).count();
        assert!(binned >= 150, "expected >=150/160 contigs binned, got {}", binned);
    }
}
