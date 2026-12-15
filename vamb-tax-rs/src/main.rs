//! vamb-tax-rs: Zero-dependency pure-Rust taxonomy-guided metagenomic binner
//! (whitened PCA + taxonomy-blended iterative medoid clustering + hierarchical conflict splitting,
//! inspired by TaxVAMB).

mod cluster;
mod features;
mod io;
mod rng;
mod taxonomy;
mod tnf;

use cluster::{cluster_tax_medoid, ClusterConfig};
use features::{build_features_from_fasta, build_features_from_precomputed, encode_joint_features};
use io::{
    ensure_clean_bins_dir, read_abundance_tsv, read_depths_jgi, read_fasta, read_features_tsv,
    write_bin_fastas, write_contig2bin,
};
use taxonomy::{build_taxon_table, read_taxonomy_map, TaxonTable};

use std::collections::HashMap;
use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

struct CliConfig {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    abundance: Option<PathBuf>,
    features: Option<PathBuf>,
    taxonomy: Option<PathBuf>,
    out: PathBuf,
    bins_dir: Option<PathBuf>,
    bin_prefix: String,
    min_len: usize,
    min_bin_bp: usize,
    allow_missing_depths: bool,
    tax_weight: f32,
    threads: usize,
    seed: u64,
    tnf_dim: usize,
    tax_dim: usize,
    alpha: Option<f32>,
    medoid_radius: f32,
    max_radius: f32,
}

fn print_usage() {
    eprintln!(
        "vamb-tax-rs 0.1.0 — Pure-Rust Taxonomy-Guided Metagenomic Binner (TaxVAMB-inspired)\n\n\
         NOTES:\n\
         \tUses regularized whitened PCA + taxonomy-blended iterative medoid clustering + post-hoc\n\
         \thierarchical conflict splitting (not a neural VAE). --minfasta filters both -o TSV and\n\
         \t--bins-dir FASTA output (pass --minfasta 0 to emit every cluster in -o).\n\n\
         USAGE:\n\
         \tvamb-tax-rs --fasta assembly.fa --depths jgi_depths.txt [--taxonomy tax.tsv] -o vamb_tax_bins.tsv [OPTIONS]\n\
         \tvamb-tax-rs --features features.tsv [--taxonomy tax.tsv] -o vamb_tax_bins.tsv [OPTIONS]\n\n\
         OPTIONS:\n\
         \t--fasta <PATH>          Input assembly FASTA (plain or .gz)\n\
         \t--depths <PATH>         MetaBAT2 JGI depth table or contig\\tdepth TSV (plain or .gz)\n\
         \t--abundance <PATH>      VAMB abundance TSV (contigname\\ts1\\ts2...)\n\
         \t--features <PATH>       Precomputed 136-TNF + depth features TSV (plain or .gz)\n\
         \t--taxonomy <PATH>       Taxonomy TSV (sketch-rs 5-col, VAMB 2-col, or 9-col rank-split)\n\
         \t--allow-missing-depths  Warn and zero-fill contigs absent from depth table (default: error)\n\
         \t-m, --min-len <INT>     Minimum contig length in bp (default: 2000)\n\
         \t--minfasta <INT>        Minimum total bin size in bp for TSV and FASTA output (default: 200000)\n\
         \t--min-bin-bp <INT>      Alias for --minfasta\n\
         \t--tax-weight <FLOAT>    Taxonomy guidance weight in [0, 1] (default: 0.35; 0 = ablation)\n\
         \t--threads, -t <INT>     Worker threads (default: 2)\n\
         \t--seed <INT>            Deterministic RNG seed (default: 42)\n\
         \t-o, --out <PATH>        Output contig\\tbin TSV (required)\n\
         \t--bins-dir <DIR>        Optional directory to emit <prefix>_NNN.fa FASTAs\n\
         \t--bin-prefix <STR>      Bin ID prefix (default: vamb_tax_rs)\n\
         \t--tnf-dim <INT>         Whitened PCA TNF latent dimension (default: 24)\n\
         \t--tax-dim <INT>         Compact SVD taxonomy embedding dimension (default: 24)\n\
         \t--alpha <FLOAT>         TNF vs abundance balance override (default: 0.24 multi, 0.65 single)\n\
         \t--medoid-radius <FLOAT> Medoid KDE wandering radius (default: 0.05)\n\
         \t--max-radius <FLOAT>    Max cluster radius (default: 0.30)\n\
         \t-h, --help              Print this help message"
    );
}

fn parse_args() -> Result<CliConfig, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }

    let mut cfg = CliConfig {
        fasta: None,
        depths: None,
        abundance: None,
        features: None,
        taxonomy: None,
        out: PathBuf::new(),
        bins_dir: None,
        bin_prefix: "vamb_tax_rs".to_string(),
        min_len: 2000,
        min_bin_bp: 200_000,
        allow_missing_depths: false,
        tax_weight: 0.35,
        threads: 2,
        seed: 42,
        tnf_dim: 24,
        tax_dim: 24,
        alpha: None,
        medoid_radius: 0.05,
        max_radius: 0.30,
    };

    let mut i = 0usize;
    while i < args.len() {
        let flag = args[i].as_str();
        let next_val = |idx: &mut usize, name: &str| -> Result<String, String> {
            *idx += 1;
            args.get(*idx)
                .cloned()
                .ok_or_else(|| format!("Missing value for {}", name))
        };
        match flag {
            "--fasta" => cfg.fasta = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--depths" => cfg.depths = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--abundance" => cfg.abundance = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--features" => cfg.features = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--taxonomy" => cfg.taxonomy = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--allow-missing-depths" => cfg.allow_missing_depths = true,
            "-o" | "--out" => cfg.out = PathBuf::from(next_val(&mut i, flag)?),
            "--bins-dir" | "--out-bins-dir" => {
                cfg.bins_dir = Some(PathBuf::from(next_val(&mut i, flag)?))
            }
            "--bin-prefix" => cfg.bin_prefix = next_val(&mut i, flag)?,
            "-m" | "--min-len" => {
                cfg.min_len = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--minfasta" | "--min-bin-bp" => {
                cfg.min_bin_bp = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--tax-weight" => {
                cfg.tax_weight = next_val(&mut i, flag)?
                    .parse::<f32>()
                    .map_err(|_| format!("Invalid float for {}", flag))?
                    .clamp(0.0, 1.0);
            }
            "--threads" | "-t" => {
                cfg.threads = next_val(&mut i, flag)?
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid integer for {}", flag))?
                    .max(1);
            }
            "--seed" => {
                cfg.seed = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--tnf-dim" => {
                cfg.tnf_dim = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--tax-dim" => {
                cfg.tax_dim = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--alpha" => {
                cfg.alpha = Some(
                    next_val(&mut i, flag)?
                        .parse()
                        .map_err(|_| format!("Invalid float for {}", flag))?,
                );
            }
            "--medoid-radius" => {
                cfg.medoid_radius = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid float for {}", flag))?;
            }
            "--max-radius" => {
                cfg.max_radius = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid float for {}", flag))?;
            }
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if cfg.out.as_os_str().is_empty() {
        return Err("Missing required output path (-o / --out)".to_string());
    }
    if cfg.features.is_none() && cfg.fasta.is_none() {
        return Err("Provide either --fasta + (--depths | --abundance) or --features".to_string());
    }
    if cfg.fasta.is_some()
        && cfg.depths.is_none()
        && cfg.abundance.is_none()
        && cfg.features.is_none()
    {
        return Err("When using --fasta, provide --depths or --abundance".to_string());
    }
    Ok(cfg)
}

fn run(cfg: CliConfig) -> Result<(), String> {
    let t_total = Instant::now();

    if let (Some(ref bins_dir), Some(_)) = (&cfg.bins_dir, &cfg.fasta) {
        ensure_clean_bins_dir(bins_dir)?;
    }

    // Stage 1: Load sequences/depths or precomputed features and compute 103-dim TNF + abundance.
    let t1 = Instant::now();
    let dataset = if let Some(ref feat_path) = cfg.features {
        let table = read_features_tsv(feat_path, cfg.min_len)?;
        build_features_from_precomputed(table, cfg.threads)?
    } else {
        let fasta_path = cfg.fasta.as_ref().unwrap();
        let contigs = read_fasta(fasta_path, cfg.min_len)?;
        let depth_table = if let Some(ref dpath) = cfg.depths {
            read_depths_jgi(dpath)?
        } else {
            read_abundance_tsv(cfg.abundance.as_ref().unwrap())?
        };
        build_features_from_fasta(&contigs, &depth_table, cfg.threads, cfg.allow_missing_depths)?
    };
    let s1_sec = t1.elapsed().as_secs_f64();
    eprintln!(
        "[vamb-tax-rs] Stage 1 features: {} contigs (>={} bp), {} sample(s) ({:.2}s)",
        dataset.n_contigs, cfg.min_len, dataset.n_samples, s1_sec
    );

    // Stage 2: Joint latent encoding (decoupled whitened PCA TNF + abundance + hierarchical taxonomy SVD).
    let t2 = Instant::now();
    let latent = encode_joint_features(&dataset, cfg.tnf_dim, cfg.alpha, cfg.threads);
    let effective_tax_weight = if cfg.taxonomy.is_some() {
        cfg.tax_weight
    } else {
        0.0
    };

    let tax_table = if let Some(ref tpath) = cfg.taxonomy {
        let raw_map = read_taxonomy_map(tpath)?;
        build_taxon_table(
            &dataset.names,
            &raw_map,
            if effective_tax_weight > 1e-6 {
                cfg.tax_dim
            } else {
                0
            },
            cfg.seed,
            cfg.threads,
        )
    } else {
        TaxonTable::empty(dataset.n_contigs)
    };
    let s2_sec = t2.elapsed().as_secs_f64();
    eprintln!(
        "[vamb-tax-rs] Stage 2 latent: feat_dim={} (tnf_var={:.1}%), tax_dim={}, tax_weight={:.2}, classified={}/{} (domain_only={}, unclass={}) ({:.2}s)",
        latent.dim,
        latent.tnf_explained_var * 100.0,
        tax_table.tax_dim,
        effective_tax_weight,
        tax_table.n_classified,
        dataset.n_contigs,
        tax_table.n_domain_only,
        tax_table.n_unclassified,
        s2_sec
    );

    // Stage 3: Taxonomy-aware iterative medoid density clustering.
    let t3 = Instant::now();
    let ccfg = ClusterConfig {
        seed: cfg.seed.wrapping_add(101),
        threads: cfg.threads,
        tax_weight: effective_tax_weight,
        medoid_radius: cfg.medoid_radius,
        max_wander_steps: 25,
        max_radius: cfg.max_radius,
        bin_width: 0.005,
    };
    let (clusters, stats) = cluster_tax_medoid(
        &latent.embeddings,
        &dataset.lengths,
        dataset.n_contigs,
        latent.dim,
        &tax_table,
        &ccfg,
    );
    let s3_sec = t3.elapsed().as_secs_f64();
    eprintln!(
        "[vamb-tax-rs] Stage 3 medoid clustering: {} raw clusters, {} medoid evals, {} tax splits ({:.2}s)",
        stats.n_raw_clusters, stats.n_medoid_evals, stats.n_tax_splits, s3_sec
    );

    // Stage 4: Filter bins by minimum total bp, sort deterministically by descending size, emit outputs.
    let mut sized_bins: Vec<(usize, Vec<usize>)> = clusters
        .into_iter()
        .filter_map(|mut members| {
            let bp: usize = members.iter().map(|&idx| dataset.lengths[idx]).sum();
            if bp >= cfg.min_bin_bp {
                members.sort_unstable_by(|&a, &b| dataset.names[a].cmp(&dataset.names[b]));
                Some((bp, members))
            } else {
                None
            }
        })
        .collect();
    sized_bins.sort_by(|a, b| {
        b.0.cmp(&a.0).then_with(|| {
            dataset.names[a.1[0]].cmp(&dataset.names[b.1[0]])
        })
    });

    let mut pairs: Vec<(String, String)> = Vec::new();
    let mut c2b_map: HashMap<String, String> = HashMap::new();
    let mut total_binned_bp = 0usize;

    for (bin_idx, (bp, members)) in sized_bins.iter().enumerate() {
        let bin_name = format!("{}_{:03}", cfg.bin_prefix, bin_idx + 1);
        total_binned_bp += *bp;
        for &cid in members {
            let cname = dataset.names[cid].clone();
            if cfg.bins_dir.is_some() {
                c2b_map.insert(cname.clone(), bin_name.clone());
            }
            pairs.push((cname, bin_name.clone()));
        }
    }

    write_contig2bin(&cfg.out, &pairs)?;
    if let Some(ref bins_dir) = cfg.bins_dir {
        if let Some(ref fasta_path) = cfg.fasta {
            let n_written = write_bin_fastas(fasta_path, bins_dir, &c2b_map)?;
            eprintln!(
                "[vamb-tax-rs] Wrote {} contigs across {} FASTA bins into {}",
                n_written,
                sized_bins.len(),
                bins_dir.display()
            );
        } else {
            eprintln!("[vamb-tax-rs] Warning: --bins-dir requested without --fasta; skipping FASTA emission");
        }
    }

    let total_sec = t_total.elapsed().as_secs_f64();
    eprintln!(
        "[vamb-tax-rs] Done: {} bins (>={} bp), {} contigs binned ({:.2} Mb), total {:.2}s",
        sized_bins.len(),
        cfg.min_bin_bp,
        pairs.len(),
        (total_binned_bp as f64) / 1e6,
        total_sec
    );

    Ok(())
}

fn main() {
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("[vamb-tax-rs] Error: {}", e);
            process::exit(2);
        }
    };
    if let Err(e) = run(cfg) {
        eprintln!("[vamb-tax-rs] Error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::center_and_l2_normalize;
    use crate::rng::Rng;
    use crate::taxonomy::{blend_tax_distance, parse_lineage_str, RawLineage};
    use crate::tnf::N_TNF_KERNEL;
    use std::fs;
    use std::io::Write;

    fn make_synthetic_dna(seed: u64, len: usize, gc_prob: f64, dinuc_bias: usize) -> Vec<u8> {
        let mut rng = Rng::seed_from_u64(seed);
        let mut seq = Vec::with_capacity(len);
        let mut prev = 0usize;
        for _ in 0..len {
            let u = (rng.next_u64() as f64) / (u64::MAX as f64);
            let b = if u < gc_prob {
                let v = (rng.next_u64() as f64) / (u64::MAX as f64);
                let g_p = if (prev + dinuc_bias) % 2 == 0 { 0.68 } else { 0.32 };
                if v < g_p { b'G' } else { b'C' }
            } else {
                let v = (rng.next_u64() as f64) / (u64::MAX as f64);
                let a_p = if (prev + dinuc_bias) % 3 == 0 { 0.66 } else { 0.34 };
                if v < a_p { b'A' } else { b'T' }
            };
            prev = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
            seq.push(b);
        }
        seq
    }

    #[test]
    fn test_lineage_parsing_sketch_vamb_and_ranksplit() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_parse_{}", process::id()));
        let _ = fs::create_dir_all(&dir);

        // 1. sketch-rs 5-column TSV
        let sketch_path = dir.join("sketch.tsv");
        {
            let mut f = fs::File::create(&sketch_path).unwrap();
            writeln!(f, "contig_id\tstatus\tANI\tref_name\tlineage").unwrap();
            writeln!(f, "c1\tClassified\t99.5\tB_fragilis\td__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Bacteroidaceae;g__Bacteroides;s__Bacteroides fragilis").unwrap();
            writeln!(f, "c2\tUnclassified\t0.0\t-\tUnclassified").unwrap();
            writeln!(f, "c3\tClassified\t91.2\tE_coli\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__;f__;g__;s__").unwrap();
        }
        let m_sketch = read_taxonomy_map(&sketch_path).unwrap();
        assert_eq!(m_sketch.len(), 2);
        assert_eq!(m_sketch["c1"].ranks[1], "Bacteroidota");
        assert_eq!(m_sketch["c1"].ranks[6], "Bacteroides fragilis");
        assert!(!m_sketch.contains_key("c2"));
        assert_eq!(m_sketch["c3"].ranks[2], "Gammaproteobacteria");
        assert!(m_sketch["c3"].ranks[3].is_empty());

        // 2. VAMB 2-column TSV (unprefixed and domain-only placeholder)
        let vamb_path = dir.join("vamb_tax.tsv");
        {
            let mut f = fs::File::create(&vamb_path).unwrap();
            writeln!(f, "contigs\tpredictions").unwrap();
            writeln!(f, "c1\tBacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia").unwrap();
            writeln!(f, "c2\tBacteria").unwrap();
            writeln!(f, "c3\tUnclassified").unwrap();
        }
        let m_vamb = read_taxonomy_map(&vamb_path).unwrap();
        assert_eq!(m_vamb["c1"].ranks[0], "Bacteria");
        assert_eq!(m_vamb["c1"].ranks[5], "Roseburia");
        assert!(m_vamb["c1"].ranks[6].is_empty());
        assert_eq!(m_vamb["c2"].ranks[0], "Bacteria");
        assert!(m_vamb["c2"].ranks[1].is_empty());
        assert!(!m_vamb.contains_key("c3"));

        // 3. 9-column rank-split TSV with empty domain (CAMI2 style)
        let cami2_path = dir.join("cami2_tax.tsv");
        {
            let mut f = fs::File::create(&cami2_path).unwrap();
            writeln!(f, "contig\ttaxid\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies").unwrap();
            writeln!(f, "PC11\t444103\t\tActinomycetota\tActinomycetes\tKitasatosporales\tStreptomycetaceae\tStreptomyces\tStreptomyces sp.").unwrap();
        }
        let m_cami2 = read_taxonomy_map(&cami2_path).unwrap();
        assert!(m_cami2["PC11"].ranks[0].is_empty());
        assert_eq!(m_cami2["PC11"].ranks[1], "Actinomycetota");
        assert_eq!(m_cami2["PC11"].ranks[5], "Streptomyces");

        // Verify domain-only placeholder has has_tax == false while empty-domain phylum has has_tax == true.
        let names = vec!["c1".to_string(), "c2".to_string(), "c3".to_string()];
        let tbl = build_taxon_table(&names, &m_vamb, 16, 42, 1);
        assert!(tbl.has_tax[0]);
        assert!(!tbl.has_tax[1]); // domain-only 'Bacteria' placeholder
        assert!(!tbl.has_tax[2]); // unclassified
        assert_eq!(tbl.n_classified, 1);
        assert_eq!(tbl.n_domain_only, 1);
        assert_eq!(tbl.n_unclassified, 1);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_unclassified_neutrality_and_classified_join() {
        // Two completely distinct unclassified genomes (far apart in feature space)
        // must NEVER attract each other, while unclassified contigs from a classified genome
        // must have zero penalty joining their classified bin.
        let names: Vec<String> = (0..18).map(|i| format!("c{}", i)).collect();
        let mut raw_map: HashMap<String, RawLineage> = HashMap::new();
        // Contigs 0..5: classified Genome A; Contigs 6..8: UNCLASSIFIED Genome A (same features!)
        for i in 0..6 {
            raw_map.insert(
                format!("c{}", i),
                parse_lineage_str("d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Bacteroidaceae;g__Bacteroides;s__B_fragilis"),
            );
        }
        // Contigs 9..13: UNCLASSIFIED Genome B (far in feature space from A and C)
        // Contigs 14..17: domain-only 'Bacteria' placeholder Genome C (far from A and B)
        for i in 14..18 {
            raw_map.insert(format!("c{}", i), parse_lineage_str("Bacteria"));
        }

        let tax = build_taxon_table(&names, &raw_map, 16, 42, 1);
        // Unclassified and domain-only vectors must be exact zero.
        for i in 6..18 {
            assert!(!tax.has_tax[i]);
            let emb = &tax.embeddings[i * tax.tax_dim..(i + 1) * tax.tax_dim];
            assert!(emb.iter().all(|&v| v == 0.0));
        }

        // Check exact pairwise neutrality: blend_tax_distance == d_feat for unclassified pairs
        // and for classified-vs-unclassified pairs.
        let d_unclass_pair = blend_tax_distance(
            0.85,
            &tax.lineages[9],
            tax.has_tax[9],
            &tax.embeddings[9 * tax.tax_dim..10 * tax.tax_dim],
            &tax.lineages[14],
            tax.has_tax[14],
            &tax.embeddings[14 * tax.tax_dim..15 * tax.tax_dim],
            0.35,
        );
        assert!((d_unclass_pair - 0.85).abs() < 1e-6);

        let d_join = blend_tax_distance(
            0.03,
            &tax.lineages[0],
            tax.has_tax[0],
            &tax.embeddings[0..tax.tax_dim],
            &tax.lineages[6],
            tax.has_tax[6],
            &tax.embeddings[6 * tax.tax_dim..7 * tax.tax_dim],
            0.35,
        );
        assert!((d_join - 0.03).abs() < 1e-6);

        // Build 3 well-separated unit-normalized clusters in 8D feature space.
        let dim = 8usize;
        let mut embs = vec![0.0f32; 18 * dim];
        let centers = [
            [1.0, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.2, 0.0],
        ];
        let mut rng = Rng::seed_from_u64(7);
        for i in 0..18 {
            let g = if i < 9 { 0 } else if i < 14 { 1 } else { 2 };
            for d in 0..dim {
                let jitter = ((rng.next_u64() % 1000) as f32 / 1000.0 - 0.5) * 0.04;
                embs[i * dim + d] = centers[g][d] + jitter;
            }
        }
        center_and_l2_normalize(&mut embs, 18, dim);
        let lengths = vec![10_000usize; 18];

        let cfg = ClusterConfig {
            seed: 42,
            threads: 1,
            tax_weight: 0.35,
            ..Default::default()
        };
        let (clusters, _) = cluster_tax_medoid(&embs, &lengths, 18, dim, &tax, &cfg);

        // Find cluster assignment of every contig.
        let mut cid_to_cluster = vec![usize::MAX; 18];
        for (cl_idx, members) in clusters.iter().enumerate() {
            for &m in members {
                cid_to_cluster[m] = cl_idx;
            }
        }
        // Unclassified Genome A contigs (6..9) must join classified Genome A contigs (0..6).
        for i in 1..9 {
            assert_eq!(cid_to_cluster[i], cid_to_cluster[0]);
        }
        // Unclassified Genome B (9..14) and domain-only Genome C (14..18) must remain separate.
        assert_ne!(cid_to_cluster[9], cid_to_cluster[0]);
        assert_ne!(cid_to_cluster[14], cid_to_cluster[0]);
        assert_ne!(cid_to_cluster[9], cid_to_cluster[14]);
    }

    #[test]
    fn test_cross_phylum_and_cross_class_conflict_guard() {
        // Two genomes with IDENTICAL TNF+abundance vectors but different phyla must NEVER merge.
        let n = 16usize;
        let dim = 8usize;
        let names: Vec<String> = (0..n).map(|i| format!("c{}", i)).collect();
        let mut raw_map: HashMap<String, RawLineage> = HashMap::new();
        for i in 0..8 {
            raw_map.insert(
                format!("c{}", i),
                parse_lineage_str("d__Bacteria;p__Bacillota;c__Clostridia;o__Oscillospirales;f__Ruminococcaceae;g__Faecalibacterium"),
            );
        }
        for i in 8..16 {
            raw_map.insert(
                format!("c{}", i),
                parse_lineage_str("d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Bacteroidaceae;g__Bacteroides"),
            );
        }

        let tax = build_taxon_table(&names, &raw_map, 16, 42, 1);

        // Check cross-phylum distance adds strong separation and triggers deep conflict guard.
        let d_cross = blend_tax_distance(
            0.0,
            &tax.lineages[0],
            tax.has_tax[0],
            &tax.embeddings[0..tax.tax_dim],
            &tax.lineages[8],
            tax.has_tax[8],
            &tax.embeddings[8 * tax.tax_dim..9 * tax.tax_dim],
            0.35,
        );
        assert!(d_cross > 0.08, "Expected cross-phylum distance shift, got {}", d_cross);
        assert!(crate::taxonomy::is_deep_tax_conflict(&tax.lineages[0], &tax.lineages[8]));

        // Give all 16 contigs nearly identical embeddings.
        let mut embs = vec![0.0f32; n * dim];
        for i in 0..n {
            embs[i * dim] = 1.0;
            embs[i * dim + 1] = (i as f32) * 1e-4;
        }
        center_and_l2_normalize(&mut embs, n, dim);
        let lengths = vec![20_000usize; n];
        let cfg = ClusterConfig {
            seed: 42,
            threads: 1,
            tax_weight: 0.35,
            ..Default::default()
        };
        let (clusters, _) = cluster_tax_medoid(&embs, &lengths, n, dim, &tax, &cfg);

        // Every cluster must be 100% pure by phylum.
        for members in &clusters {
            let first_p = tax.lineages[members[0]].ranks[1];
            for &m in members {
                assert_eq!(tax.lineages[m].ranks[1], first_p, "Cross-phylum contamination detected!");
            }
        }
        assert!(clusters.len() >= 2);
    }

    #[test]
    fn test_multisample_and_singlesample_end_to_end() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_e2e_{}", process::id()));
        let _ = fs::create_dir_all(&dir);

        // Create 3 distinct synthetic genomes (12 contigs each, 25 kb each -> 300 kb per genome).
        let fasta_path = dir.join("asm.fa");
        let depths_multi = dir.join("depths_multi.txt");
        let depths_single = dir.join("depths_single.txt");
        let tax_path = dir.join("sketch_tax.tsv");
        {
            let mut fa = fs::File::create(&fasta_path).unwrap();
            let mut dm = fs::File::create(&depths_multi).unwrap();
            let mut ds = fs::File::create(&depths_single).unwrap();
            let mut tx = fs::File::create(&tax_path).unwrap();
            writeln!(dm, "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var\ts2\ts2-var\ts3\ts3-var").unwrap();
            writeln!(ds, "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var").unwrap();
            writeln!(tx, "contig_id\tstatus\tANI\tref_name\tlineage").unwrap();

            let specs = [
                (0.35, 0usize, [80.0, 5.0, 10.0], 80.0, "d__Bacteria;p__Bacillota;c__Clostridia;o__Clostridiales;f__Clostridiaceae;g__Clostridium;s__C_perfringens"),
                (0.52, 1usize, [8.0, 90.0, 12.0], 25.0, "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__E_coli"),
                (0.67, 2usize, [6.0, 9.0, 85.0], 5.0, "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Bifidobacteriales;f__Bifidobacteriaceae;g__Bifidobacterium;s__B_adolescentis"),
            ];

            for (g, &(gc, bias, mcov, scov, lin)) in specs.iter().enumerate() {
                for c in 0..12usize {
                    let cid = format!("g{}_c{}", g, c);
                    let seq = make_synthetic_dna((g * 100 + c + 1) as u64, 25_000, gc, bias);
                    writeln!(fa, ">{}\n{}", cid, std::str::from_utf8(&seq).unwrap()).unwrap();
                    let tot = mcov[0] + mcov[1] + mcov[2];
                    writeln!(
                        dm,
                        "{}\t25000\t{:.2}\t{:.2}\t1.0\t{:.2}\t1.0\t{:.2}\t1.0",
                        cid, tot, mcov[0], mcov[1], mcov[2]
                    )
                    .unwrap();
                    writeln!(ds, "{}\t25000\t{:.2}\t{:.2}\t1.0", cid, scov, scov).unwrap();
                    // Leave 25% of contigs unclassified to verify end-to-end rescue.
                    if c % 4 == 0 {
                        writeln!(tx, "{}\tUnclassified\t0.0\t-\tUnclassified", cid).unwrap();
                    } else {
                        writeln!(tx, "{}\tClassified\t99.1\tref_{}\t{}", cid, g, lin).unwrap();
                    }
                }
            }
        }

        // Multi-sample run with --bins-dir FASTA emission.
        let out_multi = dir.join("out_multi.tsv");
        let bins_dir = dir.join("bins_multi");
        let cfg_multi = CliConfig {
            fasta: Some(fasta_path.clone()),
            depths: Some(depths_multi),
            abundance: None,
            features: None,
            taxonomy: Some(tax_path.clone()),
            out: out_multi.clone(),
            bins_dir: Some(bins_dir.clone()),
            bin_prefix: "vamb_tax_rs".to_string(),
            min_len: 2000,
            min_bin_bp: 200_000,
            allow_missing_depths: false,
            tax_weight: 0.35,
            threads: 2,
            seed: 42,
            tnf_dim: 24,
            tax_dim: 16,
            alpha: None,
            medoid_radius: 0.05,
            max_radius: 0.30,
        };
        run(cfg_multi).unwrap();

        let multi_txt = fs::read_to_string(&out_multi).unwrap();
        let multi_lines: Vec<&str> = multi_txt.lines().collect();
        assert_eq!(multi_lines.len(), 36, "All 36 contigs (including unclassified) should be binned");
        let mut bin_genomes: HashMap<&str, std::collections::HashSet<&str>> = HashMap::new();
        for l in &multi_lines {
            let mut it = l.split('\t');
            let cid = it.next().unwrap();
            let bid = it.next().unwrap();
            let g = cid.split('_').next().unwrap();
            bin_genomes.entry(bid).or_default().insert(g);
        }
        assert_eq!(bin_genomes.len(), 3, "Should recover exactly 3 bins in multi-sample mode");
        for (_, gs) in &bin_genomes {
            assert_eq!(gs.len(), 1, "Each bin must be 100% pure");
        }
        assert!(bins_dir.join("vamb_tax_rs_001.fa").exists());
        assert!(bins_dir.join("vamb_tax_rs_003.fa").exists());

        // Single-sample run.
        let out_single = dir.join("out_single.tsv");
        let cfg_single = CliConfig {
            fasta: Some(fasta_path),
            depths: Some(depths_single),
            abundance: None,
            features: None,
            taxonomy: Some(tax_path),
            out: out_single.clone(),
            bins_dir: None,
            bin_prefix: "vamb_tax_rs".to_string(),
            min_len: 2000,
            min_bin_bp: 200_000,
            allow_missing_depths: false,
            tax_weight: 0.35,
            threads: 2,
            seed: 42,
            tnf_dim: 24,
            tax_dim: 16,
            alpha: None,
            medoid_radius: 0.05,
            max_radius: 0.30,
        };
        run(cfg_single).unwrap();

        let single_txt = fs::read_to_string(&out_single).unwrap();
        let mut s_bins: HashMap<&str, std::collections::HashSet<&str>> = HashMap::new();
        for l in single_txt.lines() {
            let mut it = l.split('\t');
            let cid = it.next().unwrap();
            let bid = it.next().unwrap();
            let g = cid.split('_').next().unwrap();
            s_bins.entry(bid).or_default().insert(g);
        }
        assert_eq!(s_bins.len(), 3, "Should recover 3 pure bins in single-sample mode");
        for (_, gs) in &s_bins {
            assert_eq!(gs.len(), 1, "Single-sample bins must be 100% pure");
        }

        // Sanity check TNF kernel dimension constant.
        assert_eq!(N_TNF_KERNEL, 103);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_sibling_species_no_oversplit_and_oversize_species_split() {
        let dim = 8usize;
        // Case 1: Single 3 Mb novel genome whose 24 contigs hit two sibling species in the same genus
        // with identical TNF+abundance distributions -> must NOT split.
        let n1 = 24usize;
        let names1: Vec<String> = (0..n1).map(|i| format!("n{}", i)).collect();
        let mut raw1: HashMap<String, RawLineage> = HashMap::new();
        for i in 0..n1 {
            let sp = if i % 2 == 0 {
                "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Odoribacteraceae;g__Butyricimonas;s__Butyricimonas faecalis"
            } else {
                "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Odoribacteraceae;g__Butyricimonas;s__Butyricimonas virosa"
            };
            raw1.insert(format!("n{}", i), parse_lineage_str(sp));
        }
        let tax1 = build_taxon_table(&names1, &raw1, 16, 42, 1);
        let mut rng = Rng::seed_from_u64(19);
        let mut embs1 = vec![0.0f32; n1 * dim];
        for i in 0..n1 {
            embs1[i * dim] = 1.0;
            for d in 1..dim {
                embs1[i * dim + d] = ((rng.next_u64() % 1000) as f32 / 1000.0 - 0.5) * 0.02;
            }
        }
        center_and_l2_normalize(&mut embs1, n1, dim);
        // Re-center onto tight cluster without destroying tightness:
        for i in 0..n1 {
            let mut n2 = 0.0f32;
            embs1[i * dim] = 1.0;
            for d in 1..dim {
                embs1[i * dim + d] = ((rng.next_u64() % 1000) as f32 / 1000.0 - 0.5) * 0.02;
            }
            for d in 0..dim {
                n2 += embs1[i * dim + d] * embs1[i * dim + d];
            }
            let inv = 1.0 / n2.sqrt();
            for d in 0..dim {
                embs1[i * dim + d] *= inv;
            }
        }
        let lengths1 = vec![125_000usize; n1]; // 3.0 Mb total
        let cfg = ClusterConfig {
            seed: 42,
            threads: 1,
            tax_weight: 0.35,
            ..Default::default()
        };
        let (cl1, stats1) = cluster_tax_medoid(&embs1, &lengths1, n1, dim, &tax1, &cfg);
        assert_eq!(stats1.n_tax_splits, 0, "Sibling-species noise in a 3 Mb genome must not split");
        assert_eq!(cl1.len(), 1);

        // Case 2: 7.2 Mb chimeric merge of two 3.6 Mb chromosomes from distinct congeneric species
        // -> MUST split into two pure 3.6 Mb genomes.
        let names2 = vec!["chr_a".to_string(), "chr_b".to_string()];
        let mut raw2: HashMap<String, RawLineage> = HashMap::new();
        raw2.insert(
            "chr_a".to_string(),
            parse_lineage_str("d__Bacteria;p__Bacillota;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__Anaerostipes;s__Anaerostipes caccae"),
        );
        raw2.insert(
            "chr_b".to_string(),
            parse_lineage_str("d__Bacteria;p__Bacillota;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__Anaerostipes;s__Anaerostipes rhamnosivorans"),
        );
        let tax2 = build_taxon_table(&names2, &raw2, 16, 42, 1);
        let mut embs2 = vec![0.0f32; 2 * dim];
        embs2[0] = 1.0;
        embs2[dim] = 1.0;
        let lengths2 = vec![3_600_000usize, 3_600_000usize];
        let (cl2, stats2) = cluster_tax_medoid(&embs2, &lengths2, 2, dim, &tax2, &cfg);
        assert_eq!(stats2.n_tax_splits, 1, "Oversize two-species chromosome chimera must split");
        assert_eq!(cl2.len(), 2);
    }

    #[test]
    fn test_gzip_fasta_and_taxonomy_io() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_gz_{}", process::id()));
        let _ = fs::create_dir_all(&dir);
        let fa_plain = dir.join("in.fa");
        let tx_plain = dir.join("in.tsv");
        let seq = make_synthetic_dna(77, 2500, 0.5, 0);
        {
            let mut f = fs::File::create(&fa_plain).unwrap();
            writeln!(f, ">ctg_gz_1\n{}", std::str::from_utf8(&seq).unwrap()).unwrap();
            let mut t = fs::File::create(&tx_plain).unwrap();
            writeln!(t, "contigs\tpredictions").unwrap();
            writeln!(t, "ctg_gz_1\tBacteria;Pseudomonadota;Gammaproteobacteria").unwrap();
        }
        let status1 = process::Command::new("gzip")
            .args(["-f", fa_plain.to_str().unwrap()])
            .status()
            .unwrap();
        let status2 = process::Command::new("gzip")
            .args(["-f", tx_plain.to_str().unwrap()])
            .status()
            .unwrap();
        assert!(status1.success() && status2.success());

        let recs = read_fasta(&dir.join("in.fa.gz"), 2000).unwrap();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].name, "ctg_gz_1");
        assert_eq!(recs[0].seq.len(), 2500);

        let tmap = read_taxonomy_map(&dir.join("in.tsv.gz")).unwrap();
        assert_eq!(tmap["ctg_gz_1"].ranks[1], "Pseudomonadota");
        assert_eq!(tmap["ctg_gz_1"].ranks[2], "Gammaproteobacteria");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_missing_depths_rejected_and_opt_in_warning() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_missing_d_{}", process::id()));
        let _ = fs::create_dir_all(&dir);

        let fasta_path = dir.join("asm.fa");
        let half_depths = dir.join("depths_half.txt");
        let mismatch_depths = dir.join("depths_mismatch.txt");
        {
            let mut fa = fs::File::create(&fasta_path).unwrap();
            let mut dh = fs::File::create(&half_depths).unwrap();
            let mut dm = fs::File::create(&mismatch_depths).unwrap();
            writeln!(dh, "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var\ts2\ts2-var").unwrap();
            writeln!(dm, "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var\ts2\ts2-var").unwrap();
            for i in 0..8usize {
                let seq = make_synthetic_dna(300 + i as u64, 5000, 0.5, 0);
                writeln!(fa, ">ctg_{i}\n{}", std::str::from_utf8(&seq).unwrap()).unwrap();
                if i % 2 == 0 {
                    writeln!(dh, "ctg_{i}\t5000\t50.0\t40.0\t1.0\t10.0\t1.0").unwrap();
                }
                writeln!(dm, "other_{i}\t5000\t50.0\t40.0\t1.0\t10.0\t1.0").unwrap();
            }
        }

        let contigs = read_fasta(&fasta_path, 2000).unwrap();
        let d_half = read_depths_jgi(&half_depths).unwrap();
        let d_mis = read_depths_jgi(&mismatch_depths).unwrap();

        // Missing depth rows fail by default.
        let err = build_features_from_fasta(&contigs, &d_half, 1, false);
        assert!(err.is_err(), "partial missing depths must fail by default");

        // Opt-in allow_missing_depths succeeds for partial overlap.
        let ok = build_features_from_fasta(&contigs, &d_half, 1, true);
        assert!(ok.is_ok(), "partial missing depths should succeed with allow_missing_depths");

        // Complete mismatch fails even with allow_missing_depths=true.
        let err_all = build_features_from_fasta(&contigs, &d_mis, 1, true);
        assert!(err_all.is_err(), "100% mismatched contig names must always fail");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_low_diversity_single_and_identical_tnf_genomes() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_lowdiv_{}", process::id()));
        let _ = fs::create_dir_all(&dir);

        // Helper to write synthetic genomes and run full CLI pipeline without taxonomy.
        let run_case = |tag: &str, specs: &[(f64, usize, [f64; 3], usize)]| -> Vec<(String, String)> {
            let fa_p = dir.join(format!("{tag}.fa"));
            let dp_p = dir.join(format!("{tag}_depths.txt"));
            let out_p = dir.join(format!("{tag}_out.tsv"));
            let mut rng = Rng::seed_from_u64(12345);
            {
                let mut fa = fs::File::create(&fa_p).unwrap();
                let mut dp = fs::File::create(&dp_p).unwrap();
                writeln!(dp, "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var\ts2\ts2-var\ts3\ts3-var").unwrap();
                for (g, &(gc, bias, mcov, n_ctg)) in specs.iter().enumerate() {
                    for c in 0..n_ctg {
                        let cid = format!("g{g}_c{c}");
                        let seq = make_synthetic_dna((g * 1000 + c + 7) as u64, 25_000, gc, bias);
                        writeln!(fa, ">{cid}\n{}", std::str::from_utf8(&seq).unwrap()).unwrap();
                        let jitter = |base: f64, r: &mut Rng| -> f64 {
                            let u = (r.next_u64() as f64) / (u64::MAX as f64) - 0.5;
                            (base * (1.0 + 0.12 * u)).max(0.1)
                        };
                        let d0 = jitter(mcov[0], &mut rng);
                        let d1 = jitter(mcov[1], &mut rng);
                        let d2 = jitter(mcov[2], &mut rng);
                        writeln!(
                            dp,
                            "{cid}\t25000\t{:.2}\t{:.2}\t1.0\t{:.2}\t1.0\t{:.2}\t1.0",
                            d0 + d1 + d2,
                            d0,
                            d1,
                            d2
                        )
                        .unwrap();
                    }
                }
            }
            let cfg = CliConfig {
                fasta: Some(fa_p),
                depths: Some(dp_p),
                abundance: None,
                features: None,
                taxonomy: None,
                out: out_p.clone(),
                bins_dir: None,
                bin_prefix: "bin".to_string(),
                min_len: 2000,
                min_bin_bp: 100_000,
                allow_missing_depths: false,
                tax_weight: 0.0,
                threads: 2,
                seed: 42,
                tnf_dim: 24,
                tax_dim: 16,
                alpha: None,
                medoid_radius: 0.05,
                max_radius: 0.30,
            };
            run(cfg).unwrap();
            let txt = fs::read_to_string(&out_p).unwrap();
            txt.lines()
                .map(|l| {
                    let mut it = l.split('\t');
                    (it.next().unwrap().to_string(), it.next().unwrap().to_string())
                })
                .collect()
        };

        // Case 1: Single-genome isolate (24 contigs) -> 1 bin with >= 22/24 contigs binned.
        let r1 = run_case("iso1", &[(0.48, 0, [50.0, 20.0, 30.0], 24)]);
        let bins1: std::collections::HashSet<&str> = r1.iter().map(|(_, b)| b.as_str()).collect();
        assert_eq!(bins1.len(), 1, "1-genome isolate must yield 1 bin, got {bins1:?}");
        assert!(r1.len() >= 22, "expected >= 22/24 contigs binned for isolate, got {}", r1.len());

        // Case 2: Two distinct genomes -> 2 pure bins with >= 44/48 contigs binned.
        let r2 = run_case(
            "two_gen",
            &[(0.36, 0, [80.0, 10.0, 5.0], 24), (0.64, 1, [8.0, 85.0, 12.0], 24)],
        );
        let mut b2: HashMap<&str, std::collections::HashSet<&str>> = HashMap::new();
        for (cid, bid) in &r2 {
            b2.entry(bid.as_str())
                .or_default()
                .insert(cid.split('_').next().unwrap());
        }
        assert_eq!(b2.len(), 2, "2-genome input must yield 2 bins, got {b2:?}");
        assert!(r2.len() >= 44, "expected >= 44/48 contigs binned, got {}", r2.len());
        for gs in b2.values() {
            assert_eq!(gs.len(), 1, "bins must be pure");
        }

        // Case 3: Two compositionally IDENTICAL genomes separated by abundance -> 2 pure bins.
        let r_ident = run_case(
            "ident_tnf",
            &[(0.50, 0, [85.0, 8.0, 5.0], 24), (0.50, 0, [6.0, 88.0, 9.0], 24)],
        );
        let mut bi: HashMap<&str, std::collections::HashSet<&str>> = HashMap::new();
        for (cid, bid) in &r_ident {
            bi.entry(bid.as_str())
                .or_default()
                .insert(cid.split('_').next().unwrap());
        }
        assert_eq!(bi.len(), 2, "2 compositionally identical genomes must yield 2 bins, got {bi:?}");
        assert!(
            r_ident.len() >= 44,
            "expected >= 44/48 contigs binned for identical-TNF pair, got {}",
            r_ident.len()
        );
        for gs in bi.values() {
            assert_eq!(gs.len(), 1, "identical-TNF bins must be pure");
        }

        // Case 4: Diverse 9-genome metagenome still recovers 9 pure bins with high recall.
        let specs9 = [
            (0.32, 0, [90.0, 5.0, 5.0], 18),
            (0.38, 1, [5.0, 90.0, 5.0], 18),
            (0.44, 2, [5.0, 5.0, 90.0], 18),
            (0.50, 0, [60.0, 40.0, 5.0], 18),
            (0.54, 1, [5.0, 60.0, 40.0], 18),
            (0.58, 2, [40.0, 5.0, 60.0], 18),
            (0.62, 0, [30.0, 30.0, 30.0], 18),
            (0.67, 1, [80.0, 20.0, 20.0], 18),
            (0.72, 2, [15.0, 75.0, 30.0], 18),
        ];
        let r9 = run_case("nine_gen", &specs9);
        let mut b9: HashMap<&str, std::collections::HashSet<&str>> = HashMap::new();
        for (cid, bid) in &r9 {
            b9.entry(bid.as_str())
                .or_default()
                .insert(cid.split('_').next().unwrap());
        }
        assert_eq!(b9.len(), 9, "9-genome metagenome must yield 9 bins, got {}", b9.len());
        assert!(r9.len() >= 150, "expected >= 150/162 contigs binned for 9 genomes, got {}", r9.len());
        for gs in b9.values() {
            assert_eq!(gs.len(), 1, "9-genome bins must be pure");
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_tax_weight_live_in_medoid_clustering_and_residual_preservation() {
        let dim = 8usize;

        // Part A: Order-level conflict on a < 1.5 Mb dataset (where post-hoc Tier 2B does NOT fire)
        // with feature cosine distance ~0.04 between two orders:
        // at tax_weight=0.0 they merge into 1 raw cluster; at tax_weight=1.0 blend_tax_distance
        // pushes them past medoid_radius / valley so they separate during medoid clustering.
        let n = 16usize;
        let names: Vec<String> = (0..n).map(|i| format!("o{i}")).collect();
        let mut raw_map: HashMap<String, RawLineage> = HashMap::new();
        for i in 0..8 {
            raw_map.insert(
                format!("o{i}"),
                parse_lineage_str("d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia"),
            );
        }
        for i in 8..16 {
            raw_map.insert(
                format!("o{i}"),
                parse_lineage_str("d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas"),
            );
        }
        let tax = build_taxon_table(&names, &raw_map, 16, 42, 1);

        // Two overlapping clusters with intra-cluster angle spread ~0.12 and center separation 0.22
        // (feature cosine distance ~0.024 between centers, no valley at tax_weight=0.0).
        let mut embs = vec![0.0f32; n * dim];
        let mut rng = Rng::seed_from_u64(88);
        for i in 0..n {
            let base_angle = if i < 8 { 0.0f32 } else { 0.22f32 };
            let jitter = ((rng.next_u64() % 1000) as f32 / 1000.0 - 0.5) * 0.16;
            let angle = base_angle + jitter;
            embs[i * dim] = angle.cos();
            embs[i * dim + 1] = angle.sin();
            for d in 2..dim {
                embs[i * dim + d] = ((rng.next_u64() % 1000) as f32 / 1000.0 - 0.5) * 0.05;
            }
            let norm: f32 = embs[i * dim..(i + 1) * dim].iter().map(|&x| x * x).sum::<f32>().sqrt();
            for d in 0..dim {
                embs[i * dim + d] /= norm;
            }
        }
        let lengths = vec![20_000usize; n]; // 320 kb total (< 1.5 Mb, so post-hoc Tier 2B inactive)

        let (cl_w0, st_w0) = cluster_tax_medoid(
            &embs,
            &lengths,
            n,
            dim,
            &tax,
            &ClusterConfig {
                seed: 42,
                threads: 1,
                tax_weight: 0.0,
                ..Default::default()
            },
        );
        let (cl_w1, st_w1) = cluster_tax_medoid(
            &embs,
            &lengths,
            n,
            dim,
            &tax,
            &ClusterConfig {
                seed: 42,
                threads: 1,
                tax_weight: 1.0,
                ..Default::default()
            },
        );
        assert_eq!(st_w0.n_raw_clusters, 1, "at tax_weight=0 close orders should merge");
        assert_eq!(cl_w0.len(), 1);
        assert!(
            st_w1.n_raw_clusters >= 2,
            "at tax_weight=1.0 blended medoid clustering must separate conflicting orders (got {} raw clusters)",
            st_w1.n_raw_clusters
        );
        assert_eq!(st_w1.n_tax_splits, 0, "separation must occur in medoid clustering, not post-hoc");
        for members in &cl_w1 {
            let ord0 = tax.lineages[members[0]].ranks[3];
            for &m in members {
                assert_eq!(tax.lineages[m].ranks[3], ord0);
            }
        }

        // Part B: Residual preservation during post-hoc split (Finding #13).
        // Two major phyla (400 kb each) + one minor phylum (150 kb, 6x25 kb) all seeded by an
        // unclassified medoid so post-hoc split executes and places the 150 kb phylum into minor_conflict.
        let n_res = 23usize; // 1 unclassified medoid + 8 P1 (200k) + 8 P2 (200k) + 6 P3 (150k) -> wait: make P1/P2 400k each
        let names_r: Vec<String> = (0..n_res).map(|i| format!("r{i}")).collect();
        let mut raw_r: HashMap<String, RawLineage> = HashMap::new();
        for i in 1..9 {
            raw_r.insert(
                format!("r{i}"),
                parse_lineage_str("d__Bacteria;p__Bacillota;c__Clostridia"),
            );
        }
        for i in 9..17 {
            raw_r.insert(
                format!("r{i}"),
                parse_lineage_str("d__Bacteria;p__Bacteroidota;c__Bacteroidia"),
            );
        }
        for i in 17..23 {
            raw_r.insert(
                format!("r{i}"),
                parse_lineage_str("d__Bacteria;p__Actinomycetota;c__Actinomycetes"),
            );
        }
        let tax_r = build_taxon_table(&names_r, &raw_r, 16, 42, 1);
        let mut embs_r = vec![0.0f32; n_res * dim];
        for i in 0..n_res {
            embs_r[i * dim] = 1.0;
        }
        let mut lengths_r = vec![50_000usize; n_res];
        lengths_r[0] = 60_000;
        for i in 17..23 {
            lengths_r[i] = 25_000; // 6 * 25 kb = 150 kb (< 200 kb default --minfasta, >= 50 kb custom --minfasta)
        }
        let (cl_r, _) = cluster_tax_medoid(
            &embs_r,
            &lengths_r,
            n_res,
            dim,
            &tax_r,
            &ClusterConfig {
                seed: 42,
                threads: 1,
                tax_weight: 0.35,
                ..Default::default()
            },
        );
        // Every single input contig must be preserved (zero silent drops).
        let total_out: usize = cl_r.iter().map(|c| c.len()).sum();
        assert_eq!(total_out, n_res, "no contigs may be discarded during taxonomic splits");
        // Verify the 150 kb Actinomycetota minor group survives as a 150 kb pure bin.
        let p3_tid = tax_r.lineages[17].ranks[1];
        let p3_bp: usize = cl_r
            .iter()
            .filter(|c| c.iter().all(|&m| tax_r.lineages[m].ranks[1] == p3_tid))
            .map(|c| c.iter().map(|&m| lengths_r[m]).sum::<usize>())
            .max()
            .unwrap_or(0);
        assert_eq!(p3_bp, 150_000, "150 kb minor-phylum residual must be preserved intact");
    }

    #[test]
    fn test_generic_contigname_depths_retains_all_samples() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_generic_d_{}", process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let generic = dir.join("generic.tsv");
        fs::write(&generic, "contigName\ts1\ts2\na\t15\t3\nb\t5\t3\n").unwrap();

        let d_jgi = read_depths_jgi(&generic).unwrap();
        let d_ab = read_abundance_tsv(&generic).unwrap();
        assert_eq!(d_jgi.n_samples, 2, "generic contigName header must keep both samples");
        assert_eq!(d_jgi.sample_names, vec!["s1", "s2"]);
        assert_eq!(d_jgi.depths["a"], vec![15.0, 3.0]);
        assert_eq!(d_jgi.depths["b"], vec![5.0, 3.0]);
        assert_eq!(d_jgi.n_samples, d_ab.n_samples);
        assert_eq!(d_jgi.sample_names, d_ab.sample_names);
        assert_eq!(d_jgi.depths, d_ab.depths);

        // Full 3-column JGI metadata header still parses as JGI.
        let jgi_3col = dir.join("jgi3.tsv");
        fs::write(
            &jgi_3col,
            "contigName\tcontigLen\ttotalAvgDepth\na\t5000\t12.5\nb\t5000\t4.0\n",
        )
        .unwrap();
        let d3 = read_depths_jgi(&jgi_3col).unwrap();
        assert_eq!(d3.n_samples, 1);
        assert_eq!(d3.sample_names, vec!["totalAvgDepth"]);
        assert_eq!(d3.depths["a"], vec![12.5]);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_damaged_and_short_depth_rows_rejected_with_diagnostics() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_damaged_d_{}", process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // Short row with single malformed token "bad" replacing two numeric fields.
        let short_bad = dir.join("short_bad.tsv");
        fs::write(&short_bad, "contig\ts1\ts2\na\t15\t3\nb\tbad\n").unwrap();
        let err_short = read_depths_jgi(&short_bad).err().expect("short row must fail");
        assert!(err_short.contains(":3"), "expected line 3 diagnostic, got: {err_short}");
        assert!(
            read_abundance_tsv(&short_bad).is_err(),
            "read_abundance_tsv must also reject short row"
        );

        // Same column count but non-numeric token in column 2.
        let non_num = dir.join("non_num.tsv");
        fs::write(&non_num, "contig\ts1\ts2\na\t15\t3\nb\tbad\t3\n").unwrap();
        let err_num = read_depths_jgi(&non_num).err().expect("non-numeric depth must fail");
        assert!(
            err_num.contains(":3") && err_num.contains("column 2"),
            "expected line 3 column 2 diagnostic, got: {err_num}"
        );

        // Non-finite and negative depths rejected.
        for (name, body) in [
            ("nan.tsv", "contig\ts1\ts2\na\tNaN\t3\n"),
            ("inf.tsv", "contig\ts1\ts2\na\tinf\t3\n"),
            ("neg.tsv", "contig\ts1\ts2\na\t-2.5\t3\n"),
            ("headerless_bad.tsv", "a\t15\tbad\n"),
        ] {
            let p = dir.join(name);
            fs::write(&p, body).unwrap();
            assert!(
                read_depths_jgi(&p).is_err(),
                "invalid depth table '{name}' must be rejected"
            );
            assert!(
                read_abundance_tsv(&p).is_err(),
                "invalid abundance table '{name}' must be rejected"
            );
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_reused_bins_dir_with_stale_fastas_rejected_before_writing() {
        let dir = env::temp_dir().join(format!("vamb_tax_rs_test_stale_bins_{}", process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let fa = dir.join("asm.fa");
        let seq = make_synthetic_dna(888, 3000, 0.5, 0);
        let seq_s = std::str::from_utf8(&seq).unwrap();
        fs::write(&fa, format!(">a\n{seq_s}\n>b\n{seq_s}\n")).unwrap();

        let ab = dir.join("generic.tsv");
        fs::write(&ab, "contigName\ts1\ts2\na\t15\t3\nb\t5\t3\n").unwrap();

        let bins_dir = dir.join("bins");
        let out_tsv = dir.join("bins.tsv");

        // Run 1: minfasta=0 emits FASTAs into fresh bins_dir.
        run(CliConfig {
            fasta: Some(fa.clone()),
            depths: None,
            abundance: Some(ab.clone()),
            features: None,
            taxonomy: None,
            out: out_tsv.clone(),
            bins_dir: Some(bins_dir.clone()),
            bin_prefix: "vamb_tax_rs".to_string(),
            min_len: 100,
            min_bin_bp: 0,
            allow_missing_depths: false,
            tax_weight: 0.0,
            threads: 1,
            seed: 42,
            tnf_dim: 8,
            tax_dim: 8,
            alpha: None,
            medoid_radius: 0.05,
            max_radius: 0.30,
        })
        .unwrap();
        let initial_tsv = fs::read_to_string(&out_tsv).unwrap();
        assert!(!initial_tsv.is_empty(), "run 1 should emit binned contigs");
        assert!(bins_dir.join("vamb_tax_rs_001.fa").exists());

        // Run 2: reusing the same --bins-dir with minfasta=100000 (0 bins) must error before touching -o.
        let err = run(CliConfig {
            fasta: Some(fa.clone()),
            depths: None,
            abundance: Some(ab),
            features: None,
            taxonomy: None,
            out: out_tsv.clone(),
            bins_dir: Some(bins_dir.clone()),
            bin_prefix: "vamb_tax_rs".to_string(),
            min_len: 100,
            min_bin_bp: 100_000,
            allow_missing_depths: false,
            tax_weight: 0.0,
            threads: 1,
            seed: 42,
            tnf_dim: 8,
            tax_dim: 8,
            alpha: None,
            medoid_radius: 0.05,
            max_radius: 0.30,
        });
        assert!(err.is_err(), "reusing non-empty --bins-dir must be rejected");
        assert_eq!(
            fs::read_to_string(&out_tsv).unwrap(),
            initial_tsv,
            "failed run must not overwrite -o TSV"
        );

        // Direct write_bin_fastas call with empty map must also reject stale FASTAs.
        let empty_map: HashMap<String, String> = HashMap::new();
        assert!(write_bin_fastas(&fa, &bins_dir, &empty_map).is_err());

        let _ = fs::remove_dir_all(&dir);
    }
}
