mod encoder;
mod features;
mod graph;
mod io;
mod louvain;

use encoder::{build_marker_conflict_pairs, ContrastiveMlp};
use features::{build_features_from_contigs, build_features_from_precomputed};
use graph::{build_knn_graph, MarkerBitset};
use io::{
    read_depths, read_fasta, read_features_tsv, read_markers, write_bin_fastas, write_contig2bin,
    write_features_tsv, DepthTable,
};
use louvain::{cluster_leiden, recluster_with_markers, ClusterObjective};

use std::collections::HashMap;
use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

struct Config {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    features_in: Option<PathBuf>,
    save_features: Option<PathBuf>,
    markers: Option<PathBuf>,
    out: PathBuf,
    out_bins_dir: Option<PathBuf>,
    bin_prefix: String,
    min_len: usize,
    ml_min_len: usize,
    min_bin_bp: usize,
    threads: usize,
    seed: u64,
    epochs: usize,
    knn: usize,
    objective: ClusterObjective,
    resolution: f64,
    restarts: usize,
}

fn print_usage() {
    eprintln!(
        "semibin-rs 0.2.0 — Pure-Rust SemiBin2-inspired self-supervised contrastive metagenomic binner\n\n\
         ALGORITHM NOTES:\n\
         \tContrastive MLP (136-TNF CLR + depth -> 128 -> 64) trained with must-link cosine attraction\n\
         \t(1 - cos) and divergent/marker-conflict hinge repulsion, gated symmetric kNN graph (exact\n\
         \t<=10k contigs, spherical k-means IVF above), and multi-level Leiden (MapEquation/CPM/Modularity).\n\
         \tUses a fixed --min-len default (2000 bp) and +/-0.04 feature jitter for must-link pairs when\n\
         \trun in --features mode without --fasta.\n\n\
         USAGE:\n\
         \tsemibin-rs --fasta contigs.fa --depths depths.txt --out out_contig2bin.tsv [OPTIONS]\n\
         \tsemibin-rs --features features.tsv --out out_contig2bin.tsv [OPTIONS]\n\n\
         OPTIONS:\n\
         \t--fasta <PATH>          Input assembly FASTA\n\
         \t--depths <PATH>         MetaBAT2 JGI depth table or contig\\tdepth TSV\n\
         \t--features <PATH>       Precomputed features TSV (alternative to --fasta/--depths)\n\
         \t--save-features <PATH>  Write extracted TNF+depth features TSV for reuse\n\
         \t--markers <PATH>        Optional SCG markers (.json or contig\\tmarker TSV)\n\
         \t--out <PATH>            Output contig2bin TSV (required)\n\
         \t--out-bins-dir <DIR>    Optional directory to write per-bin FASTA files\n\
         \t--bin-prefix <STR>      Bin ID prefix (default: semibin_rs)\n\
         \t--min-len <INT>         Minimum contig length in bp (default: 2000)\n\
         \t--ml-min-len <INT>      Minimum contig length to split for must-link pairs (default: 4000)\n\
         \t--min-bin-bp <INT>      Minimum total bin size in bp (default: 200000)\n\
         \t--threads <INT>         Worker threads (default: 8)\n\
         \t--seed <INT>            Deterministic RNG seed (default: 42)\n\
         \t--epochs <INT>          Contrastive MLP training epochs (default: 15)\n\
         \t--knn <INT>             kNN neighborhood size (default: 200)\n\
         \t--objective <STR>       Leiden objective: map, cpm, or modularity (default: map)\n\
         \t--resolution <FLOAT>    Clustering resolution parameter gamma (default: 1.0)\n\
         \t--restarts <INT>        Parallel Leiden restarts (default: 6)\n\
         \t-h, --help              Print help"
    );
}

const DEFAULT_KNN: usize = 200;

fn parse_args() -> Result<Config, String> {
    let args: Vec<String> = env::args().collect();
    if args.len() <= 1 {
        print_usage();
        process::exit(1);
    }
    if args.iter().skip(1).any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }
    parse_args_from(&args)
}

fn parse_args_from(args: &[String]) -> Result<Config, String> {
    let mut cfg = Config {
        fasta: None,
        depths: None,
        features_in: None,
        save_features: None,
        markers: None,
        out: PathBuf::new(),
        out_bins_dir: None,
        bin_prefix: "semibin_rs".to_string(),
        min_len: 2000,
        ml_min_len: 4000,
        min_bin_bp: 200_000,
        threads: 8,
        seed: 42,
        epochs: 15,
        knn: DEFAULT_KNN,
        objective: ClusterObjective::MapEquation,
        resolution: 1.0,
        restarts: 6,
    };

    let mut i = 1;
    while i < args.len() {
        let flag = args[i].as_str();
        let next_val = |idx: &mut usize| -> Result<String, String> {
            *idx += 1;
            args.get(*idx)
                .cloned()
                .ok_or_else(|| format!("Missing value for {}", flag))
        };
        match flag {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "--fasta" | "-i" => cfg.fasta = Some(PathBuf::from(next_val(&mut i)?)),
            "--depths" | "-d" => cfg.depths = Some(PathBuf::from(next_val(&mut i)?)),
            "--features" => cfg.features_in = Some(PathBuf::from(next_val(&mut i)?)),
            "--save-features" => cfg.save_features = Some(PathBuf::from(next_val(&mut i)?)),
            "--markers" => cfg.markers = Some(PathBuf::from(next_val(&mut i)?)),
            "--out" | "-o" => cfg.out = PathBuf::from(next_val(&mut i)?),
            "--out-bins-dir" => cfg.out_bins_dir = Some(PathBuf::from(next_val(&mut i)?)),
            "--bin-prefix" => cfg.bin_prefix = next_val(&mut i)?,
            "--min-len" => {
                cfg.min_len = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --min-len".to_string())?
            }
            "--ml-min-len" => {
                cfg.ml_min_len = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --ml-min-len".to_string())?
            }
            "--min-bin-bp" => {
                cfg.min_bin_bp = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --min-bin-bp".to_string())?
            }
            "--threads" | "-t" | "-p" => {
                cfg.threads = next_val(&mut i)?
                    .parse::<usize>()
                    .map_err(|_| "Invalid --threads".to_string())?
                    .max(1)
            }
            "--seed" => {
                cfg.seed = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --seed".to_string())?
            }
            "--epochs" => {
                cfg.epochs = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --epochs".to_string())?
            }
            "--knn" | "-k" => {
                cfg.knn = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --knn".to_string())?
            }
            "--objective" => {
                cfg.objective = ClusterObjective::from_str(&next_val(&mut i)?)?;
            }
            "--resolution" => {
                let raw = next_val(&mut i)?;
                cfg.resolution = raw
                    .parse()
                    .map_err(|_| format!("Invalid --resolution '{}'", raw))?;
                if !cfg.resolution.is_finite() || cfg.resolution <= 0.0 {
                    return Err(format!(
                        "--resolution must be a finite number > 0, got '{}'",
                        raw
                    ));
                }
            }
            "--restarts" => {
                cfg.restarts = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid --restarts".to_string())?
            }
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if cfg.out.as_os_str().is_empty() {
        return Err("Missing required argument --out".to_string());
    }
    if cfg.fasta.is_none() && cfg.features_in.is_none() {
        return Err("Must provide either --fasta or --features".to_string());
    }
    validate_output_options(&cfg)?;
    Ok(cfg)
}

fn validate_output_options(cfg: &Config) -> Result<(), String> {
    if cfg.out_bins_dir.is_some() {
        if cfg.features_in.is_some() {
            return Err(
                "--out-bins-dir is not supported in --features mode; use --fasta without --features to write per-bin FASTAs"
                    .to_string(),
            );
        }
        if cfg.fasta.is_none() {
            return Err("--out-bins-dir requires --fasta input".to_string());
        }
    }
    Ok(())
}

fn run(cfg: &Config) -> Result<(), String> {
    validate_output_options(cfg)?;
    let t0 = Instant::now();

    // Stage 1: Load inputs and extract canonical 136-dim TNF + depth features.
    let (contigs_opt, names, lengths, ds) = if let Some(ref feat_path) = cfg.features_in {
        let pf = read_features_tsv(feat_path, cfg.min_len)?;
        let ds = build_features_from_precomputed(
            pf.tnf,
            &pf.lengths,
            pf.n_samples,
            pf.has_var,
            pf.depth_mean,
            pf.depth_var,
            cfg.ml_min_len,
            cfg.seed,
        );
        (None, pf.names, pf.lengths, ds)
    } else {
        let fasta_path = cfg.fasta.as_ref().unwrap();
        let contigs = read_fasta(fasta_path, cfg.min_len)?;
        let depths = if let Some(ref dp) = cfg.depths {
            read_depths(dp)?
        } else {
            DepthTable {
                n_samples: 0,
                has_var: false,
                map: HashMap::new(),
            }
        };
        let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
        let lengths: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
        let ds = build_features_from_contigs(&contigs, &depths, cfg.ml_min_len, cfg.threads)?;
        (Some(contigs), names, lengths, ds)
    };

    if let Some(ref sf) = cfg.save_features {
        write_features_tsv(
            sf,
            &names,
            &lengths,
            &ds.raw_tnf,
            ds.n_samples,
            ds.has_var,
            &ds.depth_mean,
            &ds.depth_var,
        )?;
    }

    let t_feat = t0.elapsed().as_secs_f64();
    eprintln!(
        "[semibin-rs] Stage 1 features: {} contigs (>={} bp, {:.2} Mb), {} samples (var={}), {} must-link pairs, dim={} ({:.2}s)",
        ds.n_contigs,
        cfg.min_len,
        lengths.iter().sum::<usize>() as f64 / 1e6,
        ds.n_samples,
        ds.has_var,
        ds.ml_parent.len(),
        ds.feat_dim,
        t_feat
    );

    if ds.n_contigs == 0 {
        write_contig2bin(&cfg.out, &[])?;
        return Ok(());
    }

    let markers_opt = match cfg.markers {
        Some(ref mp) => Some(read_markers(mp)?),
        None => None,
    };
    let marker_conflicts = match markers_opt {
        Some(ref m) => build_marker_conflict_pairs(&names, m, 200_000),
        None => Vec::new(),
    };
    if !marker_conflicts.is_empty() {
        eprintln!(
            "[semibin-rs] Loaded {} marker-conflict cannot-link pairs",
            marker_conflicts.len()
        );
    }

    if ds.x.iter().any(|v| !v.is_finite()) {
        return Err(
            "Computed feature matrix contains non-finite values; refusing to emit assignments"
                .to_string(),
        );
    }

    // Stage 2: Self-supervised contrastive MLP embedding.
    let t2 = Instant::now();
    let mut model = ContrastiveMlp::new(ds.feat_dim, cfg.seed);
    let final_loss = model.train(&ds, &marker_conflicts, cfg.epochs, cfg.seed, cfg.threads);
    if !final_loss.is_finite() {
        return Err(format!(
            "Contrastive MLP training produced non-finite loss ({}); refusing to emit assignments",
            final_loss
        ));
    }
    let emb = model.embed_all(&ds.x, ds.n_contigs, cfg.threads);
    if emb.iter().any(|v| !v.is_finite()) {
        return Err(
            "Contrastive MLP produced non-finite embeddings; refusing to emit assignments"
                .to_string(),
        );
    }
    let t_train = t2.elapsed().as_secs_f64();
    eprintln!(
        "[semibin-rs] Stage 2 contrastive MLP: {} epochs, final_loss={:.4}, emb={}x64 ({:.2}s)",
        cfg.epochs, final_loss, ds.n_contigs, t_train
    );

    // Stage 3: kNN cosine + abundance-weighted depth affinity graph + multi-level Leiden clustering.
    let t3 = Instant::now();
    let marker_bits = match markers_opt {
        Some(ref m) => MarkerBitset::from_markers(&names, m),
        None => MarkerBitset::empty(ds.n_contigs),
    };
    let edges = build_knn_graph(&ds, &emb, cfg.knn, &marker_bits, cfg.seed, cfg.threads);
    let t_graph = t3.elapsed().as_secs_f64();

    let t4 = Instant::now();
    let (mut labels, obj_score) = cluster_leiden(
        ds.n_contigs,
        &edges,
        cfg.objective,
        cfg.resolution,
        cfg.restarts,
        cfg.seed,
        cfg.threads,
    );
    if !obj_score.is_finite() {
        return Err(format!(
            "Leiden clustering produced non-finite objective score ({}); refusing to emit assignments",
            obj_score
        ));
    }
    let mut n_splits = 0usize;
    if let Some(ref m) = markers_opt {
        n_splits = recluster_with_markers(
            &mut labels,
            &lengths,
            &names,
            m,
            &ds,
            &emb,
            &edges,
            cfg.objective,
            cfg.resolution,
            cfg.min_bin_bp,
            cfg.seed,
        );
    }
    let t_cluster = t4.elapsed().as_secs_f64();
    eprintln!(
        "[semibin-rs] Stage 3 graph+Leiden({}): {} edges ({:.2}s), score={:.4}, scg_splits={} ({:.2}s)",
        cfg.objective.as_str(),
        edges.len(),
        t_graph,
        obj_score,
        n_splits,
        t_cluster
    );

    // Filter bins by minimum total bp and sort deterministically by descending total bp.
    let max_lbl = labels.iter().copied().max().unwrap_or(0);
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); max_lbl + 1];
    let mut group_bp: Vec<usize> = vec![0; max_lbl + 1];
    for (ci, &lbl) in labels.iter().enumerate() {
        groups[lbl].push(ci);
        group_bp[lbl] += lengths[ci];
    }

    let mut kept: Vec<(usize, usize, String)> = Vec::new();
    for (lbl, members) in groups.iter().enumerate() {
        if group_bp[lbl] >= cfg.min_bin_bp && !members.is_empty() {
            let first_name = names[members[0]].clone();
            kept.push((group_bp[lbl], lbl, first_name));
        }
    }
    kept.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.2.cmp(&b.2)));

    let mut assignments: Vec<(String, String)> = Vec::new();
    let mut bin_members: Vec<(String, Vec<usize>)> = Vec::with_capacity(kept.len());
    let mut total_binned_bp = 0usize;

    for (rank, &(bp, lbl, _)) in kept.iter().enumerate() {
        let bin_id = format!("{}_{:03}", cfg.bin_prefix, rank + 1);
        total_binned_bp += bp;
        let members = &groups[lbl];
        for &ci in members {
            assignments.push((names[ci].clone(), bin_id.clone()));
        }
        bin_members.push((bin_id, members.clone()));
    }

    if let Some(ref bin_dir) = cfg.out_bins_dir {
        let contigs = contigs_opt
            .as_ref()
            .ok_or_else(|| "--out-bins-dir is not supported in --features mode".to_string())?;
        write_bin_fastas(bin_dir, contigs, &bin_members)?;
    }
    write_contig2bin(&cfg.out, &assignments)?;

    eprintln!(
        "[semibin-rs] Done: {} bins (>={} kb), {} contigs binned ({:.2} Mb), total {:.2}s",
        kept.len(),
        cfg.min_bin_bp / 1000,
        assignments.len(),
        total_binned_bp as f64 / 1e6,
        t0.elapsed().as_secs_f64()
    );

    Ok(())
}

fn main() {
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("[semibin-rs] Error: {}", e);
            process::exit(1);
        }
    };
    if let Err(e) = run(&cfg) {
        eprintln!("[semibin-rs] Error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use encoder::Rng;
    use io::Contig;

    fn make_genome_seq(rng: &mut Rng, len: usize, gc_prob: f32) -> Vec<u8> {
        let mut seq = Vec::with_capacity(len);
        for _ in 0..len {
            let u = rng.next_f32();
            let b = if u < gc_prob * 0.5 {
                b'G'
            } else if u < gc_prob {
                b'C'
            } else if u < gc_prob + (1.0 - gc_prob) * 0.5 {
                b'A'
            } else {
                b'T'
            };
            seq.push(b);
        }
        seq
    }

    #[test]
    fn end_to_end_synthetic_two_species_deterministic() {
        let mut rng = Rng::from_seed(777);
        let mut contigs = Vec::new();
        let mut depth_map = HashMap::new();

        // Species A: GC 0.35, depth ~8x, 30 contigs of 8 kb (240 kb total).
        for i in 0..30 {
            let name = format!("spA_{}", i);
            let seq = make_genome_seq(&mut rng, 8000, 0.35);
            contigs.push(Contig { name: name.clone(), seq });
            let d = 8.0 + (rng.next_f32() - 0.5) * 1.5;
            depth_map.insert(name, (vec![d], vec![12.0]));
        }
        // Species B: GC 0.65, depth ~25x, 30 contigs of 8 kb (240 kb total).
        for i in 0..30 {
            let name = format!("spB_{}", i);
            let seq = make_genome_seq(&mut rng, 8000, 0.65);
            contigs.push(Contig { name: name.clone(), seq });
            let d = 25.0 + (rng.next_f32() - 0.5) * 2.5;
            depth_map.insert(name, (vec![d], vec![35.0]));
        }

        let depths = DepthTable {
            n_samples: 1,
            has_var: true,
            map: depth_map,
        };

        let ds1 = build_features_from_contigs(&contigs, &depths, 4000, 1).unwrap();
        let ds4 = build_features_from_contigs(&contigs, &depths, 4000, 4).unwrap();
        assert_eq!(ds1.n_contigs, 60);
        assert_eq!(ds1.ml_parent.len(), 60);
        assert_eq!(ds1.x, ds4.x, "feature extraction must be bit-identical across thread counts");

        let mut m1 = ContrastiveMlp::new(ds1.feat_dim, 42);
        m1.train(&ds1, &[], 12, 42, 1);
        let e1 = m1.embed_all(&ds1.x, ds1.n_contigs, 1);

        let mut m4 = ContrastiveMlp::new(ds4.feat_dim, 42);
        m4.train(&ds4, &[], 12, 42, 4);
        let e4 = m4.embed_all(&ds4.x, ds4.n_contigs, 4);
        assert_eq!(
            e1, e4,
            "training and inference must be bit-identical between threads=1 and threads=4"
        );

        let empty_bits = MarkerBitset::empty(ds1.n_contigs);
        let edges1 = build_knn_graph(&ds1, &e1, 25, &empty_bits, 42, 1);
        let edges4 = build_knn_graph(&ds4, &e4, 25, &empty_bits, 42, 4);
        assert_eq!(edges1.len(), edges4.len());
        for (a, b) in edges1.iter().zip(&edges4) {
            assert_eq!((a.u, a.v, a.w.to_bits()), (b.u, b.v, b.w.to_bits()));
        }

        let (labels1, score1) = cluster_leiden(
            ds1.n_contigs,
            &edges1,
            ClusterObjective::MapEquation,
            1.0,
            4,
            42,
            1,
        );
        let (labels, score4) = cluster_leiden(
            ds4.n_contigs,
            &edges4,
            ClusterObjective::MapEquation,
            1.0,
            4,
            42,
            4,
        );
        assert_eq!(labels1, labels);
        assert_eq!(score1.to_bits(), score4.to_bits());

        // Verify all Species A contigs share one bin and all Species B contigs share another.
        let lbl_a = labels[0];
        let lbl_b = labels[30];
        assert_ne!(lbl_a, lbl_b);
        for i in 0..30 {
            assert_eq!(labels[i], lbl_a, "spA contig {} misassigned", i);
            assert_eq!(labels[30 + i], lbl_b, "spB contig {} misassigned", i);
        }
    }

    #[test]
    fn default_knn_is_200_and_avoids_oversplitting_fragmented_genomes() {
        let args: Vec<String> = ["semibin-rs", "--fasta", "in.fa", "--out", "out.tsv"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let cfg = parse_args_from(&args).expect("parse_args_from failed");
        assert_eq!(cfg.knn, 200);

        // Two fragmented genomes (120 contigs each, 6 kb/contig) must each stay intact under default knn=200.
        let mut rng = Rng::from_seed(888);
        let mut contigs = Vec::new();
        let mut depth_map = HashMap::new();
        for i in 0..120 {
            let name = format!("gA_{}", i);
            let seq = make_genome_seq(&mut rng, 6000, 0.35);
            contigs.push(Contig { name: name.clone(), seq });
            let d = 12.0 + (rng.next_f32() - 0.5) * 2.0;
            depth_map.insert(name, (vec![d], vec![16.0]));
        }
        for i in 0..120 {
            let name = format!("gB_{}", i);
            let seq = make_genome_seq(&mut rng, 6000, 0.65);
            contigs.push(Contig { name: name.clone(), seq });
            let d = 32.0 + (rng.next_f32() - 0.5) * 3.0;
            depth_map.insert(name, (vec![d], vec![40.0]));
        }
        let depths = DepthTable {
            n_samples: 1,
            has_var: true,
            map: depth_map,
        };
        let ds = build_features_from_contigs(&contigs, &depths, 4000, 2).unwrap();
        let mut model = ContrastiveMlp::new(ds.feat_dim, 42);
        model.train(&ds, &[], 10, 42, 2);
        let emb = model.embed_all(&ds.x, ds.n_contigs, 2);
        let empty_bits = MarkerBitset::empty(ds.n_contigs);
        let edges = build_knn_graph(&ds, &emb, cfg.knn, &empty_bits, 42, 2);
        let (labels, _) = cluster_leiden(
            ds.n_contigs,
            &edges,
            ClusterObjective::MapEquation,
            1.0,
            4,
            42,
            2,
        );
        let lbl_a = labels[0];
        let lbl_b = labels[120];
        assert_ne!(lbl_a, lbl_b);
        for i in 0..120 {
            assert_eq!(labels[i], lbl_a, "gA contig {} split", i);
            assert_eq!(labels[120 + i], lbl_b, "gB contig {} split", i);
        }
    }

    #[test]
    fn missing_depth_rows_warn_and_zero_match_errors() {
        let mut rng = Rng::from_seed(999);
        let contigs: Vec<Contig> = (0..6)
            .map(|i| Contig {
                name: format!("ctg_{}", i),
                seq: make_genome_seq(&mut rng, 4000, 0.45),
            })
            .collect();

        // 0% match must return Err.
        let mut mismatch_map = HashMap::new();
        mismatch_map.insert("other_0".to_string(), (vec![10.0], vec![12.0]));
        let mismatch_depths = DepthTable {
            n_samples: 1,
            has_var: true,
            map: mismatch_map,
        };
        let err = build_features_from_contigs(&contigs, &mismatch_depths, 4000, 2)
            .err()
            .expect("expected error on 0% depth overlap");
        assert!(err.contains("matched 0"), "unexpected error: {}", err);

        // Partial match succeeds with missing_depths tracked and warning emitted.
        let mut partial_map = HashMap::new();
        for i in 0..4 {
            partial_map.insert(format!("ctg_{}", i), (vec![15.0], vec![20.0]));
        }
        let partial_depths = DepthTable {
            n_samples: 1,
            has_var: true,
            map: partial_map,
        };
        let ds = build_features_from_contigs(&contigs, &partial_depths, 4000, 2)
            .expect("partial depth overlap should succeed");
        assert_eq!(ds.missing_depths, 2);
    }

    fn tmp_dir(tag: &str) -> PathBuf {
        let dir = env::temp_dir().join(format!(
            "semibin_rs_test_{}_{}_{}",
            tag,
            process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn make_feat_tsv(path: &std::path::Path, rows: usize) {
        let mut s = String::from("contig\tlength\td_0\tv_0");
        for k in 0..136 {
            s.push_str(&format!("\ttnf_{}", k));
        }
        s.push('\n');
        for i in 0..rows {
            s.push_str(&format!("r{}\t2300\t{}\t3", i, i + 1));
            for k in 0..136 {
                s.push_str(if k == i { "\t1" } else { "\t0" });
            }
            s.push('\n');
        }
        std::fs::write(path, s).unwrap();
    }

    #[test]
    fn depth_header_schema_three_field_plain_and_paired() {
        let dir = tmp_dir("depth_schema");

        // 3-field JGI summary: contigLen must NOT be treated as a depth sample.
        let jgi3 = dir.join("jgi3.tsv");
        std::fs::write(&jgi3, "contigName\tcontigLen\ttotalAvgDepth\nr0\t3\t0\n").unwrap();
        let dt3 = read_depths(&jgi3).unwrap();
        assert_eq!(dt3.n_samples, 1);
        assert!(!dt3.has_var);
        assert_eq!(dt3.map["r0"].0, vec![0.0]);

        // Plain TSV starting with contigName: preserve all 3 columns A, B, C.
        let plain = dir.join("plain.tsv");
        std::fs::write(&plain, "contigName\tA\tB\tC\nr0\t5\t0\t0\n").unwrap();
        let dtp = read_depths(&plain).unwrap();
        assert_eq!(dtp.n_samples, 3);
        assert!(!dtp.has_var);
        assert_eq!(dtp.map["r0"].0, vec![5.0, 0.0, 0.0]);

        // Standard paired JGI table.
        let paired = dir.join("paired.tsv");
        std::fs::write(
            &paired,
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\n\
             r0\t2300\t15.0\t10.0\t2.5\t20.0\t4.0\n",
        )
        .unwrap();
        let dtv = read_depths(&paired).unwrap();
        assert_eq!(dtv.n_samples, 2);
        assert!(dtv.has_var);
        assert_eq!(dtv.map["r0"].0, vec![10.0, 20.0]);
        assert_eq!(dtv.map["r0"].1, vec![2.5, 4.0]);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn rejects_nonfinite_inputs_and_cli_options_without_replacing_output() {
        let dir = tmp_dir("nonfinite");
        let out_tsv = dir.join("sentinel.tsv");
        std::fs::write(&out_tsv, "SENTINEL\tKEEP\n").unwrap();

        // Non-finite CLI --resolution must fail.
        for bad in ["NaN", "inf", "-inf", "0"] {
            let args = vec![
                "semibin-rs".to_string(),
                "--features".to_string(),
                "f.tsv".to_string(),
                "--out".to_string(),
                out_tsv.to_string_lossy().into_owned(),
                "--resolution".to_string(),
                bad.to_string(),
            ];
            let err = parse_args_from(&args)
                .err()
                .expect("non-finite/non-positive resolution must fail");
            assert!(err.contains("--resolution"), "unexpected error: {}", err);
        }

        // inf in depth cell of depths TSV must fail.
        let bad_depth = dir.join("bad_depth.tsv");
        std::fs::write(&bad_depth, "contigName\tA\nr0\tinf\n").unwrap();
        assert!(read_depths(&bad_depth).is_err());

        // inf in depth cell and NaN in TNF cell of features TSV must fail without touching sentinel.
        let feat_ok = dir.join("feat_ok.tsv");
        make_feat_tsv(&feat_ok, 8);
        let ok_txt = std::fs::read_to_string(&feat_ok).unwrap();

        let feat_inf = dir.join("feat_inf.tsv");
        std::fs::write(&feat_inf, ok_txt.replacen("r0\t2300\t1\t", "r0\t2300\tinf\t", 1)).unwrap();
        let cfg_inf = parse_args_from(&[
            "semibin-rs".to_string(),
            "--features".to_string(),
            feat_inf.to_string_lossy().into_owned(),
            "--out".to_string(),
            out_tsv.to_string_lossy().into_owned(),
            "--epochs".to_string(),
            "1".to_string(),
            "--threads".to_string(),
            "1".to_string(),
            "--min-bin-bp".to_string(),
            "1".to_string(),
        ])
        .unwrap();
        assert!(run(&cfg_inf).is_err());
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        let feat_nan = dir.join("feat_nan.tsv");
        std::fs::write(&feat_nan, ok_txt.replacen("r0\t2300\t1\t3\t1", "r0\t2300\t1\t3\tNaN", 1))
            .unwrap();
        let cfg_nan = parse_args_from(&[
            "semibin-rs".to_string(),
            "--features".to_string(),
            feat_nan.to_string_lossy().into_owned(),
            "--out".to_string(),
            out_tsv.to_string_lossy().into_owned(),
            "--epochs".to_string(),
            "1".to_string(),
            "--threads".to_string(),
            "1".to_string(),
            "--min-bin-bp".to_string(),
            "1".to_string(),
        ])
        .unwrap();
        assert!(run(&cfg_nan).is_err());
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn rejects_out_bins_dir_in_feature_mode_before_writes_for_populated_and_empty_tables() {
        let dir = tmp_dir("feature_mode_bins_dir");
        let out_tsv = dir.join("sentinel.tsv");
        let bins_dir = dir.join("bins");
        let fa = dir.join("a.fa");
        std::fs::write(&fa, ">r0\nACGTACGT\n").unwrap();

        let feat_pop = dir.join("pop.tsv");
        make_feat_tsv(&feat_pop, 8);
        let feat_empty = dir.join("empty.tsv");
        make_feat_tsv(&feat_empty, 0);

        for (feat_path, with_fa) in [
            (&feat_pop, false),
            (&feat_pop, true),
            (&feat_empty, false),
            (&feat_empty, true),
        ] {
            std::fs::write(&out_tsv, "SENTINEL\tKEEP\n").unwrap();
            let mut argv = vec![
                "semibin-rs".to_string(),
                "--features".to_string(),
                feat_path.to_string_lossy().into_owned(),
                "--out".to_string(),
                out_tsv.to_string_lossy().into_owned(),
                "--out-bins-dir".to_string(),
                bins_dir.to_string_lossy().into_owned(),
                "--min-bin-bp".to_string(),
                "1".to_string(),
            ];
            if with_fa {
                argv.push("--fasta".to_string());
                argv.push(fa.to_string_lossy().into_owned());
            }
            let err = parse_args_from(&argv)
                .err()
                .expect("--out-bins-dir with --features must fail at parse");
            assert!(
                err.contains("--features"),
                "error should mention feature mode, got: {}",
                err
            );
            assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");
            assert!(!bins_dir.exists());

            // Also verify direct run() rejects even for empty feature tables without touching sentinel.
            let cfg = Config {
                fasta: if with_fa { Some(fa.clone()) } else { None },
                depths: None,
                features_in: Some(feat_path.clone()),
                save_features: None,
                markers: None,
                out: out_tsv.clone(),
                out_bins_dir: Some(bins_dir.clone()),
                bin_prefix: "semibin_rs".to_string(),
                min_len: 1,
                ml_min_len: 4000,
                min_bin_bp: 1,
                threads: 1,
                seed: 42,
                epochs: 1,
                knn: DEFAULT_KNN,
                objective: ClusterObjective::MapEquation,
                resolution: 1.0,
                restarts: 1,
            };
            let err = run(&cfg).expect_err("run() must reject --out-bins-dir in feature mode");
            assert!(err.contains("--features"), "unexpected error: {}", err);
            assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");
        }

        let _ = std::fs::remove_dir_all(&dir);
    }
}
