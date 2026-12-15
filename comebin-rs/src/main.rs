mod encoder;
mod features;
mod graph;
mod io;
mod leiden;
mod markers;
mod rng;

use crate::encoder::{train_contrastive_encoder, TrainConfig};
use crate::features::{build_from_fasta, build_from_precomputed};
use crate::graph::build_knn_graph;
use crate::io::{
    read_depths, read_fasta, read_features_tsv, read_markers, write_bins_fasta_streaming,
    write_bins_tsv,
};
use crate::leiden::cluster_with_resolution_selection;
use crate::markers::MarkerIndex;
use std::collections::{HashMap, HashSet};
use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

struct CliArgs {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    features: Option<PathBuf>,
    markers: Option<PathBuf>,
    out: Option<PathBuf>,
    bins_dir: Option<PathBuf>,
    min_len: usize,
    min_bin_bp: usize,
    views: usize,
    threads: usize,
    seed: u64,
    epochs: Option<usize>,
    batch_size: usize,
    knn: usize,
    temperature: f32,
    resolutions: Vec<f64>,
}

impl Default for CliArgs {
    fn default() -> Self {
        Self {
            fasta: None,
            depths: None,
            features: None,
            markers: None,
            out: None,
            bins_dir: None,
            min_len: 1000,
            min_bin_bp: 200_000,
            views: 4,
            threads: 4,
            seed: 42,
            epochs: None,
            batch_size: 128,
            knn: 30,
            temperature: 0.22,
            resolutions: vec![0.5, 1.0, 2.5, 5.0, 10.0, 20.0, 40.0],
        }
    }
}

fn print_usage() {
    eprintln!(
        "comebin-rs 0.1.0 — Pure-Rust multi-view contrastive metagenomic binner\n\n\
         USAGE:\n\
           comebin-rs --fasta <assembly.fa> [--depths <jgi_depths.txt>] -o <out.tsv> [OPTIONS]\n\
           comebin-rs --features <features.tsv> -o <out.tsv> [OPTIONS]\n\n\
         OPTIONS:\n\
           --fasta <FILE>         Assembly FASTA file\n\
           --depths <FILE>        MetaBAT2 JGI depth table or plain contig-depth TSV\n\
           --features <FILE>      Precomputed CLR-TNF + depth TSV (alternative to --fasta)\n\
           --markers <FILE>       Optional single-copy markers (JSON, TSV, or HMMER tblout)\n\
           -m, --min-len <INT>    Minimum contig length in bp [default: 1000]\n\
           --min-bin-bp <INT>     Minimum total bin size in bp [default: 200000]\n\
           --views <INT>          Augmented views per contig [default: 4]\n\
           --threads <INT>        Worker threads [default: 4]\n\
           --seed <INT>           Deterministic RNG seed [default: 42]\n\
           -o, --out <FILE>       Output contig-to-bin TSV\n\
           --bins-dir <DIR>       Optional directory to write per-bin FASTA files\n\
           --epochs <INT>         Contrastive training epochs [default: auto]\n\
           --batch-size <INT>     Mini-batch contigs per InfoNCE step [default: 128]\n\
           --knn <INT>            Neighbors per contig in cosine k-NN graph [default: 30]\n\
           --temperature <FLOAT>  InfoNCE softmax temperature [default: 0.22]\n\
           --resolutions <CSV>    Leiden resolution grid [default: 0.5,1,2.5,5,10,20,40]\n\
           -h, --help             Show this help message"
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let argv: Vec<String> = env::args().skip(1).collect();
    if argv.is_empty() {
        print_usage();
        process::exit(1);
    }
    if argv.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }
    parse_args_from(&argv)
}

fn parse_args_from(argv: &[String]) -> Result<CliArgs, String> {
    let mut args = CliArgs::default();

    let mut i = 0usize;
    while i < argv.len() {
        let flag = argv[i].as_str();
        let next_val = |idx: &mut usize, name: &str| -> Result<String, String> {
            *idx += 1;
            if *idx >= argv.len() {
                return Err(format!("Missing value for {}", name));
            }
            Ok(argv[*idx].clone())
        };

        match flag {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "--fasta" => args.fasta = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--depths" => args.depths = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--features" => args.features = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--markers" => args.markers = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "-o" | "--out" => args.out = Some(PathBuf::from(next_val(&mut i, flag)?)),
            "--bins-dir" | "--out-bins-dir" => {
                args.bins_dir = Some(PathBuf::from(next_val(&mut i, flag)?));
            }
            "-m" | "--min-len" => {
                let v = next_val(&mut i, flag)?;
                args.min_len = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?;
            }
            "--min-bin-bp" => {
                let v = next_val(&mut i, flag)?;
                args.min_bin_bp = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?;
            }
            "--views" => {
                let v = next_val(&mut i, flag)?;
                args.views = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?
                    .max(2);
            }
            "--threads" | "-t" => {
                let v = next_val(&mut i, flag)?;
                args.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?
                    .max(1);
            }
            "--seed" => {
                let v = next_val(&mut i, flag)?;
                args.seed = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?;
            }
            "--epochs" => {
                let v = next_val(&mut i, flag)?;
                args.epochs = Some(
                    v.parse()
                        .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?,
                );
            }
            "--batch-size" => {
                let v = next_val(&mut i, flag)?;
                args.batch_size = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?
                    .max(8);
            }
            "--knn" => {
                let v = next_val(&mut i, flag)?;
                args.knn = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid integer for {}: {}", flag, v))?
                    .max(2);
            }
            "--temperature" => {
                let v = next_val(&mut i, flag)?;
                args.temperature = v
                    .parse::<f32>()
                    .map_err(|_| format!("Invalid float for {}: {}", flag, v))?;
                if !args.temperature.is_finite() || args.temperature <= 0.0 {
                    return Err(format!(
                        "--temperature must be a finite number > 0, got '{}'",
                        v
                    ));
                }
            }
            "--resolutions" => {
                let v = next_val(&mut i, flag)?;
                let mut res = Vec::new();
                for part in v.split(',') {
                    let pt = part.trim();
                    if !pt.is_empty() {
                        let g: f64 = pt
                            .parse()
                            .map_err(|_| format!("Invalid resolution value: {}", pt))?;
                        if !g.is_finite() || g <= 0.0 {
                            return Err(format!(
                                "--resolutions values must be finite and > 0, got '{}'",
                                pt
                            ));
                        }
                        res.push(g);
                    }
                }
                if res.is_empty() {
                    return Err("--resolutions must contain at least one positive number".into());
                }
                args.resolutions = res;
            }
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if args.fasta.is_none() && args.features.is_none() {
        return Err("Either --fasta or --features must be provided".into());
    }
    if args.out.is_none() {
        return Err("--out / -o <out_tsv> is required".into());
    }
    Ok(args)
}

fn run(args: CliArgs) -> Result<(), String> {
    let t_total = Instant::now();

    // Stage 1: Load input and construct multi-view augmented feature dataset.
    let t1 = Instant::now();
    let ds = if let Some(ref feat_path) = args.features {
        let pre = read_features_tsv(feat_path, args.min_len)?;
        build_from_precomputed(pre, args.views, args.seed, args.threads)
    } else {
        let fasta_path = args.fasta.as_ref().unwrap();
        let contigs = read_fasta(fasta_path, args.min_len)?;
        let depth_table = match args.depths {
            Some(ref dp) => Some(read_depths(dp)?),
            None => None,
        };
        // Contig sequences are dropped right after feature + view extraction to keep peak RSS low.
        build_from_fasta(&contigs, depth_table.as_ref(), args.views, args.seed, args.threads)
    };
    let s1_sec = t1.elapsed().as_secs_f64();

    if ds.n_contigs == 0 {
        return Err(format!(
            "No contigs >= {} bp found in input",
            args.min_len
        ));
    }

    eprintln!(
        "[comebin-rs] Stage 1 multi-view features: {} contigs (>={} bp), {} sample(s), {} train contigs x {} views, dim={} ({:.2}s)",
        ds.n_contigs,
        args.min_len,
        ds.n_samples,
        ds.train_indices.len(),
        ds.n_views,
        ds.feat_dim,
        s1_sec
    );

    // Optional marker loading.
    let marker_idx = if let Some(ref mpath) = args.markers {
        let known: HashSet<String> = ds.names.iter().cloned().collect();
        let mmap = read_markers(mpath, &known)?;
        let idx = MarkerIndex::from_map(&ds.names, &mmap);
        eprintln!(
            "[comebin-rs] Markers loaded: {} marked contigs, {} unique markers (m_ref={:.1})",
            idx.n_marked_contigs, idx.n_unique_markers, idx.m_ref
        );
        idx
    } else {
        MarkerIndex::empty(ds.n_contigs)
    };

    // Stage 2: Pure-Rust Multi-View Contrastive MLP Encoder (InfoNCE).
    let t2 = Instant::now();
    let n_train = ds.train_indices.len();
    let epochs = args.epochs.unwrap_or_else(|| {
        if n_train < 5_000 {
            20
        } else if n_train < 20_000 {
            12
        } else {
            6
        }
    });
    let train_cfg = TrainConfig {
        epochs,
        batch_size: args.batch_size,
        temperature: args.temperature,
        lr: 1.5e-3,
        weight_decay: 1e-4,
        seed: args.seed,
        threads: args.threads,
    };
    let (encoder, final_loss) = train_contrastive_encoder(&ds, &marker_idx, &train_cfg);
    if !final_loss.is_finite() {
        return Err(format!(
            "Contrastive encoder training produced non-finite loss ({}); refusing to write outputs",
            final_loss
        ));
    }
    let embeddings = encoder.encode_all(&ds, args.threads);
    if embeddings.iter().any(|v| !v.is_finite()) {
        return Err(
            "Contrastive encoder produced non-finite embeddings; refusing to write outputs"
                .to_string(),
        );
    }
    let s2_sec = t2.elapsed().as_secs_f64();
    eprintln!(
        "[comebin-rs] Stage 2 InfoNCE MLP ({}->{}, {} epochs, tau={:.2}): final_loss={:.4} ({:.2}s)",
        ds.feat_dim,
        encoder::EMB_DIM,
        epochs,
        args.temperature,
        final_loss,
        s2_sec
    );

    // Stage 3: Sparse Cosine k-NN Graph.
    let t3 = Instant::now();
    let (graph, bw) = build_knn_graph(
        &ds,
        &embeddings,
        args.knn,
        &marker_idx,
        args.seed,
        args.threads,
    );
    let s3_sec = t3.elapsed().as_secs_f64();
    eprintln!(
        "[comebin-rs] Stage 3 sparse k-NN graph: {} undirected edges (k={}, bw={:.4}) ({:.2}s)",
        graph.nbrs.len() / 2,
        args.knn,
        bw,
        s3_sec
    );

    // Stage 4: Leiden Community Detection across Resolution Grid + Marker-Guided Selection & Splitting.
    let t4 = Instant::now();
    let cl = cluster_with_resolution_selection(
        &graph,
        &ds.lengths,
        &embeddings,
        &marker_idx,
        &args.resolutions,
        args.min_bin_bp,
        args.seed,
        args.threads,
    );
    let s4_sec = t4.elapsed().as_secs_f64();
    let grid_summary: Vec<String> = cl
        .resolution_scores
        .iter()
        .map(|&(g, nb, sc)| format!("r={:.1}:{}b({:.1})", g, nb, sc))
        .collect();
    eprintln!(
        "[comebin-rs] Stage 4 Leiden grid [{}] -> selected r={:.1}, splits={} ({:.2}s)",
        grid_summary.join(", "),
        cl.selected_resolution,
        cl.n_splits,
        s4_sec
    );

    // Stage 5: Write TSV and optional per-bin FASTA files.
    let out_path = args.out.as_ref().unwrap();
    write_bins_tsv(out_path, &ds.names, &cl.assignments)?;

    if let Some(ref bins_dir) = args.bins_dir {
        if let Some(ref fasta_path) = args.fasta {
            let mut c2b: HashMap<String, usize> = HashMap::new();
            for (i, b_opt) in cl.assignments.iter().enumerate() {
                if let Some(b) = b_opt {
                    c2b.insert(ds.names[i].clone(), *b);
                }
            }
            write_bins_fasta_streaming(fasta_path, bins_dir, &c2b)?;
        } else {
            eprintln!("[comebin-rs] Warning: --bins-dir ignored when --fasta is not supplied");
        }
    }

    let mut binned_contigs = 0usize;
    let mut binned_bp = 0usize;
    for (i, b_opt) in cl.assignments.iter().enumerate() {
        if b_opt.is_some() {
            binned_contigs += 1;
            binned_bp += ds.lengths[i];
        }
    }
    let total_sec = t_total.elapsed().as_secs_f64();
    eprintln!(
        "[comebin-rs] Done: {} bins (>={} bp), {} contigs binned ({:.2} Mb), total {:.2}s",
        cl.n_bins,
        args.min_bin_bp,
        binned_contigs,
        (binned_bp as f64) / 1e6,
        total_sec
    );
    Ok(())
}

fn main() {
    let args = match parse_args() {
        Ok(a) => a,
        Err(e) => {
            eprintln!("[comebin-rs] Argument error: {}", e);
            process::exit(2);
        }
    };
    if let Err(e) = run(args) {
        eprintln!("[comebin-rs] Error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::{build_canon_table, compute_clr_tnf};
    use crate::io::{Contig, DepthTable};
    use crate::rng::Rng;

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                other => other,
            })
            .collect()
    }

    fn synth_genome_seq(gc: f32, len: usize, rng: &mut Rng) -> Vec<u8> {
        let mut seq = Vec::with_capacity(len);
        let p_gc = gc * 0.5;
        let p_at = (1.0 - gc) * 0.5;
        for _ in 0..len {
            let u = rng.next_f32();
            let b = if u < p_at {
                b'A'
            } else if u < 2.0 * p_at {
                b'T'
            } else if u < 2.0 * p_at + p_gc {
                b'C'
            } else {
                b'G'
            };
            seq.push(b);
        }
        seq
    }

    #[test]
    fn canonical_tnf_is_reverse_complement_invariant() {
        let ct = build_canon_table();
        let mut rng = Rng::from_seed(77);
        let seq = synth_genome_seq(0.62, 4000, &mut rng);
        let rc = revcomp(&seq);
        let f_fwd = compute_clr_tnf(&seq, &ct);
        let f_rc = compute_clr_tnf(&rc, &ct);
        for k in 0..features::TNF_DIM {
            assert!(
                (f_fwd[k] - f_rc[k]).abs() < 1e-6,
                "TNF mismatch at {}: {} vs {}",
                k,
                f_fwd[k],
                f_rc[k]
            );
        }
    }

    #[test]
    fn end_to_end_synthetic_three_genomes_and_determinism() {
        let mut rng = Rng::from_seed(2026);
        let specs = [
            (0.32f32, [40.0f32, 2.0, 5.0]),
            (0.55f32, [3.0f32, 55.0, 8.0]),
            (0.70f32, [4.0f32, 4.0, 60.0]),
        ];

        let mut contigs = Vec::new();
        let mut truth = Vec::new();
        let mut dmap: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        let mut mmap: HashMap<String, Vec<String>> = HashMap::new();

        for (g_idx, &(gc, base_d)) in specs.iter().enumerate() {
            for c in 0..16 {
                let name = format!("g{}_c{}", g_idx, c);
                let seq = synth_genome_seq(gc, 4000, &mut rng);
                let mut d_vec = Vec::with_capacity(3);
                let mut v_vec = Vec::with_capacity(3);
                for &bd in &base_d {
                    let jitter = bd * (1.0 + 0.08 * rng.next_normal_f32());
                    d_vec.push(jitter.max(0.1));
                    v_vec.push(bd * 1.5);
                }
                dmap.insert(name.clone(), (d_vec, v_vec));
                // Assign 10 distinct markers across contigs 0..10 of each genome.
                if c < 10 {
                    mmap.insert(name.clone(), vec![format!("PF{:05}", c)]);
                }
                contigs.push(Contig { name, seq });
                truth.push(g_idx);
            }
        }

        let depths = DepthTable {
            n_samples: 3,
            has_var: true,
            map: dmap,
        };

        let run_once = |threads: usize| -> (f32, Vec<f32>, Vec<Option<usize>>) {
            let ds = build_from_fasta(&contigs, Some(&depths), 4, 42, threads);
            let midx = MarkerIndex::from_map(&ds.names, &mmap);
            let cfg = TrainConfig {
                epochs: 12,
                batch_size: 16,
                temperature: 0.22,
                lr: 1.5e-3,
                weight_decay: 1e-4,
                seed: 42,
                threads,
            };
            let (enc, final_loss) = train_contrastive_encoder(&ds, &midx, &cfg);
            let emb = enc.encode_all(&ds, threads);
            let (g, _) = build_knn_graph(&ds, &emb, 12, &midx, 42, threads);
            let cl = cluster_with_resolution_selection(
                &g,
                &ds.lengths,
                &emb,
                &midx,
                &[1.0, 2.5, 5.0],
                30_000,
                42,
                threads,
            );
            (final_loss, emb, cl.assignments)
        };

        let (l1, e1, a1) = run_once(1);
        let (l2, e2, a2) = run_once(2);
        let (l4, e4, a4) = run_once(4);
        let (l8, e8, a8) = run_once(8);
        assert_eq!(l1.to_bits(), l2.to_bits(), "final_loss must match between -t 1 and -t 2");
        assert_eq!(l1.to_bits(), l4.to_bits(), "final_loss must match between -t 1 and -t 4");
        assert_eq!(l1.to_bits(), l8.to_bits(), "final_loss must match between -t 1 and -t 8");
        assert_eq!(e1, e2, "Embeddings must be bit-for-bit identical between -t 1 and -t 2");
        assert_eq!(e1, e4, "Embeddings must be bit-for-bit identical between -t 1 and -t 4");
        assert_eq!(e1, e8, "Embeddings must be bit-for-bit identical between -t 1 and -t 8");
        assert_eq!(a1, a2, "Assignments must be bit-for-bit identical between -t 1 and -t 2");
        assert_eq!(a1, a4, "Assignments must be bit-for-bit identical between -t 1 and -t 4");
        assert_eq!(a1, a8, "Assignments must be bit-for-bit identical between -t 1 and -t 8");

        // Verify all 3 synthetic genomes are cleanly recovered with >=95% purity.
        let mut bin_counts: HashMap<usize, [usize; 3]> = HashMap::new();
        for (i, b_opt) in a1.iter().enumerate() {
            if let Some(b) = b_opt {
                bin_counts.entry(*b).or_insert([0; 3])[truth[i]] += 1;
            }
        }
        assert_eq!(
            bin_counts.len(),
            3,
            "Expected 3 bins for 3 synthetic genomes, got {:?}",
            bin_counts
        );
        let mut correct = 0usize;
        let mut total = 0usize;
        for counts in bin_counts.values() {
            let mx = *counts.iter().max().unwrap();
            let sm: usize = counts.iter().sum();
            correct += mx;
            total += sm;
        }
        let purity = (correct as f64) / (total.max(1) as f64);
        assert!(purity >= 0.95, "Expected purity >= 0.95, got {:.3}", purity);
    }

    #[test]
    fn unsupervised_resolution_selection_recovers_genomes_without_markers() {
        let mut rng = Rng::from_seed(3031);
        let specs = [
            (0.32f32, [40.0f32, 2.0, 5.0]),
            (0.55f32, [3.0f32, 55.0, 8.0]),
            (0.70f32, [4.0f32, 4.0, 60.0]),
        ];

        // Three separable ~500 kb genomes without markers, tested across default resolution grid.
        let mut contigs = Vec::new();
        let mut truth = Vec::new();
        let mut dmap: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        for (g_idx, &(gc, base_d)) in specs.iter().enumerate() {
            for c in 0..25 {
                let name = format!("ug{}_c{}", g_idx, c);
                let seq = synth_genome_seq(gc, 20_000, &mut rng);
                let mut d_vec = Vec::with_capacity(3);
                let mut v_vec = Vec::with_capacity(3);
                for &bd in &base_d {
                    let jitter = bd * (1.0 + 0.08 * rng.next_normal_f32());
                    d_vec.push(jitter.max(0.1));
                    v_vec.push(bd * 1.5);
                }
                dmap.insert(name.clone(), (d_vec, v_vec));
                contigs.push(Contig { name, seq });
                truth.push(g_idx);
            }
        }
        let depths = DepthTable {
            n_samples: 3,
            has_var: true,
            map: dmap,
        };
        let run_unsup = |threads: usize| {
            let ds = build_from_fasta(&contigs, Some(&depths), 4, 42, threads);
            let empty_markers = MarkerIndex::empty(ds.n_contigs);
            let cfg = TrainConfig {
                epochs: 8,
                batch_size: 128,
                temperature: 0.22,
                lr: 1.5e-3,
                weight_decay: 1e-4,
                seed: 42,
                threads,
            };
            let (enc, final_loss) = train_contrastive_encoder(&ds, &empty_markers, &cfg);
            let emb = enc.encode_all(&ds, threads);
            let (g, _) = build_knn_graph(&ds, &emb, 30, &empty_markers, 42, threads);
            let cl = cluster_with_resolution_selection(
                &g,
                &ds.lengths,
                &emb,
                &empty_markers,
                &[1.0, 2.5, 5.0, 10.0, 20.0, 40.0],
                200_000,
                42,
                threads,
            );
            (final_loss, emb, cl)
        };

        let (loss1, emb1, cl) = run_unsup(1);
        let (loss4, emb4, cl4) = run_unsup(4);
        assert_eq!(
            loss1.to_bits(),
            loss4.to_bits(),
            "Unsupervised final_loss must match between -t 1 and -t 4"
        );
        assert_eq!(
            emb1, emb4,
            "Unsupervised embeddings must be bit-exact between -t 1 and -t 4"
        );
        assert_eq!(
            cl.assignments, cl4.assignments,
            "Unsupervised assignments must be bit-exact between -t 1 and -t 4"
        );
        assert_eq!(cl.n_bins, 3, "expected 3 non-empty bins without markers, got {:?}", cl.resolution_scores);
        let best_score = cl
            .resolution_scores
            .iter()
            .map(|x| x.2)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(best_score > 0.0, "clean 0.5 Mb genomes should score positive, got {}", best_score);
        let mut bin_counts: HashMap<usize, [usize; 3]> = HashMap::new();
        for (i, b_opt) in cl.assignments.iter().enumerate() {
            if let Some(b) = b_opt {
                bin_counts.entry(*b).or_insert([0; 3])[truth[i]] += 1;
            }
        }
        let mut correct = 0usize;
        let mut total = 0usize;
        for counts in bin_counts.values() {
            correct += *counts.iter().max().unwrap();
            total += counts.iter().sum::<usize>();
        }
        assert!(total >= 70, "expected most contigs binned, got {}", total);
        assert!((correct as f64) / (total as f64) >= 0.95);
    }

    #[test]
    fn unsupervised_small_genomes_never_pick_empty_partition() {
        let mut rng = Rng::from_seed(4041);
        let specs = [
            (0.32f32, [45.0f32, 2.0, 4.0]),
            (0.55f32, [3.0f32, 50.0, 5.0]),
            (0.70f32, [4.0f32, 3.0, 55.0]),
        ];

        // Three compact 300 kb genomes (15 x 20 kb each) without markers.
        // Resolution selection must keep non-empty bins across the default grid rather than
        // choosing an empty high-resolution partition.
        let mut contigs = Vec::new();
        let mut truth = Vec::new();
        let mut dmap: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        for (g_idx, &(gc, base_d)) in specs.iter().enumerate() {
            for c in 0..15 {
                let name = format!("sg{}_c{}", g_idx, c);
                let seq = synth_genome_seq(gc, 20_000, &mut rng);
                let mut d_vec = Vec::with_capacity(3);
                let mut v_vec = Vec::with_capacity(3);
                for &bd in &base_d {
                    let jitter = bd * (1.0 + 0.08 * rng.next_normal_f32());
                    d_vec.push(jitter.max(0.1));
                    v_vec.push(bd * 1.5);
                }
                dmap.insert(name.clone(), (d_vec, v_vec));
                contigs.push(Contig { name, seq });
                truth.push(g_idx);
            }
        }
        let depths = DepthTable {
            n_samples: 3,
            has_var: true,
            map: dmap,
        };
        let ds = build_from_fasta(&contigs, Some(&depths), 4, 42, 2);
        let empty_markers = MarkerIndex::empty(ds.n_contigs);
        let cfg = TrainConfig {
            epochs: 8,
            batch_size: 64,
            temperature: 0.22,
            lr: 1.5e-3,
            weight_decay: 1e-4,
            seed: 42,
            threads: 2,
        };
        let (enc, _) = train_contrastive_encoder(&ds, &empty_markers, &cfg);
        let emb = enc.encode_all(&ds, 2);
        let (g, _) = build_knn_graph(&ds, &emb, 15, &empty_markers, 42, 2);
        let cl = cluster_with_resolution_selection(
            &g,
            &ds.lengths,
            &emb,
            &empty_markers,
            &[1.0, 2.5, 5.0, 10.0, 20.0, 40.0],
            200_000,
            42,
            2,
        );
        assert_eq!(
            cl.n_bins, 3,
            "small 300 kb genomes without markers must recover 3 bins, got {:?}",
            cl.resolution_scores
        );
        let mut bin_counts: HashMap<usize, [usize; 3]> = HashMap::new();
        for (i, b_opt) in cl.assignments.iter().enumerate() {
            if let Some(b) = b_opt {
                bin_counts.entry(*b).or_insert([0; 3])[truth[i]] += 1;
            }
        }
        let mut correct = 0usize;
        let mut total = 0usize;
        for counts in bin_counts.values() {
            correct += *counts.iter().max().unwrap();
            total += counts.iter().sum::<usize>();
        }
        assert!(total >= 40, "expected >=40/45 contigs binned, got {}", total);
        assert!((correct as f64) / (total as f64) >= 0.95);
    }

    #[test]
    fn hmmer_tblout_and_json_marker_parsing() {
        let dir = env::temp_dir().join("comebin_rs_test_markers");
        let _ = std::fs::create_dir_all(&dir);

        let tbl_path = dir.join("test.tbl");
        std::fs::write(
            &tbl_path,
            "# header\n\
             NODE_1_1 - Ribosomal_L2 PF00181.18 1.2e-30 110.0 0.5 1.2e-30 110.0 0.5 1 1 0 0 1 1 1 1 desc\n\
             NODE_1_2 - Ribosomal_S3 PF00189.20 5.0e-20  90.0 0.2 5.0e-20  90.0 0.2 1 1 0 0 1 1 1 1 desc\n\
             NODE_2_7 - Weak_Hit     PF00999.1  1.5e-2   15.0 0.1 1.5e-2   15.0 0.1 1 1 0 0 1 1 1 1 desc\n",
        )
        .unwrap();

        let known: HashSet<String> = ["NODE_1".to_string(), "NODE_2".to_string()]
            .into_iter()
            .collect();
        let m = read_markers(&tbl_path, &known).unwrap();
        assert_eq!(m.get("NODE_1").unwrap(), &vec!["PF00181", "PF00189"]);
        assert!(!m.contains_key("NODE_2"), "Weak E-value > 1e-5 must be filtered");

        let json_path = dir.join("test.json");
        std::fs::write(&json_path, r#"{"NODE_1": ["PF00181", "PF00181", "PF00203"]}"#).unwrap();
        let mj = read_markers(&json_path, &known).unwrap();
        assert_eq!(mj.get("NODE_1").unwrap(), &vec!["PF00181", "PF00203"]);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn rejects_nonfinite_cli_and_nonfinite_training_loss() {
        for bad_temp in ["NaN", "inf", "-inf", "0", "-0.1"] {
            let argv = vec![
                "--features".to_string(),
                "dummy.tsv".to_string(),
                "-o".to_string(),
                "out.tsv".to_string(),
                "--temperature".to_string(),
                bad_temp.to_string(),
            ];
            let err = parse_args_from(&argv).err().expect("bad temperature must fail");
            assert!(err.contains("--temperature"), "unexpected error: {}", err);
        }

        for bad_res in ["NaN", "1.0,inf", "1.0,-2.0"] {
            let argv = vec![
                "--features".to_string(),
                "dummy.tsv".to_string(),
                "-o".to_string(),
                "out.tsv".to_string(),
                "--resolutions".to_string(),
                bad_res.to_string(),
            ];
            let err = parse_args_from(&argv).err().expect("bad resolution must fail");
            assert!(err.contains("--resolutions"), "unexpected error: {}", err);
        }

        // Direct run() with non-finite temperature must fail before replacing sentinel output.
        let dir = env::temp_dir().join(format!("comebin_nonfinite_test_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let feat_path = dir.join("feat.tsv");
        let mut feat_txt = String::from("contig\tlength\td_0");
        for k in 0..136 {
            feat_txt.push_str(&format!("\ttnf_{}", k));
        }
        feat_txt.push('\n');
        for i in 0..8 {
            feat_txt.push_str(&format!("r{}\t2300\t{}", i, i + 1));
            for k in 0..136 {
                let v = match (i + k) % 3 {
                    0 => -1.0,
                    1 => 0.0,
                    _ => 1.0,
                };
                feat_txt.push_str(&format!("\t{}", v));
            }
            feat_txt.push('\n');
        }
        std::fs::write(&feat_path, &feat_txt).unwrap();

        let out_path = dir.join("sentinel.tsv");
        std::fs::write(&out_path, "SENTINEL\tKEEP\n").unwrap();

        let mut bad_args = CliArgs::default();
        bad_args.features = Some(feat_path.clone());
        bad_args.out = Some(out_path.clone());
        bad_args.min_len = 1;
        bad_args.min_bin_bp = 1;
        bad_args.epochs = Some(1);
        bad_args.threads = 1;
        bad_args.temperature = f32::NAN;
        let err = run(bad_args).expect_err("NaN loss must fail");
        assert!(err.contains("non-finite"), "unexpected error: {}", err);
        assert_eq!(
            std::fs::read_to_string(&out_path).unwrap(),
            "SENTINEL\tKEEP\n",
            "existing output must not be replaced on non-finite loss"
        );

        // Non-finite feature cell must also be rejected explicitly.
        let bad_feat_path = dir.join("bad_feat.tsv");
        std::fs::write(&bad_feat_path, feat_txt.replacen("\t1\t", "\tNaN\t", 1)).unwrap();
        let err = read_features_tsv(&bad_feat_path, 1)
            .err()
            .expect("NaN feature cell must fail");
        assert!(err.contains("non-finite"), "unexpected error: {}", err);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hmmer_paralog_filtering_keeps_best_hit_per_protein_and_drops_weak_tails() {
        let dir = env::temp_dir().join(format!("comebin_paralog_test_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let tbl_path = dir.join("paralogs.tbl");
        // Protein NODE_1_1 hits BA00004 strongly (900) and BA00005 weakly (80);
        // NODE_2_1 hits BA00004 as a weak paralog tail (150 < 0.30 * 900).
        std::fs::write(
            &tbl_path,
            "NODE_1_1 - BA00004 - 1e-250 900.0 0.0 1e-250 900.0 0.0 1 1 0 0 1 1 1 1 desc\n\
             NODE_1_1 - BA00005 - 1e-20   80.0 0.0 1e-20   80.0 0.0 1 1 0 0 1 1 1 1 desc\n\
             NODE_2_1 - BA00004 - 1e-40  150.0 0.0 1e-40  150.0 0.0 1 1 0 0 1 1 1 1 desc\n\
             NODE_2_2 - BA00005 - 1e-180 620.0 0.0 1e-180 620.0 0.0 1 1 0 0 1 1 1 1 desc\n",
        )
        .unwrap();

        let known: HashSet<String> = ["NODE_1".to_string(), "NODE_2".to_string()]
            .into_iter()
            .collect();
        let m = read_markers(&tbl_path, &known).unwrap();
        assert_eq!(m.get("NODE_1").unwrap(), &vec!["BA00004"]);
        assert_eq!(m.get("NODE_2").unwrap(), &vec!["BA00005"]);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
