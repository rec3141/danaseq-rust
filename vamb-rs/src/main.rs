//! vamb-rs: Zero-dependency pure-Rust Variational Autoencoder and iterative
//! medoid density metagenomic binner.

mod cluster;
mod features;
mod io;
mod pool;
mod rng;
mod simd;
mod tnf;
mod vae;

use cluster::{cluster_medoid_density, split_clusters_with_markers, ClusterConfig};
use features::{build_features_from_fasta, build_features_from_precomputed};
use io::{
    read_abundance_tsv, read_depths_jgi, read_fasta, read_features_tsv, read_markers,
    write_bin_fastas, write_contig2bin,
};
use vae::{encode_linear_whitened, train_and_encode_vae, EncoderKind, VaeConfig};

use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

struct CliConfig {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    abundance: Option<PathBuf>,
    features: Option<PathBuf>,
    markers: Option<PathBuf>,
    out: PathBuf,
    bins_dir: Option<PathBuf>,
    bin_prefix: String,
    min_len: usize,
    min_bin_bp: usize,
    threads: usize,
    seed: u64,
    encoder: EncoderKind,
    hidden_dim: usize,
    hidden_layers: usize,
    latent_dim: usize,
    epochs: usize,
    batch_size: usize,
    lr: f32,
    alpha: Option<f32>,
    medoid_radius: f32,
    max_radius: f32,
}

fn print_usage() {
    eprintln!(
        "vamb-rs 0.2.0 — Pure-Rust Variational Autoencoder & Medoid Density Metagenomic Binner\n\n\
         USAGE:\n\
         \tvamb-rs --fasta assembly.fa --depths jgi_depths.txt -o out.tsv [OPTIONS]\n\
         \tvamb-rs --fasta assembly.fa --abundance abundance.tsv -o out.tsv [OPTIONS]\n\
         \tvamb-rs --features features.tsv -o out.tsv [OPTIONS]\n\n\
         OPTIONS:\n\
         \t--fasta <PATH>          Input assembly FASTA\n\
         \t--depths <PATH>         MetaBAT2 JGI depth table (or contig\\tdepth TSV)\n\
         \t--abundance <PATH>      VAMB abundance TSV (contigname\\ts1\\ts2...)\n\
         \t--features <PATH>       Precomputed 136-TNF + depth features TSV\n\
         \t--markers <PATH>        Optional SCG markers (.json or contig\\tmarker TSV)\n\
         \t-m, --min-len <INT>     Minimum contig length in bp (default: 2000)\n\
         \t--minfasta <INT>        Minimum total bin size in bp (default: 200000)\n\
         \t--min-bin-bp <INT>      Alias for --minfasta\n\
         \t--threads <INT>         Worker threads (default: 4)\n\
         \t--seed <INT>            Deterministic RNG seed (default: 42)\n\
         \t-o, --out <PATH>        Output DAS_Tool contig\\tbin TSV (required)\n\
         \t--bins-dir <DIR>        Optional directory to emit <prefix>_NNN.fa FASTAs\n\
         \t--bin-prefix <STR>      Bin ID prefix (default: vamb_rs)\n\
         \t--encoder <vae|linear>  Latent encoder type (default: vae)\n\
         \t--hidden-dim <INT>      VAE hidden layer width (default: 256)\n\
         \t--hidden-layers <INT>   VAE hidden layers per side (default: 2)\n\
         \t--latent-dim <INT>      Latent dimension (default: 32)\n\
         \t--epochs <INT>          VAE training epochs (default: 60)\n\
         \t--batch-size <INT>      VAE base mini-batch size (default: 256)\n\
         \t--lr <FLOAT>            VAE Adam learning rate (default: 0.001)\n\
         \t--alpha <FLOAT>         TNF weight override (default: 0.15 multi, 0.50 single)\n\
         \t--medoid-radius <FLOAT> Medoid KDE wandering radius in 0.5*(1-cos) (default: 0.05)\n\
         \t--max-radius <FLOAT>    Max cluster radius in 0.5*(1-cos) (default: 0.30)\n\
         \t-V, --version           Print version\n\
         \t-h, --help              Print this help message"
    );
}

fn parse_args() -> Result<CliConfig, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.iter().any(|a| a == "-V" || a == "--version") {
        println!("vamb-rs 0.2.0");
        process::exit(0);
    }
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }
    parse_args_from(&args)
}

fn parse_args_from(args: &[String]) -> Result<CliConfig, String> {

    let mut cfg = CliConfig {
        fasta: None,
        depths: None,
        abundance: None,
        features: None,
        markers: None,
        out: PathBuf::new(),
        bins_dir: None,
        bin_prefix: "vamb_rs".to_string(),
        min_len: 2000,
        min_bin_bp: 200_000,
        threads: 4,
        seed: 42,
        encoder: EncoderKind::Vae,
        hidden_dim: 256,
        hidden_layers: 2,
        latent_dim: 32,
        epochs: 60,
        batch_size: 256,
        lr: 1e-3,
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
            "--markers" => cfg.markers = Some(PathBuf::from(next_val(&mut i, flag)?)),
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
            "--threads" | "-t" => {
                cfg.threads = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--seed" => {
                cfg.seed = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--encoder" => {
                let v = next_val(&mut i, flag)?;
                cfg.encoder = match v.to_ascii_lowercase().as_str() {
                    "vae" => EncoderKind::Vae,
                    "linear" | "pca" | "whitened" => EncoderKind::Linear,
                    _ => return Err(format!("Unknown --encoder '{}': expected vae or linear", v)),
                };
            }
            "--hidden-dim" => {
                cfg.hidden_dim = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--hidden-layers" => {
                cfg.hidden_layers = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--latent-dim" => {
                cfg.latent_dim = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--epochs" => {
                cfg.epochs = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--batch-size" => {
                cfg.batch_size = next_val(&mut i, flag)?
                    .parse()
                    .map_err(|_| format!("Invalid integer for {}", flag))?;
            }
            "--lr" => {
                let raw = next_val(&mut i, flag)?;
                cfg.lr = raw
                    .parse()
                    .map_err(|_| format!("Invalid float for {}: '{}'", flag, raw))?;
                if !cfg.lr.is_finite() || cfg.lr <= 0.0 {
                    return Err(format!("{} must be a finite number > 0, got '{}'", flag, raw));
                }
            }
            "--alpha" => {
                let raw = next_val(&mut i, flag)?;
                let a: f32 = raw
                    .parse()
                    .map_err(|_| format!("Invalid float for {}: '{}'", flag, raw))?;
                if !a.is_finite() || !(0.0..=1.0).contains(&a) {
                    return Err(format!(
                        "{} must be a finite number in [0.0, 1.0], got '{}'",
                        flag, raw
                    ));
                }
                cfg.alpha = Some(a);
            }
            "--medoid-radius" => {
                let raw = next_val(&mut i, flag)?;
                cfg.medoid_radius = raw
                    .parse()
                    .map_err(|_| format!("Invalid float for {}: '{}'", flag, raw))?;
                if !cfg.medoid_radius.is_finite() || cfg.medoid_radius <= 0.0 {
                    return Err(format!("{} must be a finite number > 0, got '{}'", flag, raw));
                }
            }
            "--max-radius" => {
                let raw = next_val(&mut i, flag)?;
                cfg.max_radius = raw
                    .parse()
                    .map_err(|_| format!("Invalid float for {}: '{}'", flag, raw))?;
                if !cfg.max_radius.is_finite() || cfg.max_radius <= 0.0 {
                    return Err(format!("{} must be a finite number > 0, got '{}'", flag, raw));
                }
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
    if cfg.fasta.is_some() && cfg.depths.is_none() && cfg.abundance.is_none() && cfg.features.is_none() {
        return Err("When using --fasta, provide --depths or --abundance".to_string());
    }
    if cfg.bins_dir.is_some() && cfg.fasta.is_none() {
        return Err("--bins-dir requires --fasta so bin sequences can be written".to_string());
    }
    Ok(cfg)
}

fn run(cfg: CliConfig) -> Result<(), String> {
    if cfg.bins_dir.is_some() && cfg.fasta.is_none() {
        return Err("--bins-dir requires --fasta so bin sequences can be written".to_string());
    }
    if !cfg.lr.is_finite() || cfg.lr <= 0.0 {
        return Err(format!("--lr must be a finite number > 0, got {}", cfg.lr));
    }
    if let Some(a) = cfg.alpha {
        if !a.is_finite() || !(0.0..=1.0).contains(&a) {
            return Err(format!("--alpha must be a finite number in [0.0, 1.0], got {}", a));
        }
    }
    let t_total = Instant::now();

    // Stage 1: Load inputs & build 103-dim canonical-TNF + normalized abundance features.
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
        build_features_from_fasta(&contigs, &depth_table, cfg.threads)?
    };
    let s1_sec = t1.elapsed().as_secs_f64();
    eprintln!(
        "[vamb-rs] Stage 1 features: {} contigs (>={} bp), {} sample(s), input_dim={} ({:.2}s)",
        dataset.n_contigs,
        cfg.min_len,
        dataset.n_samples,
        dataset.input_dim(),
        s1_sec
    );

    // Stage 2: Latent encoding (VAE or whitened linear projection).
    let t2 = Instant::now();
    let enc = match cfg.encoder {
        EncoderKind::Vae => {
            let vcfg = VaeConfig {
                hidden_dim: cfg.hidden_dim,
                hidden_layers: cfg.hidden_layers,
                latent_dim: cfg.latent_dim,
                epochs: cfg.epochs,
                batch_size: cfg.batch_size,
                lr: cfg.lr,
                dropout: 0.2,
                beta: 200.0,
                alpha_override: cfg.alpha,
                seed: cfg.seed,
                threads: cfg.threads,
            };
            train_and_encode_vae(&dataset, &vcfg)
        }
        EncoderKind::Linear => {
            encode_linear_whitened(&dataset, cfg.latent_dim, cfg.alpha, cfg.threads)
        }
    };
    let s2_sec = t2.elapsed().as_secs_f64();
    if !enc.final_loss.is_finite() {
        return Err(format!(
            "Encoder ({:?}) produced non-finite loss ({}); refusing to emit assignments",
            cfg.encoder, enc.final_loss
        ));
    }
    if enc.embeddings.iter().any(|v| !v.is_finite()) {
        return Err(format!(
            "Encoder ({:?}) produced non-finite embeddings; refusing to emit assignments",
            cfg.encoder
        ));
    }
    eprintln!(
        "[vamb-rs] Stage 2 encoder ({:?}): latent_dim={}, final_loss={:.4} ({:.2}s)",
        cfg.encoder, enc.latent_dim, enc.final_loss, s2_sec
    );

    // Stage 3: Iterative medoid density clustering (+ optional SCG marker split).
    let t3 = Instant::now();
    let ccfg = ClusterConfig {
        seed: cfg.seed.wrapping_add(101),
        threads: cfg.threads,
        medoid_radius: cfg.medoid_radius,
        max_wander_steps: 25,
        max_radius: cfg.max_radius,
        bin_width: 0.005,
    };
    let (mut clusters, mut stats) = cluster_medoid_density(
        &enc.embeddings,
        &dataset.lengths,
        dataset.n_contigs,
        enc.latent_dim,
        &ccfg,
    );

    if let Some(ref mpath) = cfg.markers {
        let markers = read_markers(mpath)?;
        let (split_clusters, n_splits) = split_clusters_with_markers(
            clusters,
            &enc.embeddings,
            enc.latent_dim,
            &dataset.names,
            &dataset.lengths,
            &markers,
            cfg.min_bin_bp,
        );
        clusters = split_clusters;
        stats.n_marker_splits = n_splits;
    }
    let s3_sec = t3.elapsed().as_secs_f64();
    eprintln!(
        "[vamb-rs] Stage 3 medoid clustering: {} raw clusters, {} medoid evals, {} marker splits ({:.2}s)",
        stats.n_raw_clusters, stats.n_medoid_evals, stats.n_marker_splits, s3_sec
    );

    // Filter clusters by --minfasta (min_bin_bp), sort largest-first, and assign bin IDs.
    let mut kept: Vec<(usize, Vec<usize>)> = clusters
        .into_iter()
        .filter_map(|mut members| {
            let bp: usize = members.iter().map(|&i| dataset.lengths[i]).sum();
            if bp >= cfg.min_bin_bp {
                members.sort_unstable();
                Some((bp, members))
            } else {
                None
            }
        })
        .collect();
    kept.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1[0].cmp(&b.1[0])));

    let mut assignments: Vec<(String, String)> = Vec::new();
    let mut total_binned_bp = 0usize;
    for (idx, (bp, members)) in kept.iter().enumerate() {
        let bin_id = format!("{}_{:03}", cfg.bin_prefix, idx + 1);
        total_binned_bp += *bp;
        for &cid in members {
            assignments.push((dataset.names[cid].clone(), bin_id.clone()));
        }
    }

    // Stage 4: Validate and stage bin FASTAs before publishing TSV so failures preserve existing outputs.
    if let Some(ref bdir) = cfg.bins_dir {
        let fasta_path = cfg.fasta.as_ref().ok_or_else(|| {
            "--bins-dir requires --fasta so bin sequences can be written".to_string()
        })?;
        let n_fa = write_bin_fastas(bdir, fasta_path, &assignments)?;
        eprintln!(
            "[vamb-rs] Wrote {} bin FASTA files to {}",
            n_fa,
            bdir.display()
        );
    }

    write_contig2bin(&cfg.out, &assignments)?;

    eprintln!(
        "[vamb-rs] Done: {} bins (>={} bp), {} contigs binned ({:.2} Mb), total {:.2}s",
        kept.len(),
        cfg.min_bin_bp,
        assignments.len(),
        (total_binned_bp as f64) / 1e6,
        t_total.elapsed().as_secs_f64()
    );

    Ok(())
}

fn main() {
    match parse_args().and_then(run) {
        Ok(()) => {}
        Err(e) => {
            eprintln!("error: {}", e);
            process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::cluster::{cluster_medoid_density, split_clusters_with_markers, ClusterConfig};
    use super::features::{normalize_abundances, FeatureDataset};
    use super::rng::Rng;
    use super::tnf::{
        build_canon4_lut, build_tnf_kernel_103, count_canon4_freqs, project_and_zscore_tnf,
        revcomp_kmer, N_CANON_4MERS, N_TNF_KERNEL,
    };
    use super::vae::{encode_linear_whitened, l2_normalize_rows, train_and_encode_vae, VaeConfig};
    use super::io::read_depths_jgi;
    use super::{parse_args_from, run};
    use std::collections::{HashMap, HashSet};
    use std::env;
    use std::path::PathBuf;
    use std::process;

    #[test]
    fn test_canonical_4mer_lut_and_revcomp() {
        let lut = build_canon4_lut();
        let mut uniq = HashSet::new();
        for code in 0..256usize {
            let rc = revcomp_kmer(code, 4);
            assert_eq!(lut[code], lut[rc], "4-mer and its revcomp must share canonical index");
            assert_eq!(revcomp_kmer(rc, 4), code);
            uniq.insert(lut[code]);
        }
        assert_eq!(uniq.len(), N_CANON_4MERS);
    }

    #[test]
    fn test_tnf_kernel_orthonormality_and_constraints() {
        let k = build_tnf_kernel_103();
        let lut4 = build_canon4_lut();
        assert_eq!(k.len(), N_TNF_KERNEL * N_CANON_4MERS);

        // Check rows are orthonormal in unweighted R^136: K * K^T = I_103.
        for r1 in 0..N_TNF_KERNEL {
            for r2 in 0..N_TNF_KERNEL {
                let mut dot = 0.0f64;
                for j in 0..N_CANON_4MERS {
                    dot += (k[r1 * N_CANON_4MERS + j] as f64) * (k[r2 * N_CANON_4MERS + j] as f64);
                }
                let expected = if r1 == r2 { 1.0 } else { 0.0 };
                assert!(
                    (dot - expected).abs() < 1e-4,
                    "Kernel rows ({}, {}) dot={} expected={}",
                    r1,
                    r2,
                    dot,
                    expected
                );
            }
            // Each basis row must be orthogonal to the all-ones sum constraint.
            let sum: f64 = (0..N_CANON_4MERS).map(|j| k[r1 * N_CANON_4MERS + j] as f64).sum();
            assert!(sum.abs() < 1e-4, "Row {} sum={} not orthogonal to 1", r1, sum);
        }

        // Check orthogonality to all 32 Eulerian 3-mer flow-balance constraints.
        let mut euler_count = 0usize;
        for t in 0..64usize {
            let rc_t = revcomp_kmer(t, 3);
            if t > rc_t {
                continue;
            }
            euler_count += 1;
            let mut c = [0.0f64; N_CANON_4MERS];
            for b in 0..4usize {
                let k_in = (b << 6) | t;
                let k_out = (t << 2) | b;
                let w_in = if k_in == revcomp_kmer(k_in, 4) { 1.0 } else { 0.5 };
                let w_out = if k_out == revcomp_kmer(k_out, 4) { 1.0 } else { 0.5 };
                c[lut4[k_in] as usize] += w_in;
                c[lut4[k_out] as usize] -= w_out;
            }
            for r in 0..N_TNF_KERNEL {
                let dot: f64 = (0..N_CANON_4MERS)
                    .map(|j| (k[r * N_CANON_4MERS + j] as f64) * c[j])
                    .sum();
                assert!(
                    dot.abs() < 1e-4,
                    "Row {} not orthogonal to Eulerian 3-mer constraint {}: dot={}",
                    r,
                    t,
                    dot
                );
            }
        }
        assert_eq!(euler_count, 32);

        // Verify lossless subspace projection on circular DNA sequences (where the
        // 33 constraints hold identically without boundary edge effects): any difference
        // between two circular-DNA canonical 4-mer frequency vectors is reconstructed
        // losslessly via K^T (K (p1 - p2)).
        let mut rng = Rng::seed_from_u64(9001);
        let bases = [b'A', b'C', b'G', b'T'];
        let mut make_circular_freqs = |gc_bias: f32| -> [f64; N_CANON_4MERS] {
            let len = 4096usize;
            let mut seq = Vec::with_capacity(len + 3);
            for _ in 0..len {
                let u = rng.next_f32();
                let b = if u < gc_bias * 0.5 {
                    bases[1]
                } else if u < gc_bias {
                    bases[2]
                } else if u < gc_bias + (1.0 - gc_bias) * 0.5 {
                    bases[0]
                } else {
                    bases[3]
                };
                seq.push(b);
            }
            // Wrap first 3 bases so every 3-mer has exact in-degree == out-degree.
            for idx in 0..3 {
                seq.push(seq[idx]);
            }
            let mut counts = [0u64; N_CANON_4MERS];
            for w in seq.windows(4) {
                let mut code = 0usize;
                for &b in w {
                    let v = match b {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        _ => 3,
                    };
                    code = (code << 2) | v;
                }
                counts[lut4[code] as usize] += 1;
            }
            let mut freqs = [0.0f64; N_CANON_4MERS];
            for j in 0..N_CANON_4MERS {
                freqs[j] = counts[j] as f64 / (len as f64);
            }
            freqs
        };

        let p1 = make_circular_freqs(0.35);
        let p2 = make_circular_freqs(0.65);
        let mut diff = [0.0f64; N_CANON_4MERS];
        for j in 0..N_CANON_4MERS {
            diff[j] = p1[j] - p2[j];
        }
        let mut proj = [0.0f64; N_TNF_KERNEL];
        for r in 0..N_TNF_KERNEL {
            proj[r] = (0..N_CANON_4MERS)
                .map(|j| (k[r * N_CANON_4MERS + j] as f64) * diff[j])
                .sum();
        }
        let mut recon = [0.0f64; N_CANON_4MERS];
        for r in 0..N_TNF_KERNEL {
            for j in 0..N_CANON_4MERS {
                recon[j] += (k[r * N_CANON_4MERS + j] as f64) * proj[r];
            }
        }
        let max_err = (0..N_CANON_4MERS)
            .map(|j| (recon[j] - diff[j]).abs())
            .fold(0.0f64, f64::max);
        assert!(
            max_err < 1e-5,
            "103-dim TNF projection must reconstruct circular-DNA differences losslessly: max_err={}",
            max_err
        );

        // Verify W = diag(1 if palindrome else 2) R^256 metric has strictly bounded
        // condition number (singular values in [1/sqrt(2), 1] up to scaling), confirming
        // the lossless bijection to VAMB's R^256-orthonormal kernel.
        let mut w_diag = [2.0f64; N_CANON_4MERS];
        let mut seen = [false; N_CANON_4MERS];
        for code in 0..256usize {
            let idx = lut4[code] as usize;
            if !seen[idx] {
                seen[idx] = true;
                if code == revcomp_kmer(code, 4) {
                    w_diag[idx] = 1.0;
                }
            }
        }
        let mut proj_norm2 = 0.0f64;
        let mut w_norm2 = 0.0f64;
        for j in 0..N_CANON_4MERS {
            w_norm2 += w_diag[j] * diff[j] * diff[j];
        }
        for &v in &proj {
            proj_norm2 += v * v;
        }
        let ratio = proj_norm2 / w_norm2;
        assert!(
            (0.5 - 1e-5..=1.0 + 1e-5).contains(&ratio),
            "Bijection metric ratio ||K*d||^2 / ||d||_W^2 must lie in [0.5, 1.0], got {}",
            ratio
        );
    }

    #[test]
    fn test_revcomp_sequence_invariance() {
        let lut = build_canon4_lut();
        let seq = b"ACGTACGTNNTTAGGCCTAAAGGGCCCTTTACGTAACCGGTTACGT";
        let rc: Vec<u8> = seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            })
            .collect();
        let mut f1 = [0.0f32; N_CANON_4MERS];
        let mut f2 = [0.0f32; N_CANON_4MERS];
        count_canon4_freqs(seq, &lut, &mut f1);
        count_canon4_freqs(&rc, &lut, &mut f2);
        let sum1: f32 = f1.iter().sum();
        assert!((sum1 - 1.0).abs() < 1e-5);
        for i in 0..N_CANON_4MERS {
            assert!((f1[i] - f2[i]).abs() < 1e-6, "Mismatch at canonical 4-mer {}", i);
        }
    }

    #[test]
    fn test_abundance_normalization_multi_and_single() {
        // Multi-sample: per-sample library-size normalization (col *= 1e6 / col_sum),
        // then row-L1 co-abundance + z-scored log10(total + 1).
        let raw_multi = vec![
            10.0, 30.0, 0.0, // col sums = [15, 35, 10]
            0.0, 0.0, 0.0, // all-zero -> uniform 1/3
            5.0, 5.0, 10.0,
        ];
        let (coab, log_tot) = normalize_abundances(&raw_multi, 3, 3);
        // Row 0 scaled: [10/15, 30/35, 0] * 1e6 = [2/3, 6/7, 0] * 1e6 -> [14/32, 18/32, 0]
        assert!((coab[0] - 14.0 / 32.0).abs() < 1e-6);
        assert!((coab[1] - 18.0 / 32.0).abs() < 1e-6);
        assert!((coab[2] - 0.0).abs() < 1e-6);
        // Row 1 all-zero -> uniform 1/3
        assert!((coab[3] - 1.0 / 3.0).abs() < 1e-6);
        // Row 2 scaled: [5/15, 5/35, 10/10] * 1e6 = [1/3, 1/7, 1] * 1e6 -> [7/31, 3/31, 21/31]
        assert!((coab[6] - 7.0 / 31.0).abs() < 1e-6);
        assert!((coab[7] - 3.0 / 31.0).abs() < 1e-6);
        assert!((coab[8] - 21.0 / 31.0).abs() < 1e-6);
        let mean_lt: f32 = log_tot.iter().sum::<f32>() / 3.0;
        assert!(mean_lt.abs() < 1e-5);

        // Library-size invariance: multiplying any sample column by 100x must not alter
        // normalized co-abundance profiles or z-scored log total depth.
        let raw_scaled = vec![
            10.0, 3000.0, 0.0,
            0.0, 0.0, 0.0,
            5.0, 500.0, 10.0,
        ];
        let (coab_s, log_tot_s) = normalize_abundances(&raw_scaled, 3, 3);
        for (a, b) in coab.iter().zip(coab_s.iter()) {
            assert!((a - b).abs() < 1e-6, "coab mismatch after 100x sample scaling: {} vs {}", a, b);
        }
        for (a, b) in log_tot.iter().zip(log_tot_s.iter()) {
            assert!((a - b).abs() < 1e-5, "log_tot mismatch after 100x sample scaling: {} vs {}", a, b);
        }

        // Single-sample: z-scored ln(depth + 0.1)
        let raw_single = vec![1.0, 10.0, 100.0, 0.0];
        let (ab_s, _) = normalize_abundances(&raw_single, 4, 1);
        let mean_s: f32 = ab_s.iter().sum::<f32>() / 4.0;
        let var_s: f32 = ab_s.iter().map(|&x| (x - mean_s).powi(2)).sum::<f32>() / 4.0;
        assert!(mean_s.abs() < 1e-5);
        assert!((var_s - 1.0).abs() < 1e-4);
    }

    #[test]
    fn test_synthetic_vae_and_medoid_clustering_recovery() {
        // Generate 3 distinct synthetic genomes (40 contigs each = 120 contigs, 6 samples).
        let mut rng = Rng::seed_from_u64(12345);
        let n_per = 40;
        let n_genomes = 3;
        let n = n_per * n_genomes;
        let s = 6;
        let kernel = build_tnf_kernel_103();

        let mut tnf_136 = vec![0.0f32; n * N_CANON_4MERS];
        let mut raw_depths = vec![0.0f32; n * s];
        let mut true_labels = vec![0usize; n];
        let mut names = Vec::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);

        // Genome-specific abundance profiles and TNF biases.
        let ab_profiles = [
            [40.0f32, 35.0, 2.0, 1.0, 0.5, 0.5],
            [1.0f32, 0.5, 50.0, 45.0, 1.0, 0.5],
            [0.5f32, 1.0, 0.5, 1.0, 60.0, 55.0],
        ];
        let mut tnf_centers = vec![[0.0f32; N_CANON_4MERS]; n_genomes];
        for g in 0..n_genomes {
            let mut sum = 0.0f32;
            for j in 0..N_CANON_4MERS {
                let v = (1.0 + 0.4 * rng.next_normal()).max(0.1);
                tnf_centers[g][j] = v;
                sum += v;
            }
            for j in 0..N_CANON_4MERS {
                tnf_centers[g][j] /= sum;
            }
        }

        for g in 0..n_genomes {
            for k in 0..n_per {
                let idx = g * n_per + k;
                true_labels[idx] = g;
                names.push(format!("ctg_{}_{}", g, k));
                lengths.push(10_000);

                let mut sum_t = 0.0f32;
                for j in 0..N_CANON_4MERS {
                    let v = (tnf_centers[g][j] * (1.0 + 0.05 * rng.next_normal())).max(1e-5);
                    tnf_136[idx * N_CANON_4MERS + j] = v;
                    sum_t += v;
                }
                for j in 0..N_CANON_4MERS {
                    tnf_136[idx * N_CANON_4MERS + j] /= sum_t;
                }
                for samp in 0..s {
                    raw_depths[idx * s + samp] =
                        (ab_profiles[g][samp] * (1.0 + 0.08 * rng.next_normal())).max(0.0);
                }
            }
        }

        let tnf = project_and_zscore_tnf(&tnf_136, n, false, &kernel, 2);
        let (abundance, log_total_depth) = normalize_abundances(&raw_depths, n, s);
        let ds = FeatureDataset {
            names,
            lengths,
            n_contigs: n,
            n_samples: s,
            tnf,
            abundance,
            log_total_depth,
            missing_depths: 0,
        };

        // Test both VAE and linear encoders recover the 3 clusters with >=95% purity.
        let vae_res = train_and_encode_vae(
            &ds,
            &VaeConfig {
                hidden_dim: 64,
                hidden_layers: 1,
                latent_dim: 16,
                epochs: 35,
                batch_size: 32,
                lr: 2e-3,
                dropout: 0.1,
                beta: 200.0,
                alpha_override: None,
                seed: 42,
                threads: 2,
            },
        );
        assert!(vae_res.final_loss.is_finite());

        let (clusters_vae, _) = cluster_medoid_density(
            &vae_res.embeddings,
            &ds.lengths,
            n,
            vae_res.latent_dim,
            &ClusterConfig {
                threads: 2,
                ..ClusterConfig::default()
            },
        );
        let pure_vae: usize = clusters_vae
            .iter()
            .filter(|c| c.len() >= 30)
            .map(|c| {
                let mut counts = [0usize; 3];
                for &i in c {
                    counts[true_labels[i]] += 1;
                }
                *counts.iter().max().unwrap()
            })
            .sum();
        assert!(
            pure_vae >= 114,
            "VAE + medoid clustering recovered only {}/120 pure contigs across {} clusters",
            pure_vae,
            clusters_vae.len()
        );

        let lin_res = encode_linear_whitened(&ds, 16, None, 2);
        let (clusters_lin, _) = cluster_medoid_density(
            &lin_res.embeddings,
            &ds.lengths,
            n,
            lin_res.latent_dim,
            &ClusterConfig {
                threads: 2,
                ..ClusterConfig::default()
            },
        );
        let pure_lin: usize = clusters_lin
            .iter()
            .filter(|c| c.len() >= 30)
            .map(|c| {
                let mut counts = [0usize; 3];
                for &i in c {
                    counts[true_labels[i]] += 1;
                }
                *counts.iter().max().unwrap()
            })
            .sum();
        assert!(
            pure_lin >= 110,
            "Linear + medoid clustering recovered only {}/120 pure contigs; cluster_sizes={:?}",
            pure_lin,
            clusters_lin.iter().map(|c| c.len()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn test_marker_split_separates_chimeric_cluster() {
        // Two well-separated sub-clusters merged into 1 chimeric cluster with duplicated SCGs.
        let dim = 8;
        let mut emb = vec![0.0f32; 24 * dim];
        let mut names = Vec::new();
        let mut lengths = Vec::new();
        let mut markers: HashMap<String, Vec<String>> = HashMap::new();
        for i in 0..24 {
            names.push(format!("c{}", i));
            lengths.push(25_000);
            if i < 12 {
                emb[i * dim] = 1.0;
                emb[i * dim + 1] = 0.05 * ((i as f32) - 6.0);
                markers.insert(format!("c{}", i), vec![format!("M{}", i)]);
            } else {
                emb[i * dim] = -1.0;
                emb[i * dim + 2] = 0.05 * (((i - 12) as f32) - 6.0);
                markers.insert(format!("c{}", i), vec![format!("M{}", i - 12)]);
            }
        }
        l2_normalize_rows(&mut emb, 24, dim);
        let merged = vec![(0..24).collect::<Vec<usize>>()];
        let (split, n_splits) =
            split_clusters_with_markers(merged, &emb, dim, &names, &lengths, &markers, 200_000);
        assert_eq!(n_splits, 1);
        assert_eq!(split.len(), 2);
        for p in &split {
            let lo = p.iter().filter(|&&i| i < 12).count();
            let hi = p.iter().filter(|&&i| i >= 12).count();
            assert!(lo == 12 && hi == 0 || hi == 12 && lo == 0);
        }
    }

    #[test]
    fn test_sgemm_avx2_exact_parity_vs_scalar() {
        use super::simd::{sgemm_f32, sgemm_scalar, SgemmInit};

        let mut rng = Rng::seed_from_u64(777);
        let shapes = [
            (24usize, 64usize, 32usize),
            (19, 124, 256),
            (67, 275, 124),
            (5, 17, 13),
            (13, 300, 29),
        ];

        for &(m, k, n) in &shapes {
            let a: Vec<f32> = (0..m * k).map(|_| rng.next_normal() * 0.2).collect();
            let b: Vec<f32> = (0..k * n).map(|_| rng.next_normal() * 0.2).collect();
            let bias: Vec<f32> = (0..n).map(|_| rng.next_normal() * 0.5).collect();
            let init_c: Vec<f32> = (0..m * n).map(|_| rng.next_normal() * 0.3).collect();

            // Mode 1: Zero
            let mut c_fast = vec![99.0f32; m * n];
            let mut c_ref = vec![99.0f32; m * n];
            sgemm_f32(&a, &b, &mut c_fast, m, k, n, SgemmInit::Zero);
            sgemm_scalar(&a, &b, &mut c_ref, m, k, n, SgemmInit::Zero);
            let max_err = c_fast
                .iter()
                .zip(&c_ref)
                .map(|(x, y)| (x - y).abs())
                .fold(0.0f32, f32::max);
            assert!(
                max_err < 1e-5,
                "SGEMM Zero parity failed for {}x{}x{}: max_err={}",
                m,
                k,
                n,
                max_err
            );

            // Mode 2: Bias
            sgemm_f32(&a, &b, &mut c_fast, m, k, n, SgemmInit::Bias(&bias));
            sgemm_scalar(&a, &b, &mut c_ref, m, k, n, SgemmInit::Bias(&bias));
            let max_err_b = c_fast
                .iter()
                .zip(&c_ref)
                .map(|(x, y)| (x - y).abs())
                .fold(0.0f32, f32::max);
            assert!(
                max_err_b < 1e-5,
                "SGEMM Bias parity failed for {}x{}x{}: max_err={}",
                m,
                k,
                n,
                max_err_b
            );

            // Mode 3: Accumulate
            c_fast.copy_from_slice(&init_c);
            c_ref.copy_from_slice(&init_c);
            sgemm_f32(&a, &b, &mut c_fast, m, k, n, SgemmInit::Accumulate);
            sgemm_scalar(&a, &b, &mut c_ref, m, k, n, SgemmInit::Accumulate);
            let max_err_a = c_fast
                .iter()
                .zip(&c_ref)
                .map(|(x, y)| (x - y).abs())
                .fold(0.0f32, f32::max);
            assert!(
                max_err_a < 1e-5,
                "SGEMM Accumulate parity failed for {}x{}x{}: max_err={}",
                m,
                k,
                n,
                max_err_a
            );
        }
    }

    #[test]
    fn test_cosine_dist_dim32_and_padded_avx2_parity() {
        use super::simd::{cosine_dist_batch, cosine_dist_batch_scalar};

        let mut rng = Rng::seed_from_u64(999);
        for &(n, stride) in &[(131usize, 32usize), (53, 16), (79, 40)] {
            let mut vecs: Vec<f32> = (0..n * stride).map(|_| rng.next_normal()).collect();
            l2_normalize_rows(&mut vecs, n, stride);
            let mut query: Vec<f32> = (0..stride).map(|_| rng.next_normal()).collect();
            let norm = query.iter().map(|&v| v * v).sum::<f32>().sqrt();
            for v in &mut query {
                *v /= norm;
            }

            let mut out_fast = vec![0.0f32; n];
            let mut out_ref = vec![0.0f32; n];
            cosine_dist_batch(&query, &vecs, stride, &mut out_fast);
            cosine_dist_batch_scalar(&query, &vecs, stride, &mut out_ref);

            let max_err = out_fast
                .iter()
                .zip(&out_ref)
                .map(|(x, y)| (x - y).abs())
                .fold(0.0f32, f32::max);
            assert!(
                max_err < 1e-6,
                "Cosine AVX2 parity failed for n={}, stride={}: max_err={}",
                n,
                stride,
                max_err
            );
        }
    }

    #[test]
    fn test_vae_loss_decreases_during_training() {
        let mut rng = Rng::seed_from_u64(31415);
        let n = 160;
        let s = 4;
        let kernel = build_tnf_kernel_103();
        let mut tnf_136 = vec![0.0f32; n * N_CANON_4MERS];
        let mut raw_depths = vec![0.0f32; n * s];
        let mut names = Vec::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);

        for i in 0..n {
            let g = i % 2;
            names.push(format!("c_{}", i));
            lengths.push(5000);
            let mut sum = 0.0f32;
            for j in 0..N_CANON_4MERS {
                let base = if (j + g) % 2 == 0 { 1.4 } else { 0.6 };
                let v = (base + 0.05 * rng.next_normal()).max(1e-4);
                tnf_136[i * N_CANON_4MERS + j] = v;
                sum += v;
            }
            for j in 0..N_CANON_4MERS {
                tnf_136[i * N_CANON_4MERS + j] /= sum;
            }
            for samp in 0..s {
                let base_d = if (samp / 2) == g { 30.0 } else { 1.0 };
                raw_depths[i * s + samp] = (base_d * (1.0 + 0.05 * rng.next_normal())).max(0.0);
            }
        }
        let tnf = project_and_zscore_tnf(&tnf_136, n, false, &kernel, 2);
        let (abundance, log_total_depth) = normalize_abundances(&raw_depths, n, s);
        let ds = FeatureDataset {
            names,
            lengths,
            n_contigs: n,
            n_samples: s,
            tnf,
            abundance,
            log_total_depth,
            missing_depths: 0,
        };

        let early = train_and_encode_vae(
            &ds,
            &VaeConfig {
                hidden_dim: 64,
                hidden_layers: 1,
                latent_dim: 16,
                epochs: 2,
                batch_size: 64,
                lr: 2e-3,
                dropout: 0.1,
                beta: 200.0,
                alpha_override: None,
                seed: 42,
                threads: 2,
            },
        );
        let trained = train_and_encode_vae(
            &ds,
            &VaeConfig {
                hidden_dim: 64,
                hidden_layers: 1,
                latent_dim: 16,
                epochs: 25,
                batch_size: 64,
                lr: 2e-3,
                dropout: 0.1,
                beta: 200.0,
                alpha_override: None,
                seed: 42,
                threads: 2,
            },
        );
        assert!(
            trained.final_loss < early.final_loss * 0.7,
            "Expected substantial VAE loss reduction: early={}, trained={}",
            early.final_loss,
            trained.final_loss
        );
    }

    #[test]
    fn test_determinism_and_thread_parity_1_vs_4_vs_8() {
        let mut rng = Rng::seed_from_u64(271828);
        // Use n = 600 (> 512) so clustering exercises both parallel AVX2 and shortlist paths.
        let n = 600;
        let s = 4;
        let kernel = build_tnf_kernel_103();
        let mut tnf_136 = vec![0.0f32; n * N_CANON_4MERS];
        let mut raw_depths = vec![0.0f32; n * s];
        let mut names = Vec::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);

        for i in 0..n {
            let g = i % 4;
            names.push(format!("ctg_{}", i));
            lengths.push(4000 + (i % 7) * 500);
            let mut sum = 0.0f32;
            for j in 0..N_CANON_4MERS {
                let base = if (j + g) % 4 == 0 { 1.8 } else { 0.8 };
                let v = (base + 0.05 * rng.next_normal()).max(1e-4);
                tnf_136[i * N_CANON_4MERS + j] = v;
                sum += v;
            }
            for j in 0..N_CANON_4MERS {
                tnf_136[i * N_CANON_4MERS + j] /= sum;
            }
            for samp in 0..s {
                let base_d = if samp == g { 40.0 } else { 1.0 };
                raw_depths[i * s + samp] = (base_d * (1.0 + 0.06 * rng.next_normal())).max(0.0);
            }
        }
        let tnf = project_and_zscore_tnf(&tnf_136, n, false, &kernel, 1);
        let tnf_t4 = project_and_zscore_tnf(&tnf_136, n, false, &kernel, 4);
        let tnf_t8 = project_and_zscore_tnf(&tnf_136, n, false, &kernel, 8);
        assert_eq!(tnf, tnf_t4);
        assert_eq!(tnf, tnf_t8);
        let (abundance, log_total_depth) = normalize_abundances(&raw_depths, n, s);
        let ds = FeatureDataset {
            names,
            lengths,
            n_contigs: n,
            n_samples: s,
            tnf,
            abundance,
            log_total_depth,
            missing_depths: 0,
        };

        let r1 = train_and_encode_vae(
            &ds,
            &VaeConfig {
                hidden_dim: 64,
                hidden_layers: 1,
                latent_dim: 32,
                epochs: 8,
                batch_size: 256,
                lr: 1e-3,
                dropout: 0.1,
                beta: 200.0,
                alpha_override: None,
                seed: 42,
                threads: 1,
            },
        );
        let r4 = train_and_encode_vae(
            &ds,
            &VaeConfig {
                hidden_dim: 64,
                hidden_layers: 1,
                latent_dim: 32,
                epochs: 8,
                batch_size: 256,
                lr: 1e-3,
                dropout: 0.1,
                beta: 200.0,
                alpha_override: None,
                seed: 42,
                threads: 4,
            },
        );
        let r8 = train_and_encode_vae(
            &ds,
            &VaeConfig {
                hidden_dim: 64,
                hidden_layers: 1,
                latent_dim: 32,
                epochs: 8,
                batch_size: 256,
                lr: 1e-3,
                dropout: 0.1,
                beta: 200.0,
                alpha_override: None,
                seed: 42,
                threads: 8,
            },
        );
        assert_eq!(r1.final_loss.to_bits(), r4.final_loss.to_bits());
        assert_eq!(r1.final_loss.to_bits(), r8.final_loss.to_bits());
        assert_eq!(r1.embeddings, r4.embeddings);
        assert_eq!(r1.embeddings, r8.embeddings);

        let (c1, s1) = cluster_medoid_density(
            &r1.embeddings,
            &ds.lengths,
            n,
            32,
            &ClusterConfig {
                threads: 1,
                ..ClusterConfig::default()
            },
        );
        let (c4, s4) = cluster_medoid_density(
            &r4.embeddings,
            &ds.lengths,
            n,
            32,
            &ClusterConfig {
                threads: 4,
                ..ClusterConfig::default()
            },
        );
        let (c8, s8) = cluster_medoid_density(
            &r8.embeddings,
            &ds.lengths,
            n,
            32,
            &ClusterConfig {
                threads: 8,
                ..ClusterConfig::default()
            },
        );
        assert_eq!(s1.n_raw_clusters, s4.n_raw_clusters);
        assert_eq!(s1.n_raw_clusters, s8.n_raw_clusters);
        assert_eq!(s1.n_medoid_evals, s4.n_medoid_evals);
        assert_eq!(s1.n_medoid_evals, s8.n_medoid_evals);
        assert_eq!(c1, c4);
        assert_eq!(c1, c8);
    }

    #[test]
    fn test_cosine_dist_vamb_half_scale_exact() {
        use super::simd::{cosine_dist_batch, cosine_dist_batch_scalar};

        // Verify VAMB [0, 1] cosine distance scale 0.5 * (1 - dot) across identical,
        // orthogonal, and antipodal unit vectors on both dim=32 and padded strides.
        for &stride in &[8usize, 16, 32] {
            let mut query = vec![0.0f32; stride];
            query[0] = 1.0;

            let mut vecs = vec![0.0f32; 3 * stride];
            vecs[0] = 1.0; // identical -> 0.5 * (1 - 1) = 0.0
            vecs[stride + 1] = 1.0; // orthogonal -> 0.5 * (1 - 0) = 0.5
            vecs[2 * stride] = -1.0; // antipodal -> 0.5 * (1 - (-1)) = 1.0

            let mut out_fast = vec![-1.0f32; 3];
            let mut out_scalar = vec![-1.0f32; 3];
            cosine_dist_batch(&query, &vecs, stride, &mut out_fast);
            cosine_dist_batch_scalar(&query, &vecs, stride, &mut out_scalar);

            let expected = [0.0f32, 0.5, 1.0];
            for k in 0..3 {
                assert!(
                    (out_fast[k] - expected[k]).abs() < 1e-6,
                    "fast cosine dist stride={} idx={}: got {}, expected {}",
                    stride,
                    k,
                    out_fast[k],
                    expected[k]
                );
                assert!(
                    (out_scalar[k] - expected[k]).abs() < 1e-6,
                    "scalar cosine dist stride={} idx={}: got {}, expected {}",
                    stride,
                    k,
                    out_scalar[k],
                    expected[k]
                );
            }
        }
    }

    #[test]
    fn test_missing_depth_rows_warn_and_zero_overlap_errors() {
        use super::features::build_features_from_fasta;
        use super::io::{ContigRecord, DepthTable};

        let contigs = vec![
            ContigRecord {
                name: "ctg_a".to_string(),
                seq: b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(),
            },
            ContigRecord {
                name: "ctg_b".to_string(),
                seq: b"TTAAGGCCGGCCAATTTTAAGGCCGGCCAATT".to_vec(),
            },
            ContigRecord {
                name: "ctg_c".to_string(),
                seq: b"CCCCGGGGAAAATTTTCCCCGGGGAAAATTTT".to_vec(),
            },
        ];

        // 0% overlap must return an error.
        let mut disjoint_map = HashMap::new();
        disjoint_map.insert("other_1".to_string(), vec![10.0, 20.0]);
        let disjoint = DepthTable {
            n_samples: 2,
            sample_names: vec!["s1".to_string(), "s2".to_string()],
            depths: disjoint_map,
        };
        let err = build_features_from_fasta(&contigs, &disjoint, 1);
        assert!(err.is_err(), "0% contig-ID overlap with depth table must error");

        // Partial overlap records missing_depths and succeeds with warning.
        let mut partial_map = HashMap::new();
        partial_map.insert("ctg_a".to_string(), vec![10.0, 20.0]);
        partial_map.insert("ctg_b".to_string(), vec![30.0, 5.0]);
        let partial = DepthTable {
            n_samples: 2,
            sample_names: vec!["s1".to_string(), "s2".to_string()],
            depths: partial_map,
        };
        let ds = build_features_from_fasta(&contigs, &partial, 1)
            .expect("partial overlap should succeed with warning");
        assert_eq!(ds.missing_depths, 1);
        // Missing contig ctg_c gets zero raw depths -> uniform [0.5, 0.5].
        assert!((ds.abundance[4] - 0.5).abs() < 1e-6);
        assert!((ds.abundance[5] - 0.5).abs() < 1e-6);
    }

    #[test]
    fn test_l2_normalize_rows_no_mean_centering_and_zero_row_unit_fallback() {
        use super::simd::cosine_dist_batch;

        // A single tight cluster away from the origin must remain tightly clustered
        // rather than shattering across the sphere by mean-centering.
        let mut mat = vec![
            10.0f32, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            10.0, -0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ];
        l2_normalize_rows(&mut mat, 3, 8);
        let mut dists = [0.0f32; 3];
        cosine_dist_batch(&mat[0..8], &mat, 8, &mut dists);
        assert!(dists[0] < 1e-6);
        assert!(
            dists[1] < 0.001,
            "Non-centered tight cluster should stay close: dist={}",
            dists[1]
        );
        // Zero row gets a valid unit vector with self-distance 0.0.
        let mut self_zero = [0.0f32; 1];
        cosine_dist_batch(&mat[16..24], &mat[16..24], 8, &mut self_zero);
        assert!(self_zero[0] < 1e-6);
    }

    #[test]
    fn test_transpose_and_elementwise_avx2_parity() {
        use super::simd::{
            leaky_relu_bwd_inplace_f32, leaky_relu_fwd_f32, sum_rows_add_f32, transpose_f32,
        };

        let mut rng = Rng::seed_from_u64(4242);
        for &(rows, cols) in &[(64usize, 124usize), (19, 37), (256, 256), (7, 9)] {
            let src: Vec<f32> = (0..rows * cols).map(|_| rng.next_normal()).collect();
            let mut dst = vec![0.0f32; rows * cols];
            transpose_f32(&src, rows, cols, &mut dst);
            for r in 0..rows {
                for c in 0..cols {
                    assert_eq!(
                        dst[c * rows + r],
                        src[r * cols + c],
                        "transpose mismatch at ({}, {}) for {}x{}",
                        r,
                        c,
                        rows,
                        cols
                    );
                }
            }

            let mut acc_fast = vec![0.5f32; cols];
            let mut acc_ref = vec![0.5f32; cols];
            sum_rows_add_f32(&src, rows, cols, &mut acc_fast);
            for r in 0..rows {
                for c in 0..cols {
                    acc_ref[c] += src[r * cols + c];
                }
            }
            let max_err = acc_fast
                .iter()
                .zip(&acc_ref)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0f32, f32::max);
            assert!(max_err < 1e-4, "sum_rows_add mismatch: {}", max_err);
        }

        let pre: Vec<f32> = (0..131).map(|_| rng.next_normal()).collect();
        let mut out = vec![0.0f32; 131];
        leaky_relu_fwd_f32(&pre, &mut out, 0.01);
        for i in 0..131 {
            let exp = if pre[i] > 0.0 { pre[i] } else { 0.01 * pre[i] };
            assert!((out[i] - exp).abs() < 1e-7);
        }
        let mut grad: Vec<f32> = (0..131).map(|_| rng.next_normal()).collect();
        let grad_orig = grad.clone();
        leaky_relu_bwd_inplace_f32(&pre, &mut grad, 0.01);
        for i in 0..131 {
            let exp = if pre[i] > 0.0 {
                grad_orig[i]
            } else {
                0.01 * grad_orig[i]
            };
            assert!((grad[i] - exp).abs() < 1e-7);
        }
    }

    fn tmp_dir(tag: &str) -> PathBuf {
        let dir = env::temp_dir().join(format!(
            "vamb_rs_test_{}_{}_{}",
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

    fn write_feat1(path: &std::path::Path) {
        let mut s = String::from("contig\tlength\td_0\tv_0");
        for k in 0..136 {
            s.push_str(&format!("\ttnf_{}", k));
        }
        s.push('\n');
        for i in 0..8 {
            s.push_str(&format!("r{}\t2300\t{}\t3", i, i + 1));
            for k in 0..136 {
                s.push_str(if k == i { "\t1" } else { "\t0" });
            }
            s.push('\n');
        }
        std::fs::write(path, s).unwrap();
    }

    #[test]
    fn test_depth_header_schema_three_field_plain_and_paired() {
        let dir = tmp_dir("depth_schema");

        // 3-field JGI summary: read totalAvgDepth only, never contigLen.
        let jgi3 = dir.join("jgi3.tsv");
        std::fs::write(&jgi3, "contigName\tcontigLen\ttotalAvgDepth\nr0\t3\t0\n").unwrap();
        let dt3 = read_depths_jgi(&jgi3).unwrap();
        assert_eq!(dt3.n_samples, 1);
        assert_eq!(dt3.depths["r0"], vec![0.0]);

        // Plain TSV starting with contigName: preserve all 3 columns A, B, C.
        let plain = dir.join("plain.tsv");
        std::fs::write(&plain, "contigName\tA\tB\tC\nr0\t5\t0\t0\n").unwrap();
        let dtp = read_depths_jgi(&plain).unwrap();
        assert_eq!(dtp.n_samples, 3);
        assert_eq!(dtp.depths["r0"], vec![5.0, 0.0, 0.0]);

        // Standard paired JGI table with -var columns.
        let paired = dir.join("paired.tsv");
        std::fs::write(
            &paired,
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\n\
             r0\t2300\t15.0\t10.0\t2.5\t20.0\t4.0\n",
        )
        .unwrap();
        let dtv = read_depths_jgi(&paired).unwrap();
        assert_eq!(dtv.n_samples, 2);
        assert_eq!(dtv.depths["r0"], vec![10.0, 20.0]);

        // Non-finite depth cell must fail explicitly.
        let bad = dir.join("bad.tsv");
        std::fs::write(&bad, "contigName\tA\nr0\tinf\n").unwrap();
        assert!(read_depths_jgi(&bad).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_nonfinite_cli_and_missing_fasta_for_bins_dir_preserve_sentinel() {
        let dir = tmp_dir("cli_and_sentinel");
        let feat = dir.join("feat1.tsv");
        write_feat1(&feat);
        let out_tsv = dir.join("sentinel.tsv");
        std::fs::write(&out_tsv, "SENTINEL\tKEEP\n").unwrap();

        // --alpha NaN / inf / out-of-range and --lr NaN / inf / <=0 must fail at CLI validation.
        for (flag, val) in [
            ("--alpha", "NaN"),
            ("--alpha", "inf"),
            ("--alpha", "1.5"),
            ("--alpha", "-0.1"),
            ("--lr", "NaN"),
            ("--lr", "inf"),
            ("--lr", "0"),
            ("--medoid-radius", "NaN"),
            ("--max-radius", "inf"),
        ] {
            let argv = vec![
                "--features".to_string(),
                feat.to_string_lossy().into_owned(),
                "-o".to_string(),
                out_tsv.to_string_lossy().into_owned(),
                flag.to_string(),
                val.to_string(),
            ];
            let err = parse_args_from(&argv)
                .err()
                .expect(&format!("{} {} must fail", flag, val));
            assert!(err.contains(flag), "unexpected error: {}", err);
        }

        // --out-bins-dir without --fasta must fail before touching sentinel output.
        let bins_dir = dir.join("bins");
        let argv = vec![
            "--features".to_string(),
            feat.to_string_lossy().into_owned(),
            "-o".to_string(),
            out_tsv.to_string_lossy().into_owned(),
            "--out-bins-dir".to_string(),
            bins_dir.to_string_lossy().into_owned(),
            "--min-bin-bp".to_string(),
            "1".to_string(),
            "--encoder".to_string(),
            "linear".to_string(),
        ];
        assert!(parse_args_from(&argv).is_err());
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");
        assert!(!bins_dir.exists());

        // Non-finite cell in features TSV must fail without replacing sentinel output.
        let bad_feat = dir.join("bad_feat.tsv");
        let txt = std::fs::read_to_string(&feat).unwrap();
        std::fs::write(&bad_feat, txt.replacen("r0\t2300\t1\t", "r0\t2300\tNaN\t", 1)).unwrap();
        let cfg = parse_args_from(&[
            "--features".to_string(),
            bad_feat.to_string_lossy().into_owned(),
            "-o".to_string(),
            out_tsv.to_string_lossy().into_owned(),
            "--min-bin-bp".to_string(),
            "1".to_string(),
            "--encoder".to_string(),
            "linear".to_string(),
        ])
        .unwrap();
        assert!(run(cfg).is_err());
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_companion_fasta_export_validation_and_sentinel_preservation() {
        let dir = tmp_dir("fasta_join");
        let feat = dir.join("feat1.tsv");
        write_feat1(&feat);
        let out_tsv = dir.join("out.tsv");
        let bins_dir = dir.join("bins");

        let run_case = |fa_body: &str| -> Result<(), String> {
            let fa = dir.join("asm.fa");
            std::fs::write(&fa, fa_body).unwrap();
            std::fs::write(&out_tsv, "SENTINEL\tKEEP\n").unwrap();
            let _ = std::fs::remove_dir_all(&bins_dir);
            let args = vec![
                "--features".to_string(),
                feat.to_string_lossy().into_owned(),
                "--fasta".to_string(),
                fa.to_string_lossy().into_owned(),
                "-o".to_string(),
                out_tsv.to_string_lossy().into_owned(),
                "--out-bins-dir".to_string(),
                bins_dir.to_string_lossy().into_owned(),
                "--min-bin-bp".to_string(),
                "1".to_string(),
                "--encoder".to_string(),
                "linear".to_string(),
                "-t".to_string(),
                "1".to_string(),
            ];
            let cfg = parse_args_from(&args)?;
            run(cfg)
        };

        // 1. No overlap: fails before touching sentinel TSV or creating bins_dir.
        let err = run_case(">unrelated\nACGT\n").expect_err("no-overlap FASTA must fail");
        assert!(err.contains("missing"), "unexpected error: {}", err);
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");
        assert!(!bins_dir.exists());

        // 2. One missing ID: fails before touching sentinel TSV.
        let mut one_missing = String::new();
        for i in 0..7 {
            one_missing.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        let err = run_case(&one_missing).expect_err("one-missing FASTA must fail");
        assert!(err.contains("missing"), "unexpected error: {}", err);
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        // 3. Duplicate ID: fails before touching sentinel TSV.
        let mut dup = String::from(">r0\nACGTACGT\n");
        for i in 0..8 {
            dup.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        let err = run_case(&dup).expect_err("duplicate-ID FASTA must fail");
        assert!(err.contains("Duplicate"), "unexpected error: {}", err);
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        // 4. Matching control: succeeds and writes exact FASTA files for every bin.
        let mut matching = String::new();
        for i in 0..8 {
            matching.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        run_case(&matching).expect("matching FASTA control must succeed");
        let tsv_lines = std::fs::read_to_string(&out_tsv).unwrap();
        assert_eq!(tsv_lines.lines().count(), 8);
        let mut total_fa_records = 0usize;
        for entry in std::fs::read_dir(&bins_dir).unwrap() {
            let txt = std::fs::read_to_string(entry.unwrap().path()).unwrap();
            assert!(!txt.is_empty());
            total_fa_records += txt.lines().filter(|l| l.starts_with('>')).count();
        }
        assert_eq!(total_fa_records, 8);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_split_clusters_with_markers_deterministic_on_tied_distances() {
        // Four 2D unit vectors (+x, -x, +y, -y), equal lengths, 5 markers shared by (0, 1)
        // and 5 disjoint markers shared by (2, 3). Both pairs have tied cosine distance 1.0.
        let embeddings: Vec<f32> = vec![1.0, 0.0, -1.0, 0.0, 0.0, 1.0, 0.0, -1.0];
        let names: Vec<String> = (0..4).map(|i| format!("c{}", i)).collect();
        let lengths: Vec<usize> = vec![50_000; 4];

        let mut markers: HashMap<String, Vec<String>> = HashMap::new();
        let m01: Vec<String> = (0..5).map(|k| format!("A{}", k)).collect();
        let m23: Vec<String> = (0..5).map(|k| format!("B{}", k)).collect();
        markers.insert("c0".to_string(), m01.clone());
        markers.insert("c1".to_string(), m01);
        markers.insert("c2".to_string(), m23.clone());
        markers.insert("c3".to_string(), m23);

        let expected: Vec<Vec<usize>> = vec![vec![0, 2, 3], vec![1]];
        for _ in 0..100 {
            let (mut parts, n_splits) = split_clusters_with_markers(
                vec![vec![0, 1, 2, 3]],
                &embeddings,
                2,
                &names,
                &lengths,
                &markers,
                1,
            );
            assert_eq!(n_splits, 1);
            for p in &mut parts {
                p.sort_unstable();
            }
            parts.sort();
            assert_eq!(
                parts, expected,
                "tied-distance marker split must be deterministic across repeated calls"
            );
        }
    }
}
