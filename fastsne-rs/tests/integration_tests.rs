use std::collections::HashMap;
use std::fs;
use std::io::Write;

use fastsne_rs::features::{
    append_depths, append_depths_with_stats, compute_windows, load_fasta_features, load_matrix_tsv,
    FastaConfig, KmerTable,
    Transform,
};
use fastsne_rs::knn::{build_knn, Metric};
use fastsne_rs::pca::{init_pca_2d, randomized_pca};
use fastsne_rs::rng::Rng;
use fastsne_rs::svg::write_scatter_svg;
use fastsne_rs::tsne::{
    barnes_hut_repulsive_forces, build_symmetric_p, calibrate_perplexity, exact_repulsive_forces,
    run_tsne, QuadTree, TsneConfig,
};
use fastsne_rs::umap::{fit_ab_params, run_umap, UmapConfig};

fn synthetic_4_clusters(n_per_cluster: usize, dims: usize, seed: u64) -> (Vec<f32>, Vec<usize>) {
    let mut rng = Rng::new(seed);
    let n = 4 * n_per_cluster;
    let mut data = vec![0.0f32; n * dims];
    let mut labels = Vec::with_capacity(n);

    // 4 well-separated cluster centers in high-dimensional space.
    let mut centers = vec![vec![0.0f64; dims]; 4];
    for c in 0..4 {
        for d in 0..dims {
            centers[c][d] = if d % 4 == c { 8.0 } else { 0.0 };
        }
    }

    for c in 0..4 {
        for _ in 0..n_per_cluster {
            let row_idx = labels.len();
            for d in 0..dims {
                data[row_idx * dims + d] = (centers[c][d] + rng.normal_f64() * 0.5) as f32;
            }
            labels.push(c);
        }
    }
    (data, labels)
}

fn knn_purity_2d(coords: &[[f64; 2]], labels: &[usize], k: usize) -> f64 {
    let n = coords.len();
    let mut total_match = 0usize;
    let mut dists = Vec::with_capacity(n - 1);
    for i in 0..n {
        dists.clear();
        for j in 0..n {
            if i == j {
                continue;
            }
            let dx = coords[i][0] - coords[j][0];
            let dy = coords[i][1] - coords[j][1];
            dists.push((dx * dx + dy * dy, j));
        }
        dists.sort_by(|a, b| a.0.total_cmp(&b.0));
        for &(_, nb) in dists.iter().take(k) {
            if labels[nb] == labels[i] {
                total_match += 1;
            }
        }
    }
    (total_match as f64) / ((n * k) as f64)
}

#[test]
fn test_barnes_hut_vs_exact_repulsive_forces() {
    let n = 250usize;
    let mut rng = Rng::new(12345);
    let mut y = Vec::with_capacity(n);
    for i in 0..n {
        let cx = if i % 2 == 0 { -5.0 } else { 5.0 };
        let cy = if i % 3 == 0 { -4.0 } else { 4.0 };
        y.push([cx + rng.normal_f64() * 2.0, cy + rng.normal_f64() * 2.0]);
    }

    let (exact_rep, exact_z) = exact_repulsive_forces(&y);
    let mut tree = QuadTree::with_capacity(n);
    tree.build(&y);

    // Exact match check at theta = 0.0 (within f32 precision)
    let mut bh_rep_0 = vec![[0.0f64; 2]; n];
    let mut bh_z_0 = vec![0.0f64; n];
    let z0 = barnes_hut_repulsive_forces(&tree, &y, 0.0, 2, &mut bh_rep_0, &mut bh_z_0);
    assert!(
        ((z0 - exact_z) / exact_z).abs() < 1e-5,
        "theta=0 Z mismatch: {z0} vs {exact_z}"
    );

    // Accuracy check at theta = 0.2: max relative error < 1%
    let mut bh_rep = vec![[0.0f64; 2]; n];
    let mut bh_z = vec![0.0f64; n];
    let z_bh = barnes_hut_repulsive_forces(&tree, &y, 0.2, 2, &mut bh_rep, &mut bh_z);

    let z_rel_err = ((z_bh - exact_z) / exact_z).abs();
    assert!(
        z_rel_err < 0.01,
        "Barnes-Hut Z relative error at theta=0.2 too large: {z_rel_err:.6}"
    );

    let mut max_rel_err = 0.0f64;
    for i in 0..n {
        let ex_x = exact_rep[i][0] / exact_z;
        let ex_y = exact_rep[i][1] / exact_z;
        let bh_x = bh_rep[i][0] / z_bh;
        let bh_y = bh_rep[i][1] / z_bh;
        let mag = (ex_x * ex_x + ex_y * ex_y).sqrt();
        if mag > 1e-6 {
            let err = ((ex_x - bh_x).powi(2) + (ex_y - bh_y).powi(2)).sqrt() / mag;
            if err > max_rel_err {
                max_rel_err = err;
            }
        }
    }
    assert!(
        max_rel_err < 0.01,
        "Barnes-Hut max force relative error at theta=0.2 exceeded 1%: {max_rel_err:.6}"
    );
}

#[test]
fn test_perplexity_entropy_match() {
    let (data, _) = synthetic_4_clusters(40, 20, 99);
    let n = 160;
    let perp = 20.0;
    let knn = build_knn(&data, n, 20, 60, Metric::Euclidean, 5000, true, 42, 2);
    let (probs, entropies) = calibrate_perplexity(&knn, perp, 2);

    let target_bits = perp.log2();
    let mut max_err = 0.0f64;
    for i in 0..n {
        let row = &probs[i * 60..(i + 1) * 60];
        let row_sum: f64 = row.iter().sum();
        assert!(
            (row_sum - 1.0).abs() < 1e-10,
            "row {i} probability sum {row_sum} != 1"
        );
        let err = (entropies[i] - target_bits).abs();
        if err > max_err {
            max_err = err;
        }
    }
    assert!(
        max_err < 1e-4,
        "max perplexity entropy error {max_err:.3e} >= 1e-4 bits"
    );

    let sym = build_symmetric_p(&knn, &probs);
    let total_p: f64 = sym.val.iter().sum();
    assert!(
        (total_p - 1.0).abs() < 1e-10,
        "symmetric P total sum {total_p} != 1"
    );
}

#[test]
fn test_synthetic_4_cluster_gaussian_tsne_and_umap_purity() {
    let (data, labels) = synthetic_4_clusters(50, 24, 42);
    let n = labels.len();
    let dims = 24;

    // t-SNE
    let knn_tsne = build_knn(&data, n, dims, 60, Metric::Euclidean, 5000, true, 42, 2);
    let (cond_p, _) = calibrate_perplexity(&knn_tsne, 20.0, 2);
    let sym_p = build_symmetric_p(&knn_tsne, &cond_p);
    let init_tsne = init_pca_2d(&data, n, dims, false, Some(1e-4), None, 42, 2);
    let tsne_cfg = TsneConfig {
        perplexity: 20.0,
        theta: 0.5,
        max_iter: 400,
        early_exag: 12.0,
        early_exag_iter: 150,
        learning_rate: None,
        threads: 2,
    };
    let coords_tsne = run_tsne(&sym_p, init_tsne, &tsne_cfg);
    let purity_tsne = knn_purity_2d(&coords_tsne, &labels, 10);
    assert!(
        (purity_tsne - 1.0).abs() < 1e-12,
        "expected 100% kNN-10 purity for t-SNE on 4 clusters, got {:.4}",
        purity_tsne
    );

    // UMAP
    let knn_umap = build_knn(&data, n, dims, 15, Metric::Euclidean, 5000, true, 42, 2);
    let init_umap = init_pca_2d(&data, n, dims, false, None, Some(10.0), 42, 2);
    let umap_cfg = UmapConfig {
        n_neighbors: 15,
        min_dist: 0.1,
        spread: 1.0,
        epochs: 200,
        neg_sample_rate: 5,
        learning_rate: 1.0,
        seed: 42,
        threads: 2,
    };
    let coords_umap = run_umap(&knn_umap, init_umap, &umap_cfg);
    let purity_umap = knn_purity_2d(&coords_umap, &labels, 10);
    assert!(
        (purity_umap - 1.0).abs() < 1e-12,
        "expected 100% kNN-10 purity for UMAP on 4 clusters, got {:.4}",
        purity_umap
    );
}

#[test]
fn test_window_5000_tiling_and_kmer_tables() {
    let t4 = KmerTable::new(4).unwrap();
    let t5 = KmerTable::new(5).unwrap();
    assert_eq!(t4.n_dims, 136);
    assert_eq!(t5.n_dims, 512);

    // Spans for 13,000 bp contig with min_len=2500, window=5000:
    // [0, 5000), [5000, 10000), trailing [10000, 13000) (3000 >= 2500)
    assert_eq!(
        compute_windows(13_000, 2500, Some(5000), None),
        vec![(0, 5000), (5000, 10_000), (10_000, 13_000)]
    );
    // 11,500 bp -> trailing 1,500 < 2,500 omitted
    assert_eq!(
        compute_windows(11_500, 2500, Some(5000), None),
        vec![(0, 5000), (5000, 10_000)]
    );
    // 3,500 bp (between min_len and window) -> single span [0, 3500)
    assert_eq!(
        compute_windows(3_500, 2500, Some(5000), None),
        vec![(0, 3500)]
    );
    // 2,000 bp (< min_len) -> skipped
    assert!(compute_windows(2_000, 2500, Some(5000), None).is_empty());

    // End-to-end FASTA windowing test
    let tmp_dir = std::env::temp_dir().join("fastsne_rs_test_win");
    fs::create_dir_all(&tmp_dir).unwrap();
    let fa_path = tmp_dir.join("test.fa");
    {
        let mut f = fs::File::create(&fa_path).unwrap();
        let seq1: String = "ACGTACGTGC".repeat(1300); // 13,000 bp, GC = 60%
        let seq2: String = "ATATATATAT".repeat(350); // 3,500 bp, GC = 0%
        let seq3: String = "GGGGCCCCAA".repeat(100); // 1,000 bp, filtered out
        writeln!(f, ">contig_A desc\n{seq1}\n>contig_B\n{seq2}\n>contig_short\n{seq3}").unwrap();
    }

    let cfg = FastaConfig {
        kmer: 5,
        min_len: 2500,
        window: Some(5000),
        step: None,
        transform: Transform::L1,
        threads: 2,
    };
    let ds = load_fasta_features(&fa_path, &cfg).unwrap();
    assert_eq!(ds.n_rows, 4);
    assert_eq!(ds.n_dims, 512);
    assert_eq!(ds.items[0].id, "contig_A:0-5000");
    assert_eq!(ds.items[1].id, "contig_A:5000-10000");
    assert_eq!(ds.items[2].id, "contig_A:10000-13000");
    assert_eq!(ds.items[3].id, "contig_B:0-3500");
    assert!((ds.items[0].gc - 0.6).abs() < 1e-9);
    assert!((ds.items[3].gc - 0.0).abs() < 1e-9);

    // Verify L1 normalization sums to 1.0 per window
    for r in 0..ds.n_rows {
        let sum: f32 = ds.data[r * 512..(r + 1) * 512].iter().sum();
        assert!((sum - 1.0).abs() < 1e-5, "row {r} L1 sum = {sum}");
    }

    // Verify SVG output with labels
    let svg_path = tmp_dir.join("out.svg");
    let coords = vec![[0.0, 0.0], [1.0, 0.5], [1.2, 0.4], [-3.0, -2.0]];
    let mut labels = HashMap::new();
    labels.insert("contig_A".to_string(), "Species_A".to_string());
    labels.insert("contig_B".to_string(), "Species_B".to_string());
    write_scatter_svg(&svg_path, &ds.items, &coords, Some(&labels), "Test Plot").unwrap();
    let svg_text = fs::read_to_string(&svg_path).unwrap();
    assert!(svg_text.contains("<svg "));
    assert!(svg_text.contains("Species_A"));
    assert!(svg_text.contains("Species_B"));

    let _ = fs::remove_dir_all(&tmp_dir);
}

#[test]
fn test_bit_for_bit_seed_determinism() {
    let (data, _) = synthetic_4_clusters(35, 32, 777);
    let n = 140;
    let dims = 32;

    let run_tsne_once = |threads: usize| {
        let pca = randomized_pca(&data, n, dims, 16, 42, threads);
        let knn = build_knn(&pca.scores, n, 16, 45, Metric::Euclidean, 5000, true, 42, threads);
        let (cond_p, _) = calibrate_perplexity(&knn, 15.0, threads);
        let sym_p = build_symmetric_p(&knn, &cond_p);
        let init = init_pca_2d(&pca.scores, n, 16, true, Some(1e-4), None, 42, threads);
        let cfg = TsneConfig {
            perplexity: 15.0,
            theta: 0.5,
            max_iter: 150,
            early_exag: 12.0,
            early_exag_iter: 50,
            learning_rate: None,
            threads,
        };
        run_tsne(&sym_p, init, &cfg)
    };

    let t1 = run_tsne_once(2);
    let t2 = run_tsne_once(2);
    assert_eq!(t1.len(), t2.len());
    for i in 0..n {
        assert_eq!(
            t1[i][0].to_bits(),
            t2[i][0].to_bits(),
            "t-SNE x non-deterministic at {i}"
        );
        assert_eq!(
            t1[i][1].to_bits(),
            t2[i][1].to_bits(),
            "t-SNE y non-deterministic at {i}"
        );
    }

    let run_umap_once = |threads: usize| {
        let knn = build_knn(&data, n, dims, 15, Metric::Euclidean, 5000, true, 42, threads);
        let init = init_pca_2d(&data, n, dims, false, None, Some(10.0), 42, threads);
        let cfg = UmapConfig {
            n_neighbors: 15,
            min_dist: 0.1,
            spread: 1.0,
            epochs: 100,
            neg_sample_rate: 5,
            learning_rate: 1.0,
            seed: 42,
            threads,
        };
        run_umap(&knn, init, &cfg)
    };

    let u1 = run_umap_once(2);
    let u2 = run_umap_once(2);
    for i in 0..n {
        assert_eq!(
            u1[i][0].to_bits(),
            u2[i][0].to_bits(),
            "UMAP x non-deterministic at {i}"
        );
        assert_eq!(
            u1[i][1].to_bits(),
            u2[i][1].to_bits(),
            "UMAP y non-deterministic at {i}"
        );
    }
}

#[test]
fn test_rp_nndescent_recall_vs_exact_knn() {
    let (data, _) = synthetic_4_clusters(150, 32, 314);
    let n = 600;
    let dims = 32;
    let k = 15;

    let exact = build_knn(&data, n, dims, k, Metric::Euclidean, 5000, true, 42, 2);
    // Force RP-tree + NN-Descent by setting exact_threshold = 0.
    let approx = build_knn(&data, n, dims, k, Metric::Euclidean, 0, false, 42, 2);

    let mut hits = 0usize;
    for i in 0..n {
        let ex_row = &exact.indices[i * k..(i + 1) * k];
        let ap_row = &approx.indices[i * k..(i + 1) * k];
        for &nb in ap_row {
            if ex_row.contains(&nb) {
                hits += 1;
            }
        }
    }
    let recall = (hits as f64) / ((n * k) as f64);
    assert!(
        recall >= 0.98,
        "RP-tree + NN-Descent recall@{k} too low: {recall:.4}"
    );

    // Determinism of RP-tree + NN-Descent
    let approx2 = build_knn(&data, n, dims, k, Metric::Euclidean, 0, false, 42, 2);
    assert_eq!(approx.indices, approx2.indices);
}

#[test]
fn test_randomized_pca_matrix_depths_and_umap_ab() {
    // Randomized SVD on D=120 (> 64 threshold) should accurately recover top singular values.
    let (data, _) = synthetic_4_clusters(60, 120, 2026);
    let pca = randomized_pca(&data, 240, 120, 10, 42, 2);
    assert_eq!(pca.n_components, 10);
    // 4 well-separated clusters in 120D yield 3 large between-cluster singular values.
    assert!(pca.singular_values[0] > 40.0);
    assert!(pca.singular_values[2] > 40.0);
    assert!(pca.singular_values[3] < 20.0);

    // UMAP curve fit for custom min_dist=0.25
    let (a, b) = fit_ab_params(1.0, 0.25);
    assert!(a > 0.5 && a < 3.0);
    assert!(b > 0.5 && b < 2.0);

    // Matrix TSV + JGI depth join smoke test
    let tmp_dir = std::env::temp_dir().join("fastsne_rs_test_mat");
    fs::create_dir_all(&tmp_dir).unwrap();
    let mat_path = tmp_dir.join("mat.tsv");
    let dep_path = tmp_dir.join("depths.txt");
    fs::write(&mat_path, "id\tf1\tf2\nc1\t1.0\t2.0\nc2\t3.0\t4.0\nc3\t5.0\t6.0\n").unwrap();
    fs::write(
        &dep_path,
        "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t5000\t10.0\t10.0\t1.0\nc2\t5000\t50.0\t50.0\t2.0\nc3\t5000\t100.0\t100.0\t3.0\n",
    )
    .unwrap();

    let mut ds = load_matrix_tsv(&mat_path, Transform::None).unwrap();
    assert_eq!(ds.n_rows, 3);
    assert_eq!(ds.n_dims, 2);
    let added = append_depths(&mut ds, &dep_path, 1.0).unwrap();
    assert_eq!(added, 1);
    assert_eq!(ds.n_dims, 3);

    // Zero matched contigs must return an explicit error instead of silently zero-filling.
    let bad_dep = tmp_dir.join("unmatched_depths.txt");
    fs::write(&bad_dep, "contig\tdepth\nk141_1\t10.0\nk141_2\t20.0\n").unwrap();
    let mut ds_unmatched = load_matrix_tsv(&mat_path, Transform::None).unwrap();
    assert!(append_depths_with_stats(&mut ds_unmatched, &bad_dep, 1.0).is_err());

    // Partial match succeeds and reports exact matched_rows vs total_rows.
    let part_dep = tmp_dir.join("partial_depths.txt");
    fs::write(&part_dep, "contig\tdepth\nc1\t10.0\nc2\t50.0\n").unwrap();
    let mut ds_partial = load_matrix_tsv(&mat_path, Transform::None).unwrap();
    let stats = append_depths_with_stats(&mut ds_partial, &part_dep, 1.0).unwrap();
    assert_eq!(stats.columns_added, 1);
    assert_eq!(stats.matched_rows, 2);
    assert_eq!(stats.total_rows, 3);

    // Invalid (non-numeric, NaN, negative) depth cells are rejected instead of zero-filled.
    for (name, content) in [
        ("bad_str.txt", "contig\tdepth\nc1\tbad\nc2\tbad\nc3\tbad\n"),
        ("bad_nan.txt", "contig\tdepth\nc1\tNaN\nc2\t10.0\nc3\t20.0\n"),
        ("bad_neg.txt", "contig\tdepth\nc1\t-5.0\nc2\t10.0\nc3\t20.0\n"),
    ] {
        let p = tmp_dir.join(name);
        fs::write(&p, content).unwrap();
        let mut ds_bad = load_matrix_tsv(&mat_path, Transform::None).unwrap();
        assert!(
            append_depths_with_stats(&mut ds_bad, &p, 1.0).is_err(),
            "{name} should be rejected"
        );
    }

    let _ = fs::remove_dir_all(&tmp_dir);
}
