use std::fs;
use std::path::PathBuf;

use ecodiv_rs::alpha::{compute_alpha_sample, compute_alpha_table, write_alpha_json};
use ecodiv_rs::beta::{
    compute_beta_matrix, summarize_beta, write_beta_json, BetaConfig, BetaMetric, ZeroMethod,
};
use ecodiv_rs::indicator::{run_indicator, write_indicator_json};
use ecodiv_rs::io::{
    open_writer, CountTable, DistanceMatrix, KrakenCountMode, TableLoadOptions,
};
use ecodiv_rs::math::{
    mann_whitney_u, sample_binomial, sample_hypergeometric, symmetric_eigen, Rng,
};
use ecodiv_rs::pcoa::{compute_biplot_loadings, run_pcoa, write_pcoa_json, PcoaCorrection};
use ecodiv_rs::permanova::{run_permanova, write_permanova_json, BetadisperCenter};
use ecodiv_rs::rarefy::{
    hurlbert_expected_richness, run_rarefy, subsample_counts, write_rarefy_json, DepthSpec,
    SubsampleMethod,
};
use ecodiv_rs::svg::{render_pcoa_svg, render_rarefaction_svg};

fn temp_test_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "ecodiv_rs_test_{}_{}",
        tag,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_alpha_hand_calculated() {
    // Counts: [10, 5, 2, 1, 1, 1] -> S=6, N=20, f1=3, f2=1.
    let counts = vec![10.0, 5.0, 2.0, 1.0, 1.0, 1.0, 0.0];
    let r = compute_alpha_sample("S1", &counts);

    assert_eq!(r.observed_richness, 6);
    assert!((r.total_counts - 20.0).abs() < 1e-12);
    assert_eq!(r.singletons_f1, 3);
    assert_eq!(r.doubletons_f2, 1);

    let probs = [0.5_f64, 0.25, 0.1, 0.05, 0.05, 0.05];
    let exp_h: f64 = -probs.iter().map(|p| p * p.ln()).sum::<f64>();
    let exp_h2 = exp_h / std::f64::consts::LN_2;
    let sum_p2: f64 = probs.iter().map(|p| p * p).sum();
    let exp_simp = 1.0 - sum_p2;
    let exp_inv_simp = 1.0 / sum_p2;
    let exp_pielou = exp_h / 6.0_f64.ln();
    // Bias-corrected Chao1 = 6 + 3*2 / (2*(1+1)) = 7.5
    let exp_chao1 = 6.0 + (3.0 * 2.0) / (2.0 * 2.0);
    // Variance: 3*2/4 + 3*25/16 + 9*1*4/64 = 1.5 + 4.6875 + 0.5625 = 6.75
    let exp_var = 1.5 + 4.6875 + 0.5625;
    let exp_goods = 1.0 - 3.0 / 20.0;

    assert!((r.shannon_ln - exp_h).abs() < 1e-12);
    assert!((r.shannon_log2 - exp_h2).abs() < 1e-12);
    assert!((r.effective_species - exp_h.exp()).abs() < 1e-12);
    assert!((r.simpson_1_minus_d - exp_simp).abs() < 1e-12);
    assert!((r.inv_simpson - exp_inv_simp).abs() < 1e-12);
    assert!((r.pielou_evenness.unwrap() - exp_pielou).abs() < 1e-12);
    assert!((r.chao1.unwrap() - exp_chao1).abs() < 1e-12);
    assert!((r.chao1_var.unwrap() - exp_var).abs() < 1e-12);
    assert!(r.chao1_ci_low.unwrap() >= 6.0 && r.chao1_ci_low.unwrap() < r.chao1.unwrap());
    assert!(r.chao1_ci_high.unwrap() > r.chao1.unwrap());
    assert!((r.berger_parker - 0.5).abs() < 1e-12);
    assert!((r.goods_coverage.unwrap() - exp_goods).abs() < 1e-12);
    assert!(r.ace.unwrap() >= 6.0);

    // Fisher's alpha must satisfy S = alpha * ln(1 + N / alpha).
    let fa = r.fisher_alpha.expect("fisher alpha should exist for 0 < S < N");
    let check_s = fa * (1.0 + 20.0 / fa).ln();
    assert!((check_s - 6.0).abs() < 1e-10);
}

#[test]
fn test_hurlbert_vs_monte_carlo_hypergeometric() {
    let counts: Vec<u64> = vec![400, 220, 110, 65, 40, 25, 18, 12, 7, 5, 3, 2, 1, 1, 1];
    let total: u64 = counts.iter().sum();
    let depth = 150u64;

    let exact = hurlbert_expected_richness(&counts, total, depth);

    let n_mc = 4000usize;
    let mut rng = Rng::from_seed(12345);
    let mut sum_s = 0.0_f64;
    for _ in 0..n_mc {
        let sub = subsample_counts(&counts, total, depth, SubsampleMethod::Hypergeometric, &mut rng);
        assert_eq!(sub.iter().sum::<u64>(), depth);
        let obs = sub.iter().filter(|&&c| c > 0).count();
        sum_s += obs as f64;
    }
    let mc_mean = sum_s / (n_mc as f64);
    let rel_err = (mc_mean - exact).abs() / exact;
    assert!(
        rel_err < 0.005,
        "Hurlbert exact={exact:.4}, MC={mc_mean:.4}, rel_err={rel_err:.5}"
    );
}

#[test]
fn test_hypergeometric_and_binomial_moments() {
    let mut rng = Rng::from_seed(999);
    // Large mode (exercises H2PE path): N=5000, K=1200, n=800 -> mean=192, var=122.71...
    let n_pop = 5000u64;
    let k_succ = 1200u64;
    let n_draw = 800u64;
    let exp_mean = (n_draw as f64) * (k_succ as f64) / (n_pop as f64);
    let exp_var = exp_mean
        * (1.0 - (k_succ as f64) / (n_pop as f64))
        * ((n_pop - n_draw) as f64 / (n_pop - 1) as f64);

    let trials = 20_000usize;
    let mut s1 = 0.0_f64;
    let mut s2 = 0.0_f64;
    for _ in 0..trials {
        let x = sample_hypergeometric(&mut rng, n_pop, k_succ, n_draw) as f64;
        s1 += x;
        s2 += x * x;
    }
    let mean = s1 / (trials as f64);
    let var = s2 / (trials as f64) - mean * mean;
    assert!(
        (mean - exp_mean).abs() < 0.35,
        "H2PE mean mismatch: got {mean}, expected {exp_mean}"
    );
    assert!(
        ((var - exp_var) / exp_var).abs() < 0.05,
        "H2PE var mismatch: got {var}, expected {exp_var}"
    );

    // Large binomial (exercises rejection path): n=1000, p=0.25 -> mean=250, var=187.5
    let mut bs1 = 0.0_f64;
    let mut bs2 = 0.0_f64;
    for _ in 0..trials {
        let x = sample_binomial(&mut rng, 1000, 0.25) as f64;
        bs1 += x;
        bs2 += x * x;
    }
    let bmean = bs1 / (trials as f64);
    let bvar = bs2 / (trials as f64) - bmean * bmean;
    assert!((bmean - 250.0).abs() < 0.5);
    assert!(((bvar - 187.5) / 187.5).abs() < 0.05);
}

#[test]
fn test_beta_metric_properties() {
    let table = CountTable {
        taxa: vec!["T1".into(), "T2".into(), "T3".into(), "T4".into()],
        samples: vec!["A".into(), "B".into(), "C".into(), "A_dup".into()],
        // Sample-major: 4 samples x 4 taxa
        data: vec![
            10.0, 20.0, 0.0, 5.0,   // A
            0.0, 20.0, 15.0, 5.0,   // B
            3.0, 2.0, 10.0, 25.0,   // C
            10.0, 20.0, 0.0, 5.0,   // A_dup
        ],
    };

    // Exact Bray-Curtis(A, B): sum(min)=0+20+0+5=25, sum(A)=35, sum(B)=40 -> 1 - 50/75 = 1/3.
    let bc = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::BrayCurtis, ..Default::default() });
    assert!((bc.get(0, 1) - 1.0 / 3.0).abs() < 1e-12);
    assert!((bc.get(0, 3)).abs() < 1e-12);
    assert!((bc.get(1, 0) - bc.get(0, 1)).abs() < 1e-12);

    // Exact Jaccard(A, B): A={0,1,3}, B={1,2,3} -> inter=2, union=4 -> d=0.5.
    let jac = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::Jaccard, ..Default::default() });
    assert!((jac.get(0, 1) - 0.5).abs() < 1e-12);
    assert!((jac.get(0, 3)).abs() < 1e-12);

    // Exact Ruzicka(A, B): sum(min)=25, sum(max)=10+20+15+5=50 -> d=0.5.
    let ruz = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::Ruzicka, ..Default::default() });
    assert!((ruz.get(0, 1) - 0.5).abs() < 1e-12);

    // Check identity, symmetry, and triangle inequality on true metrics.
    for metric in [
        BetaMetric::Jaccard,
        BetaMetric::Ruzicka,
        BetaMetric::Aitchison,
        BetaMetric::Jsd,
        BetaMetric::Hellinger,
        BetaMetric::Euclidean,
    ] {
        let dm = compute_beta_matrix(
            &table,
            &BetaConfig {
                metric,
                pseudocount: 0.5,
                zero_method: ZeroMethod::Pseudocount,
                threads: 1,
            },
        );
        for i in 0..4 {
            assert!(dm.get(i, i).abs() < 1e-12);
            for j in 0..4 {
                assert!((dm.get(i, j) - dm.get(j, i)).abs() < 1e-12);
                assert!(dm.get(i, j) >= 0.0);
                for k in 0..4 {
                    assert!(
                        dm.get(i, k) <= dm.get(i, j) + dm.get(j, k) + 1e-12,
                        "triangle inequality violated for {:?}",
                        metric
                    );
                }
            }
        }
        assert!(dm.get(0, 3) < 1e-12, "identical samples must have zero distance for {:?}", metric);
    }

    // Multiplicative zero replacement Aitchison + Cosine + Morisita-Horn sanity.
    let ait_mult = compute_beta_matrix(
        &table,
        &BetaConfig {
            metric: BetaMetric::Aitchison,
            pseudocount: 1e-4,
            zero_method: ZeroMethod::Multiplicative,
            threads: 2,
        },
    );
    assert!(ait_mult.get(0, 1) > 0.0 && ait_mult.get(0, 3) < 1e-12);

    let cos = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::Cosine, ..Default::default() });
    let mh = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::MorisitaHorn, ..Default::default() });
    assert!(cos.get(0, 1) > 0.0 && cos.get(0, 3) < 1e-12);
    assert!(mh.get(0, 1) > 0.0 && mh.get(0, 3) < 1e-12);
}

#[test]
fn test_symmetric_eigen_accuracy() {
    let n = 60usize;
    let mut rng = Rng::from_seed(777);
    let mut a = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in i..n {
            let v = rng.next_f64() * 2.0 - 1.0;
            a[i * n + j] = v;
            a[j * n + i] = v;
        }
    }
    let eig = symmetric_eigen(&a, n);

    // Check descending sort.
    for i in 1..n {
        assert!(eig.values[i - 1] >= eig.values[i] - 1e-12);
    }

    // Check V^T V = I and V diag(lambda) V^T = A.
    let mut max_orth_err = 0.0_f64;
    let mut max_rec_err = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let mut dot_v = 0.0_f64;
            let mut rec = 0.0_f64;
            for k in 0..n {
                dot_v += eig.vectors[k * n + i] * eig.vectors[k * n + j];
                rec += eig.vectors[i * n + k] * eig.values[k] * eig.vectors[j * n + k];
            }
            let target = if i == j { 1.0 } else { 0.0 };
            max_orth_err = max_orth_err.max((dot_v - target).abs());
            max_rec_err = max_rec_err.max((rec - a[i * n + j]).abs());
        }
    }
    assert!(max_orth_err < 1e-11, "orthogonality error={max_orth_err}");
    assert!(max_rec_err < 1e-10, "reconstruction error={max_rec_err}");
}

#[test]
fn test_pcoa_euclidean_exact_reconstruction_and_corrections() {
    // 10 points in 3D Euclidean space.
    let pts: [[f64; 3]; 10] = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
        [0.0, 0.0, 4.0],
        [1.5, 2.5, 0.5],
        [-2.0, 1.0, 1.0],
        [3.0, -1.5, 2.0],
        [-1.0, -2.0, -1.0],
        [0.5, 1.5, -2.5],
        [2.5, 2.0, 1.5],
    ];
    let n = pts.len();
    let mut vals = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..n {
            let dx = pts[i][0] - pts[j][0];
            let dy = pts[i][1] - pts[j][1];
            let dz = pts[i][2] - pts[j][2];
            vals[i * n + j] = (dx * dx + dy * dy + dz * dz).sqrt();
        }
    }
    let dm = DistanceMatrix {
        samples: (0..n).map(|i| format!("P{i}")).collect(),
        values: vals,
    };

    let res = run_pcoa(&dm, 5, PcoaCorrection::None);
    assert_eq!(res.n_positive_eigenvalues, 3);
    assert_eq!(res.n_negative_eigenvalues, 0);
    assert!(res.stress_full < 1e-12, "stress_full={}", res.stress_full);
    assert!(res.stress_k < 1e-12, "stress_k={}", res.stress_k);

    // Non-Euclidean dissimilarity matrix with a negative eigenvalue -> Lingoes & Cailliez remove it.
    // Star graph: center 0 at distance 1 from leaves 1..4, leaves mutually at distance 2.5 (violates Euclidean embedding).
    let mut ne_vals = vec![0.0_f64; 25];
    for i in 1..5 {
        ne_vals[0 * 5 + i] = 1.0;
        ne_vals[i * 5 + 0] = 1.0;
        for j in (i + 1)..5 {
            ne_vals[i * 5 + j] = 2.5;
            ne_vals[j * 5 + i] = 2.5;
        }
    }
    let ne_dm = DistanceMatrix {
        samples: (0..5).map(|i| format!("N{i}")).collect(),
        values: ne_vals,
    };
    let raw = run_pcoa(&ne_dm, 4, PcoaCorrection::None);
    assert!(raw.n_negative_eigenvalues >= 1);
    assert!(raw.negative_eigenvalue_fraction > 0.0);

    let ling = run_pcoa(&ne_dm, 4, PcoaCorrection::Lingoes);
    assert_eq!(ling.n_negative_eigenvalues, 0);
    assert!(ling.correction_constant > 0.0);

    let cail = run_pcoa(&ne_dm, 4, PcoaCorrection::Cailliez);
    assert_eq!(cail.n_negative_eigenvalues, 0);
    assert!(cail.correction_constant > 0.0);
}

#[test]
fn test_permanova_distinct_vs_null_and_betadisper_dispersion() {
    let mut rng = Rng::from_seed(2026);
    let gauss = |rng: &mut Rng| -> f64 {
        let u1 = rng.next_f64_open();
        let u2 = rng.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    };

    // Case 1: Two well-separated location-shifted groups (equal dispersion, n=15 per group).
    let n = 30usize;
    let mut pts = Vec::with_capacity(n);
    let mut groups = Vec::with_capacity(n);
    for i in 0..n {
        let shift = if i < 15 { 0.0 } else { 6.0 };
        pts.push([shift + gauss(&mut rng) * 0.6, gauss(&mut rng) * 0.6, gauss(&mut rng) * 0.6]);
        groups.push(if i < 15 { "Ctrl".to_string() } else { "Treat".to_string() });
    }
    let make_dist = |points: &[[f64; 3]]| -> DistanceMatrix {
        let m = points.len();
        let mut v = vec![0.0_f64; m * m];
        for i in 0..m {
            for j in (i + 1)..m {
                let d = ((points[i][0] - points[j][0]).powi(2)
                    + (points[i][1] - points[j][1]).powi(2)
                    + (points[i][2] - points[j][2]).powi(2))
                .sqrt();
                v[i * m + j] = d;
                v[j * m + i] = d;
            }
        }
        DistanceMatrix {
            samples: (0..m).map(|i| format!("S{i}")).collect(),
            values: v,
        }
    };

    let dm_loc = make_dist(&pts);
    let res_loc = run_permanova(
        &dm_loc,
        &groups,
        None,
        1999,
        42,
        BetadisperCenter::SpatialMedian,
        2,
    )
    .unwrap();
    assert!(res_loc.p_value < 0.001, "expected p<0.001, got {}", res_loc.p_value);
    assert!(res_loc.r_squared > 0.75, "expected high R2, got {}", res_loc.r_squared);
    assert!(
        res_loc.betadisper_p_perm > 0.10,
        "equal-spread groups should have non-sig betadisper, got {}",
        res_loc.betadisper_p_perm
    );
    assert_eq!(res_loc.diagnostic, "location_shift");

    // Case 2: Pure-null random labels on isotropic cloud -> p > 0.10.
    let mut null_pts = Vec::with_capacity(n);
    for _ in 0..n {
        null_pts.push([gauss(&mut rng), gauss(&mut rng), gauss(&mut rng)]);
    }
    let dm_null = make_dist(&null_pts);
    let res_null = run_permanova(
        &dm_null,
        &groups,
        None,
        999,
        42,
        BetadisperCenter::SpatialMedian,
        2,
    )
    .unwrap();
    assert!(res_null.p_value > 0.10, "expected null p>0.10, got {}", res_null.p_value);

    // Case 3: Pure-dispersion shift (same centroid (0,0,0), 8x different spread) -> betadisper catches it!
    let mut disp_pts = Vec::with_capacity(n);
    for i in 0..n {
        let sd = if i < 15 { 0.3 } else { 3.5 };
        disp_pts.push([gauss(&mut rng) * sd, gauss(&mut rng) * sd, gauss(&mut rng) * sd]);
    }
    let dm_disp = make_dist(&disp_pts);
    let res_disp = run_permanova(
        &dm_disp,
        &groups,
        None,
        999,
        42,
        BetadisperCenter::SpatialMedian,
        2,
    )
    .unwrap();
    assert!(
        res_disp.betadisper_p_perm < 0.01 && res_disp.betadisper_p_anova < 0.01,
        "betadisper must catch pure dispersion shift: p_perm={}, p_anova={}",
        res_disp.betadisper_p_perm,
        res_disp.betadisper_p_anova
    );

    // Case 4: Stratified permutations (`--strata`) complete cleanly and respect blocking.
    let strata: Vec<String> = (0..n).map(|i| format!("Block{}", i % 3)).collect();
    let res_strata = run_permanova(
        &dm_loc,
        &groups,
        Some(&strata),
        499,
        42,
        BetadisperCenter::SpatialMedian,
        2,
    )
    .unwrap();
    assert_eq!(res_strata.n_strata, 3);
    assert!(res_strata.p_value < 0.01);
}

#[test]
fn test_indicator_planted_species_and_clr() {
    // 3 groups x 8 samples = 24 samples, 15 taxa:
    // Taxon 0 exclusive to GroupA (IndVal=1.0), Taxon 1 exclusive to GroupB (IndVal=1.0),
    // Taxon 2 exclusive to GroupC (IndVal=1.0), Taxa 3..15 uniform random background.
    let n_samples = 24usize;
    let n_taxa = 15usize;
    let mut rng = Rng::from_seed(31415);
    let mut data = vec![0.0_f64; n_samples * n_taxa];
    let mut groups = Vec::with_capacity(n_samples);
    for s in 0..n_samples {
        let g = s / 8;
        groups.push(match g {
            0 => "GroupA".to_string(),
            1 => "GroupB".to_string(),
            _ => "GroupC".to_string(),
        });
        data[s * n_taxa + g] = 500.0 + (rng.gen_range(100) as f64);
        for t in 3..n_taxa {
            data[s * n_taxa + t] = 50.0 + (rng.gen_range(40) as f64);
        }
    }
    let table = CountTable {
        taxa: (0..n_taxa).map(|t| format!("Taxon_{t:02}")).collect(),
        samples: (0..n_samples).map(|s| format!("S{s:02}")).collect(),
        data,
    };

    let res = run_indicator(&table, &groups, 999, 42, 0.5, ZeroMethod::Pseudocount, 2).unwrap();
    for planted in ["Taxon_00", "Taxon_01", "Taxon_02"] {
        let row = res.taxa.iter().find(|r| r.taxon == planted).unwrap();
        assert!((row.indval - 1.0).abs() < 1e-12, "{} indval={}", planted, row.indval);
        assert!((row.specificity_a - 1.0).abs() < 1e-12);
        assert!((row.fidelity_b - 1.0).abs() < 1e-12);
        assert!(row.indval_padj < 0.01, "{} padj={}", planted, row.indval_padj);
        assert!(row.clr_padj < 0.01, "{} clr_padj={}", planted, row.clr_padj);
        assert_eq!(row.clr_test, "kruskal_wallis");
    }
}

#[test]
fn test_gzip_and_kraken_dir_parsing() {
    let dir = temp_test_dir("io_gz_kraken");

    // 1. Gzip round-trip of CountTable.
    let orig = CountTable {
        taxa: vec!["Bacteroides_vulgatus".into(), "Prevotella_copri".into()],
        samples: vec!["S1".into(), "S2".into()],
        data: vec![120.0, 5.0, 3.0, 250.0],
    };
    let gz_path = dir.join("counts.tsv.gz");
    orig.write_tsv(&gz_path, false).unwrap();
    let loaded = CountTable::from_delimited(&gz_path, &TableLoadOptions::default()).unwrap();
    assert_eq!(loaded.taxa, orig.taxa);
    assert_eq!(loaded.samples, orig.samples);
    assert_eq!(loaded.data, orig.data);

    // 2. Nested nanopore_live-style Kraken2 report dir (`barcode01/kraken/*.report` + `barcode02/kraken/*.report.gz`).
    let kroot = dir.join("kraken_run");
    let b1 = kroot.join("barcode01").join("kraken");
    let b2 = kroot.join("barcode02").join("kraken");
    fs::create_dir_all(&b1).unwrap();
    fs::create_dir_all(&b2).unwrap();

    let rep1_a = " 50.00\t100\t100\tU\t0\tunclassified\n 50.00\t100\t0\tR\t1\troot\n 30.00\t60\t60\tS\t821\t    Phocaeicola vulgatus\n 20.00\t40\t40\tS\t562\t    Escherichia coli\n";
    let rep1_b = " 40.00\t40\t40\tS\t821\t    Phocaeicola vulgatus\n";
    let rep2_a = " 80.00\t80\t80\tS\t562\t    Escherichia coli\n 20.00\t20\t20\tS\t1280\t    Staphylococcus aureus\n";

    fs::write(b1.join("chunk_0.report"), rep1_a).unwrap();
    fs::write(b1.join("chunk_1.report"), rep1_b).unwrap();
    {
        let mut w = open_writer(b2.join("chunk_0.report.gz")).unwrap();
        w.write_all(rep2_a.as_bytes()).unwrap();
        w.flush().unwrap();
    }

    let ktab = CountTable::from_kraken_dir(&kroot, "S", KrakenCountMode::Clade).unwrap();
    assert_eq!(ktab.samples, vec!["barcode01", "barcode02"]);
    assert_eq!(
        ktab.taxa,
        vec![
            "Escherichia coli",
            "Phocaeicola vulgatus",
            "Staphylococcus aureus"
        ]
    );
    // barcode01: E. coli=40, P. vulgatus=60+40=100, S. aureus=0
    assert!((ktab.sample_slice(0)[0] - 40.0).abs() < 1e-12);
    assert!((ktab.sample_slice(0)[1] - 100.0).abs() < 1e-12);
    assert!((ktab.sample_slice(0)[2] - 0.0).abs() < 1e-12);
    // barcode02: E. coli=80, P. vulgatus=0, S. aureus=20
    assert!((ktab.sample_slice(1)[0] - 80.0).abs() < 1e-12);
    assert!((ktab.sample_slice(1)[1] - 0.0).abs() < 1e-12);
    assert!((ktab.sample_slice(1)[2] - 20.0).abs() < 1e-12);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_valid_inline_svg_and_json() {
    let dir = temp_test_dir("svg_json");
    let table = CountTable {
        taxa: vec!["T1".into(), "T2".into(), "T3".into(), "T4".into()],
        samples: vec!["S1".into(), "S2".into(), "S3".into(), "S4".into(), "S5".into(), "S6".into()],
        data: vec![
            100.0, 20.0, 1.0, 0.0,
            95.0, 25.0, 2.0, 1.0,
            110.0, 18.0, 0.0, 2.0,
            2.0, 5.0, 120.0, 40.0,
            1.0, 8.0, 105.0, 55.0,
            3.0, 4.0, 115.0, 48.0,
        ],
    };
    let groups: Vec<String> = vec!["A", "A", "A", "B", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect();

    // Rarefaction SVG + JSON
    let rar = run_rarefy(
        &table,
        15,
        Some(DepthSpec::Min),
        SubsampleMethod::Hypergeometric,
        42,
        1.0,
        false,
        2,
    );
    let r_svg = render_rarefaction_svg(&rar.curves, rar.resolved_depth, "Rarefaction & Test");
    assert!(r_svg.starts_with("<svg ") && r_svg.trim_end().ends_with("</svg>"));
    assert!(r_svg.contains("<polyline "));
    assert!(r_svg.contains("Rarefaction &amp; Test"));
    // No external URLs other than standard W3C SVG namespace.
    let stripped_r = r_svg.replace("http://www.w3.org/2000/svg", "");
    assert!(!stripped_r.contains("http://") && !stripped_r.contains("https://"));

    // PCoA SVG (with 95% ellipses + biplot arrows) + JSON
    let dm = compute_beta_matrix(&table, &BetaConfig::default());
    let mut pcoa = run_pcoa(&dm, 4, PcoaCorrection::None);
    pcoa.biplot_loadings = compute_biplot_loadings(&pcoa, &table, 3);
    assert_eq!(pcoa.biplot_loadings.len(), 3);
    let p_svg = render_pcoa_svg(&pcoa, Some(&groups), "PCoA Test");
    assert!(p_svg.starts_with("<svg ") && p_svg.trim_end().ends_with("</svg>"));
    assert!(p_svg.contains("95% ellipse"));
    assert!(p_svg.contains("centroid"));
    let stripped_p = p_svg.replace("http://www.w3.org/2000/svg", "");
    assert!(!stripped_p.contains("http://") && !stripped_p.contains("https://"));

    // Write JSON from every module and verify balanced JSON delimiters & non-empty files.
    let a_res = compute_alpha_table(&table, 2);
    let a_json = dir.join("alpha.json");
    write_alpha_json(&a_json, &a_res, table.n_taxa()).unwrap();
    let r_json = dir.join("rarefy.json");
    write_rarefy_json(&r_json, &rar).unwrap();
    let b_json = dir.join("beta.json");
    write_beta_json(&b_json, &summarize_beta(&dm, BetaMetric::BrayCurtis, table.n_taxa())).unwrap();
    let p_json = dir.join("pcoa.json");
    write_pcoa_json(&p_json, &pcoa).unwrap();
    let perm_res = run_permanova(&dm, &groups, None, 199, 42, BetadisperCenter::SpatialMedian, 2).unwrap();
    let perm_json = dir.join("permanova.json");
    write_permanova_json(&perm_json, &perm_res).unwrap();
    let ind_res = run_indicator(&table, &groups, 199, 42, 0.5, ZeroMethod::Pseudocount, 2).unwrap();
    let ind_json = dir.join("indicator.json");
    write_indicator_json(&ind_json, &ind_res).unwrap();

    for jf in [&a_json, &r_json, &b_json, &p_json, &perm_json, &ind_json] {
        let txt = fs::read_to_string(jf).unwrap();
        assert!(txt.trim_start().starts_with('{') && txt.trim_end().ends_with('}'));
        assert!(!txt.contains("NaN") && !txt.contains("inf"));
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_thread_determinism_t1_vs_t2() {
    let mut rng = Rng::from_seed(555);
    let ns = 20usize;
    let nt = 80usize;
    let mut data = vec![0.0_f64; ns * nt];
    for s in 0..ns {
        for t in 0..nt {
            if rng.next_f64() < 0.6 {
                data[s * nt + t] = (rng.gen_range(200) + 1) as f64;
            }
        }
    }
    let table = CountTable {
        taxa: (0..nt).map(|t| format!("T{t:03}")).collect(),
        samples: (0..ns).map(|s| format!("S{s:02}")).collect(),
        data,
    };
    let groups: Vec<String> = (0..ns)
        .map(|s| if s < 10 { "G1".to_string() } else { "G2".to_string() })
        .collect();

    // Alpha
    let a1 = compute_alpha_table(&table, 1);
    let a2 = compute_alpha_table(&table, 2);
    for i in 0..ns {
        assert_eq!(a1[i].shannon_ln.to_bits(), a2[i].shannon_ln.to_bits());
        assert_eq!(a1[i].chao1.unwrap().to_bits(), a2[i].chao1.unwrap().to_bits());
    }

    // Rarefy (curves + subsampled matrix)
    let r1 = run_rarefy(&table, 15, Some(DepthSpec::Min), SubsampleMethod::Hypergeometric, 42, 1.0, false, 1);
    let r2 = run_rarefy(&table, 15, Some(DepthSpec::Min), SubsampleMethod::Hypergeometric, 42, 1.0, false, 2);
    assert_eq!(r1.rarefied_table.as_ref().unwrap().data, r2.rarefied_table.as_ref().unwrap().data);
    for i in 0..ns {
        assert_eq!(r1.curves[i].points, r2.curves[i].points);
    }

    // Beta
    let b1 = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::BrayCurtis, threads: 1, ..Default::default() });
    let b2 = compute_beta_matrix(&table, &BetaConfig { metric: BetaMetric::BrayCurtis, threads: 2, ..Default::default() });
    assert_eq!(b1.values, b2.values);

    // PERMANOVA + betadisper
    let p1 = run_permanova(&b1, &groups, None, 499, 42, BetadisperCenter::SpatialMedian, 1).unwrap();
    let p2 = run_permanova(&b1, &groups, None, 499, 42, BetadisperCenter::SpatialMedian, 2).unwrap();
    assert_eq!(p1.n_perm_ge_obs, p2.n_perm_ge_obs);
    assert_eq!(p1.p_value.to_bits(), p2.p_value.to_bits());
    assert_eq!(p1.betadisper_p_perm.to_bits(), p2.betadisper_p_perm.to_bits());

    // Indicator
    let i1 = run_indicator(&table, &groups, 299, 42, 0.5, ZeroMethod::Pseudocount, 1).unwrap();
    let i2 = run_indicator(&table, &groups, 299, 42, 0.5, ZeroMethod::Pseudocount, 2).unwrap();
    assert_eq!(i1.taxa.len(), i2.taxa.len());
    for k in 0..i1.taxa.len() {
        assert_eq!(i1.taxa[k].taxon, i2.taxa[k].taxon);
        assert_eq!(i1.taxa[k].indval_p.to_bits(), i2.taxa[k].indval_p.to_bits());
        assert_eq!(i1.taxa[k].clr_padj.to_bits(), i2.taxa[k].clr_padj.to_bits());
    }
}

#[test]
fn test_coverm_multi_metric_header_and_transpose() {
    let dir = temp_test_dir("coverm_transpose");
    let p = dir.join("coverm.tsv");
    let content = "Genome\tS1 Mean\tS1 Relative Abundance (%)\tS2 Mean\tS2 Relative Abundance (%)\n\
                   unmapped\tNA\t12.5\tNA\t8.0\n\
                   MAG_001\t15.2\t50.0\t3.1\t10.0\n\
                   MAG_002\t0.0\t0.0\t22.4\t82.0\n";
    fs::write(&p, content).unwrap();

    let opts = TableLoadOptions {
        coverm_metric: Some("Mean".to_string()),
        drop_unmapped: true,
        ..Default::default()
    };
    let tab = CountTable::from_delimited(&p, &opts).unwrap();
    assert_eq!(tab.samples, vec!["S1", "S2"]);
    assert_eq!(tab.taxa, vec!["MAG_001", "MAG_002"]);
    assert!((tab.sample_slice(0)[0] - 15.2).abs() < 1e-12);
    assert!((tab.sample_slice(1)[1] - 22.4).abs() < 1e-12);

    // Transpose CSV test (samples as rows, taxa as columns).
    let tp = dir.join("samples_rows.csv");
    fs::write(&tp, "sample,T1,T2\nS1,10,20\nS2,5,0\n").unwrap();
    let ttab = CountTable::from_delimited(
        &tp,
        &TableLoadOptions {
            transpose: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(ttab.samples, vec!["S1", "S2"]);
    assert_eq!(ttab.taxa, vec!["T1", "T2"]);
    assert_eq!(ttab.sample_slice(0), &[10.0, 20.0]);
    assert_eq!(ttab.sample_slice(1), &[5.0, 0.0]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_two_group_indicator_mann_whitney() {
    let table = CountTable {
        taxa: vec!["OnlyA".into(), "OnlyB".into(), "Flat".into()],
        samples: (0..12).map(|i| format!("S{i}")).collect(),
        data: vec![
            100.0, 0.0, 50.0,
            110.0, 0.0, 48.0,
            95.0, 0.0, 52.0,
            105.0, 0.0, 49.0,
            120.0, 0.0, 51.0,
            90.0, 0.0, 50.0,
            0.0, 100.0, 50.0,
            0.0, 115.0, 49.0,
            0.0, 95.0, 51.0,
            0.0, 105.0, 50.0,
            0.0, 110.0, 48.0,
            0.0, 90.0, 52.0,
        ],
    };
    let groups: Vec<String> = (0..12)
        .map(|i| if i < 6 { "A".to_string() } else { "B".to_string() })
        .collect();
    let res = run_indicator(&table, &groups, 999, 42, 0.5, ZeroMethod::Pseudocount, 2).unwrap();
    let row_a = res.taxa.iter().find(|r| r.taxon == "OnlyA").unwrap();
    let row_b = res.taxa.iter().find(|r| r.taxon == "OnlyB").unwrap();
    let row_f = res.taxa.iter().find(|r| r.taxon == "Flat").unwrap();
    assert_eq!(row_a.clr_test, "mann_whitney_u");
    assert!((row_a.indval - 1.0).abs() < 1e-12 && row_a.indval_padj < 0.01 && row_a.clr_padj < 0.01);
    assert!((row_b.indval - 1.0).abs() < 1e-12 && row_b.indval_padj < 0.01 && row_b.clr_padj < 0.01);
    assert!(row_f.indval_padj > 0.2);
}

#[test]
fn test_multiplicative_zero_replacement_default_delta() {
    // Sample A lacks t3/t4; B has them at high abundance; C has them at abundance 1.
    // Under default Martin-Fernandez multiplicative replacement (delta = 1/D^2), d(A, C) < d(A, B)
    // and d(A, B) is strictly positive (never collapsed to 0).
    let table = CountTable {
        taxa: vec!["t1".into(), "t2".into(), "t3".into(), "t4".into(), "t5".into(), "t6".into()],
        samples: vec!["A".into(), "B".into(), "C".into()],
        data: vec![
            100.0, 50.0, 0.0, 0.0, 25.0, 25.0,
            100.0, 50.0, 100.0, 100.0, 25.0, 25.0,
            100.0, 50.0, 1.0, 1.0, 25.0, 25.0,
        ],
    };
    let dm = compute_beta_matrix(
        &table,
        &BetaConfig {
            metric: BetaMetric::Aitchison,
            zero_method: ZeroMethod::Multiplicative,
            ..Default::default()
        },
    );
    let dab = dm.get(0, 1);
    let dac = dm.get(0, 2);
    assert!(dab > 3.0, "d(A, B) must be large, got {dab}");
    assert!(dac < dab, "d(A, C) ({dac}) must be smaller than d(A, B) ({dab})");
}

#[test]
fn test_distance_matrix_from_tsv_aligns_reordered_rows_and_rejects_mismatch() {
    let dir = temp_test_dir("dist_row_labels");
    let orig = DistanceMatrix {
        samples: vec!["S1".into(), "S2".into(), "S3".into(), "S4".into()],
        values: vec![
            0.0, 0.1, 0.6, 0.8,
            0.1, 0.0, 0.5, 0.7,
            0.6, 0.5, 0.0, 0.2,
            0.8, 0.7, 0.2, 0.0,
        ],
    };
    // Write with rows reversed relative to the header.
    let rev_path = dir.join("rev.tsv");
    let mut txt = String::from("sample\tS1\tS2\tS3\tS4\n");
    for i in (0..4).rev() {
        txt.push_str(&orig.samples[i]);
        for j in 0..4 {
            txt.push_str(&format!("\t{:.6}", orig.get(i, j)));
        }
        txt.push('\n');
    }
    fs::write(&rev_path, &txt).unwrap();

    let loaded = DistanceMatrix::from_tsv(&rev_path).unwrap();
    assert_eq!(loaded.samples, orig.samples);
    for i in 0..4 {
        for j in 0..4 {
            assert!((loaded.get(i, j) - orig.get(i, j)).abs() < 1e-12);
        }
    }

    // Row label missing from header must return Err.
    let bad_path = dir.join("bad.tsv");
    fs::write(&bad_path, "sample\tS1\tS2\nS1\t0.0\t0.3\nUNKNOWN\t0.3\t0.0\n").unwrap();
    assert!(DistanceMatrix::from_tsv(&bad_path).is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_alpha_non_integer_and_chao1_f1_eq_1_and_negative_rejection() {
    // 1. Relative-abundance input: proportion indices computed, count-only estimators are None.
    let rel = vec![0.4, 0.3, 0.15, 0.08, 0.05, 0.02];
    let r_rel = compute_alpha_sample("rel", &rel);
    assert!(!r_rel.is_integer_counts);
    assert_eq!(r_rel.observed_richness, 6);
    assert!(r_rel.shannon_ln > 1.0);
    assert!(r_rel.chao1.is_none());
    assert!(r_rel.chao1_var.is_none());
    assert!(r_rel.ace.is_none());
    assert!(r_rel.fisher_alpha.is_none());
    assert!(r_rel.goods_coverage.is_none());

    // 2. Integer counts with f1 = 1, f2 = 1: Chao1 variance = 1/(4*(1+1)^2) = 0.0625 and non-collapsed CI.
    let cnt = vec![10.0, 5.0, 2.0, 1.0];
    let r_cnt = compute_alpha_sample("cnt", &cnt);
    assert!(r_cnt.is_integer_counts);
    assert_eq!(r_cnt.singletons_f1, 1);
    assert_eq!(r_cnt.doubletons_f2, 1);
    assert!((r_cnt.chao1.unwrap() - 4.0).abs() < 1e-12);
    assert!((r_cnt.chao1_var.unwrap() - 0.0625).abs() < 1e-12);
    assert!(r_cnt.chao1_ci_high.unwrap() > r_cnt.chao1_ci_low.unwrap());

    // 3. Negative abundance in input table is rejected instead of silently clamped to 0.
    let dir = temp_test_dir("neg_abund");
    let p = dir.join("neg.tsv");
    fs::write(&p, "taxon\tS1\tS2\nT1\t10\t-2.5\n").unwrap();
    assert!(CountTable::from_delimited(&p, &TableLoadOptions::default()).is_err());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_mann_whitney_exact_small_sample_pvalues() {
    // 3 vs 3 completely separated: exact two-sided p = 2 / C(6,3) = 0.100 (normal approx gave 0.081).
    let vals_3v3 = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let grp_3v3 = [0, 0, 0, 1, 1, 1];
    let (u3, p3) = mann_whitney_u(&vals_3v3, &grp_3v3);
    assert!((u3 - 9.0).abs() < 1e-12);
    assert!((p3 - 0.10).abs() < 1e-12, "3v3 exact p must be 0.10, got {p3}");

    // 6 vs 6 with U = 10: exact two-sided p = 2 * pwilcox(10, 6, 6) = 0.24025974...
    let vals_6v6 = [1.0, 3.0, 4.0, 7.0, 8.0, 12.0, 2.0, 5.0, 6.0, 9.0, 10.0, 11.0];
    let grp_6v6 = [0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1];
    let (_, p6) = mann_whitney_u(&vals_6v6, &grp_6v6);
    // Count U1 explicitly: rank sum of group 1 = 2+5+6+9+10+11 = 43 -> U1 = 43 - 21 = 22 (sym 36-22 = 14)
    // Verify against exact C(12,6) = 924: 2 * pwilcox(14, 6, 6) = 2 * 272 / 924 = 0.58874458874...
    assert!((p6 - 544.0 / 924.0).abs() < 1e-12, "6v6 exact p mismatch: got {p6}");
}

#[test]
fn test_permanova_nan_rejection_scale_invariance_and_infinite_dispersion_ties() {
    let make_abs_dist = |vals: &[f64], scale: f64| -> DistanceMatrix {
        let n = vals.len();
        let samples = (0..n).map(|i| format!("id{i}")).collect();
        let mut values = vec![0.0_f64; n * n];
        for i in 0..n {
            for j in 0..n {
                values[i * n + j] = scale * (vals[i] - vals[j]).abs();
            }
        }
        DistanceMatrix { samples, values }
    };

    // 1. Scale invariance across 1e-8 rescaling.
    let vals8: Vec<f64> = (0..8).map(|i| i as f64).collect();
    let groups8: Vec<String> = (0..8).map(|i| if i < 4 { "0".into() } else { "1".into() }).collect();
    let dm_unit = make_abs_dist(&vals8, 1.0);
    let dm_scaled = make_abs_dist(&vals8, 1e-8);
    let r_unit = run_permanova(&dm_unit, &groups8, None, 9999, 42, BetadisperCenter::SpatialMedian, 1).unwrap();
    let r_scaled = run_permanova(&dm_scaled, &groups8, None, 9999, 42, BetadisperCenter::SpatialMedian, 1).unwrap();
    assert!((r_unit.pseudo_f - r_scaled.pseudo_f).abs() < 1e-9);
    assert!((r_unit.r_squared - r_scaled.r_squared).abs() < 1e-12);
    assert_eq!(r_unit.n_perm_ge_obs, r_scaled.n_perm_ge_obs);
    assert_eq!(r_unit.p_value.to_bits(), r_scaled.p_value.to_bits());
    assert_eq!(
        r_unit.betadisper_p_perm.to_bits(),
        r_scaled.betadisper_p_perm.to_bits()
    );
    assert_eq!(r_unit.diagnostic, r_scaled.diagnostic);

    // 2. Non-finite distances are rejected both at TSV parse and in `run_permanova`.
    let mut dm_nan = dm_unit.clone();
    dm_nan.values[1] = f64::NAN;
    dm_nan.values[8] = f64::NAN;
    assert!(run_permanova(&dm_nan, &groups8, None, 999, 42, BetadisperCenter::SpatialMedian, 1).is_err());

    let dir = temp_test_dir("nan_dist");
    let nan_path = dir.join("nan.tsv");
    fs::write(&nan_path, "sample\ta\tb\na\t0\tNaN\nb\tNaN\t0\n").unwrap();
    assert!(DistanceMatrix::from_tsv(&nan_path).is_err());
    let _ = fs::remove_dir_all(&dir);

    // 3. Infinite observed betadisper F counts exact infinite ties (exact tail 2/6 = 1/3).
    let dm_disp = make_abs_dist(&[0.0, 1.0, 3.0, 5.0], 1.0);
    let groups4: Vec<String> = vec!["0".into(), "0".into(), "1".into(), "1".into()];
    let r_disp = run_permanova(&dm_disp, &groups4, None, 9999, 42, BetadisperCenter::SpatialMedian, 1).unwrap();
    assert!(r_disp.betadisper_f.is_infinite() && r_disp.betadisper_f.is_sign_positive());
    assert!(
        (r_disp.betadisper_p_perm - (1.0 / 3.0)).abs() < 0.02,
        "expected betadisper_p_perm near 1/3, got {}",
        r_disp.betadisper_p_perm
    );
    assert_eq!(r_disp.betadisper_p_anova, 0.0);
    assert_eq!(r_disp.diagnostic, "no_significant_difference");
}
