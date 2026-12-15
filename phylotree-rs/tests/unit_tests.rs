//! Comprehensive unit and integration tests for `phylotree-rs`.

use phylotree_rs::genome::{pairwise_genome_distances, sketch_contig, GenomeConfig, GenomeSketch};
use phylotree_rs::io::DistanceMatrix;
use phylotree_rs::msa::{run_bootstrap, Alignment, Alphabet, DistanceModel};
use phylotree_rs::newick::{parse_newick, render_ascii, to_newick};
use phylotree_rs::rf::{is_monophyletic_clade, robinson_foulds};
use phylotree_rs::tree::{BuildMethod, RootMode, Tree};

/// Deterministic SplitMix64 PRNG for test simulation.
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
}

/// Builds a synthetic ultrametric ground-truth binary tree with 16 leaves.
fn make_ultrametric_truth() -> Tree {
    let nwk = "((((T01:0.05,T02:0.05):0.05,(T03:0.05,T04:0.05):0.05):0.10,\
               ((T05:0.05,T06:0.05):0.05,(T07:0.05,T08:0.05):0.05):0.10):0.15,\
               (((T09:0.05,T10:0.05):0.05,(T11:0.05,T12:0.05):0.05):0.10,\
               ((T13:0.05,T14:0.05):0.05,(T15:0.05,T16:0.05):0.05):0.10):0.15);";
    parse_newick(nwk).expect("parse ultrametric truth")
}

/// Builds a synthetic non-ultrametric (heterogeneous branch lengths) ground-truth tree with 12 leaves.
fn make_non_ultrametric_truth() -> Tree {
    let nwk = "(((A:0.012,B:0.185):0.074,(C:0.241,D:0.033):0.119):0.095,\
               ((E:0.062,(F:0.019,G:0.088):0.143):0.051,\
               ((H:0.310,I:0.045):0.082,(J:0.027,(K:0.155,L:0.071):0.064):0.108):0.039):0.127);";
    parse_newick(nwk).expect("parse non-ultrametric truth")
}

#[test]
fn bionj_exact_ultrametric_and_non_ultrametric_recovery() {
    for (label, truth) in [
        ("ultrametric", make_ultrametric_truth()),
        ("non-ultrametric", make_non_ultrametric_truth()),
    ] {
        let dm = truth.patristic_matrix();
        for method in [BuildMethod::BioNj, BuildMethod::Nj] {
            let mut rec = Tree::build_distance_tree(&dm, method);
            let bme_before = rec.pauplin_bme_length(&dm);
            let stats = rec.bme_nni_refine(&dm);

            // On an exact additive matrix, Pauplin BME length equals sum of true branch lengths.
            assert!(
                (bme_before - stats.initial_length).abs() < 1e-10,
                "{}: Pauplin BME {:.12} vs DP BME {:.12}",
                label,
                bme_before,
                stats.initial_length
            );
            assert_eq!(
                stats.nni_swaps, 0,
                "{}: exact additive tree should need 0 NNI swaps",
                label
            );

            let rf = robinson_foulds(&truth, &rec).expect("RF calculation");
            assert_eq!(
                rf.rf_distance, 0,
                "{} ({:?}): expected RF=0, got RF={}",
                label, method, rf.rf_distance
            );
            assert!(
                rf.shared_branch_mae < 1e-6,
                "{} ({:?}): expected branch MAE < 1e-6, got {:.3e}",
                label,
                method,
                rf.shared_branch_mae
            );
        }
    }
}

#[test]
fn bme_nni_improves_noisy_and_perturbed_trees() {
    let truth = make_non_ultrametric_truth();
    let base_dm = truth.patristic_matrix();
    let n = base_dm.n();

    // Perturb distances with structured noise so BioNJ starts slightly away from BME optimum,
    // and also test a deliberately swapped starting topology on the noisy matrix.
    let mut rng = Rng::new(20261211);
    let mut noisy = base_dm.clone();
    for i in 0..n {
        for j in (i + 1)..n {
            let eps = (rng.next_f64() - 0.5) * 0.22;
            let v = (base_dm.get(i, j) + eps).max(0.005);
            noisy.set_sym(i, j, v);
        }
    }

    // Create a deliberately scrambled tree over the exact same taxa (`0..n`), then run BME-NNI.
    let mut scrambled_dm = noisy.clone();
    // Perturb heavily to get a poor initial BioNJ topology.
    for i in 0..n {
        for j in (i + 1)..n {
            scrambled_dm.set_sym(i, j, 0.5 + rng.next_f64());
        }
    }
    let mut tree = Tree::build_distance_tree(&scrambled_dm, BuildMethod::BioNj);
    let pauplin_before = tree.pauplin_bme_length(&noisy);
    let stats = tree.bme_nni_refine(&noisy);
    let pauplin_after = tree.pauplin_bme_length(&noisy);

    assert!(
        (pauplin_before - stats.initial_length).abs() < 1e-9,
        "DP BME initial {:.10} must match Pauplin {:.10}",
        stats.initial_length,
        pauplin_before
    );
    assert!(
        (pauplin_after - stats.final_length).abs() < 1e-9,
        "DP BME final {:.10} must match Pauplin {:.10}",
        stats.final_length,
        pauplin_after
    );
    assert!(stats.nni_swaps > 0, "expected BME-NNI to perform improving swaps");
    assert!(
        stats.final_length < stats.initial_length - 1e-4,
        "BME-NNI must strictly shorten BME tree length ({:.6} -> {:.6})",
        stats.initial_length,
        stats.final_length
    );

    // Also verify BME-NNI on exact additive distances recovers RF = 0 from a wrong initial tree!
    let mut wrong = Tree::build_distance_tree(&scrambled_dm, BuildMethod::BioNj);
    let stats_exact = wrong.bme_nni_refine(&base_dm);
    assert!(stats_exact.nni_swaps > 0);
    assert!(stats_exact.final_length < stats_exact.initial_length);
    let rf = robinson_foulds(&truth, &wrong).expect("RF after NNI");
    assert_eq!(rf.rf_distance, 0, "BME-NNI should climb to exact additive truth (RF=0)");
}

/// Simulates DNA or protein sequences evolving down a rooted tree under Jukes-Cantor or Poisson substitution.
fn simulate_msa_on_tree(tree: &Tree, seq_len: usize, is_dna: bool, seed: u64) -> (Vec<String>, Vec<Vec<u8>>) {
    let alphabet: &[u8] = if is_dna {
        b"ACGT"
    } else {
        b"ARNDCQEGHILKMFPSTWYV"
    };
    let k = alphabet.len();
    let mut rng = Rng::new(seed);
    let m = tree.nodes.len();
    let mut node_seqs: Vec<Vec<u8>> = vec![Vec::new(); m];

    // Generate random root sequence.
    let mut root_seq = Vec::with_capacity(seq_len);
    for _ in 0..seq_len {
        root_seq.push(alphabet[(rng.next_u64() as usize) % k]);
    }
    node_seqs[tree.root] = root_seq;

    let mut stack = vec![(tree.root, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        let parent_seq = node_seqs[u].clone();
        for e in &tree.nodes[u].neighbors {
            if e.to != p {
                // Probability of state change along branch length `e.len` under symmetric CTMC:
                // p_change = ((k - 1) / k) * (1 - exp(-k / (k - 1) * len))
                let kf = k as f64;
                let p_change = ((kf - 1.0) / kf) * (1.0 - (-(kf / (kf - 1.0)) * e.len).exp());
                let mut child_seq = Vec::with_capacity(seq_len);
                for &base in &parent_seq {
                    if rng.next_f64() < p_change {
                        let mut next_b = alphabet[(rng.next_u64() as usize) % k];
                        while next_b == base {
                            next_b = alphabet[(rng.next_u64() as usize) % k];
                        }
                        child_seq.push(next_b);
                    } else {
                        child_seq.push(base);
                    }
                }
                node_seqs[e.to] = child_seq;
                stack.push((e.to, u));
            }
        }
    }

    let mut names = Vec::new();
    let mut seqs = Vec::new();
    for id in tree.leaf_ids() {
        names.push(tree.nodes[id].name.clone().unwrap());
        seqs.push(node_seqs[id].clone());
    }
    (names, seqs)
}

#[test]
fn msa_models_and_bootstrap_support_high_on_well_supported_clades() {
    let truth_nwk = "(((A1:0.06,A2:0.06):0.18,(B1:0.06,B2:0.06):0.18):0.25,\
                      ((C1:0.06,C2:0.06):0.18,(D1:0.06,D2:0.06):0.18):0.25);";
    let truth = parse_newick(truth_nwk).unwrap();

    // 1. Protein MSA with Poisson, BLOSUM62, and reversible BLOSUM-WAG + 100 bootstraps.
    let (names, mut seqs) = simulate_msa_on_tree(&truth, 600, false, 777);
    // Inject 10 gap-heavy columns (75% gaps) to test `--max-gap 0.5` filtering.
    for (i, s) in seqs.iter_mut().enumerate() {
        for _ in 0..10 {
            s.push(if i < 6 { b'-' } else { b'A' });
        }
    }
    let aln = Alignment::from_raw(names, seqs, Alphabet::Auto, 0.5).unwrap();
    assert_eq!(aln.alphabet, Alphabet::Protein);
    assert_eq!(aln.raw_columns, 610);
    assert_eq!(aln.kept_columns, 600);

    for model in [DistanceModel::Poisson, DistanceModel::Blosum, DistanceModel::Wag] {
        let dm = aln.distance_matrix(model, 2);
        let mut tree = Tree::build_distance_tree(&dm, BuildMethod::BioNj);
        tree.bme_nni_refine(&dm);
        let rf = robinson_foulds(&truth, &tree).unwrap();
        assert_eq!(rf.rf_distance, 0, "protein model {:?} should recover truth RF=0", model);
    }

    let dm_prot = aln.distance_matrix(DistanceModel::Poisson, 2);
    let mut bs_tree = Tree::build_distance_tree(&dm_prot, BuildMethod::BioNj);
    bs_tree.bme_nni_refine(&dm_prot);
    run_bootstrap(&aln, &mut bs_tree, DistanceModel::Poisson, BuildMethod::BioNj, true, 100, 2, 42)
        .unwrap();
    let mean_bs = bs_tree.mean_bootstrap_support().expect("bootstrap support present");
    assert!(
        mean_bs >= 0.95,
        "expected mean bootstrap support >= 0.95 on strong clades, got {:.3}",
        mean_bs
    );

    // 2. DNA MSA with Jukes-Cantor & Kimura-2P.
    let (dna_names, dna_seqs) = simulate_msa_on_tree(&truth, 1000, true, 999);
    let dna_aln = Alignment::from_raw(dna_names, dna_seqs, Alphabet::Auto, 0.5).unwrap();
    assert_eq!(dna_aln.alphabet, Alphabet::Dna);
    for model in [DistanceModel::JukesCantor, DistanceModel::Kimura2P] {
        let dm = dna_aln.distance_matrix(model, 2);
        let mut tree = Tree::build_distance_tree(&dm, BuildMethod::BioNj);
        tree.bme_nni_refine(&dm);
        let rf = robinson_foulds(&truth, &tree).unwrap();
        assert_eq!(rf.rf_distance, 0, "DNA model {:?} should recover truth RF=0", model);
    }
}

#[test]
fn midpoint_and_outgroup_rooting_balance() {
    let truth = make_non_ultrametric_truth();
    let dm = truth.patristic_matrix();
    let mut tree = Tree::build_distance_tree(&dm, BuildMethod::BioNj);
    let diam = tree.diameter();
    tree.apply_rooting(&RootMode::Midpoint).unwrap();
    assert!(tree.is_rooted);
    assert_eq!(tree.nodes[tree.root].neighbors.len(), 2);

    // Verify max root-to-tip in left subtree equals max root-to-tip in right subtree (= diam / 2).
    let left_edge = &tree.nodes[tree.root].neighbors[0];
    let right_edge = &tree.nodes[tree.root].neighbors[1];
    let max_in_sub = |start: usize, init_len: f64| -> f64 {
        let mut best = 0.0f64;
        let mut stack = vec![(start, tree.root, init_len)];
        while let Some((u, p, d)) = stack.pop() {
            if tree.is_leaf(u) && d > best {
                best = d;
            }
            for e in &tree.nodes[u].neighbors {
                if e.to != p {
                    stack.push((e.to, u, d + e.len));
                }
            }
        }
        best
    };
    let max_left = max_in_sub(left_edge.to, left_edge.len);
    let max_right = max_in_sub(right_edge.to, right_edge.len);
    assert!(
        (max_left - max_right).abs() < 1e-9,
        "midpoint root must balance longest paths: left={:.9}, right={:.9}",
        max_left,
        max_right
    );
    assert!((max_left - 0.5 * diam).abs() < 1e-9);

    // Outgroup rooting on taxon "A" places "A" directly adjacent to root.
    tree.apply_rooting(&RootMode::Outgroup("A".to_string())).unwrap();
    assert!(tree.is_rooted);
    let root_children: Vec<Option<&str>> = tree.nodes[tree.root]
        .neighbors
        .iter()
        .map(|e| tree.nodes[e.to].name.as_deref())
        .collect();
    assert!(root_children.contains(&Some("A")));
}

#[test]
fn newick_roundtrip_ascii_and_rf_child_permutation_invariance() {
    let nwk1 = "(((Alpha:0.12345678,Beta:0.23456789)0.97:0.05000000,(Gamma:0.30000000,Delta:0.15000000)0.88:0.08000000)1.00:0.10000000,(Epsilon:0.22000000,'Zeta sp.':0.18000000)0.95:0.12000000);";
    // Same topology and branch lengths with permuted child ordering and different rooting!
    let nwk2 = "('Zeta sp.':0.18000000,Epsilon:0.22000000,((Delta:0.15000000,Gamma:0.30000000)0.88:0.08000000,(Beta:0.23456789,Alpha:0.12345678)0.97:0.05000000)1.00:0.22000000);";
    // Different topology (swaps Beta and Gamma).
    let nwk3 = "(((Alpha:0.12345678,Gamma:0.30000000):0.05000000,(Beta:0.23456789,Delta:0.15000000):0.08000000):0.10000000,(Epsilon:0.22000000,'Zeta sp.':0.18000000):0.12000000);";

    let t1 = parse_newick(nwk1).unwrap();
    let serialized = to_newick(&t1);
    let t1_rt = parse_newick(&serialized).unwrap();
    let rf_rt = robinson_foulds(&t1, &t1_rt).unwrap();
    assert_eq!(rf_rt.rf_distance, 0);
    assert!(rf_rt.weighted_rf < 1e-7);

    let t2 = parse_newick(nwk2).unwrap();
    let rf_perm = robinson_foulds(&t1, &t2).unwrap();
    assert_eq!(
        rf_perm.rf_distance, 0,
        "permuted child order & rerooting must yield RF=0"
    );
    assert!(rf_perm.weighted_rf < 1e-7);

    let t3 = parse_newick(nwk3).unwrap();
    let rf_diff = robinson_foulds(&t1, &t3).unwrap();
    assert_eq!(rf_diff.rf_distance, 4, "single swap changes 2 splits in each tree => RF=4");
    assert!(rf_diff.normalized_rf > 0.0);

    // Monophyly helper check and ASCII renderer check.
    assert!(is_monophyletic_clade(&t1, &["Alpha", "Beta"]));
    assert!(is_monophyletic_clade(&t1, &["Alpha", "Beta", "Gamma", "Delta"]));
    assert!(!is_monophyletic_clade(&t1, &["Alpha", "Gamma"]));

    let ascii = render_ascii(&t1);
    assert!(ascii.contains("Alpha"));
    assert!(ascii.contains("Zeta sp."));
    assert!(ascii.contains("0.97"));
}

#[test]
fn distance_matrix_formats_roundtrip() {
    let dir = std::env::temp_dir().join("phylotree_rs_test_dm");
    std::fs::create_dir_all(&dir).unwrap();

    // 1. PHYLIP square
    let phylip_sq = dir.join("sq.phylip");
    std::fs::write(
        &phylip_sq,
        "4\nA 0.0 0.2 0.5 0.6\nB 0.2 0.0 0.5 0.6\nC 0.5 0.5 0.0 0.3\nD 0.6 0.6 0.3 0.0\n",
    )
    .unwrap();
    let dm1 = DistanceMatrix::read_auto(&phylip_sq).unwrap();
    assert_eq!(dm1.n(), 4);
    assert!((dm1.get(0, 1) - 0.2).abs() < 1e-9);
    assert!((dm1.get(2, 3) - 0.3).abs() < 1e-9);

    // 2. PHYLIP lower-triangular
    let phylip_lt = dir.join("lt.phylip");
    std::fs::write(&phylip_lt, "4\nA\nB 0.2\nC 0.5 0.5\nD 0.6 0.6 0.3\n").unwrap();
    let dm2 = DistanceMatrix::read_auto(&phylip_lt).unwrap();
    assert_eq!(dm2.n(), 4);
    assert!((dm2.get(0, 3) - 0.6).abs() < 1e-9);

    // 3. Square TSV write + read roundtrip
    let tsv_sq = dir.join("sq.tsv");
    dm1.write_tsv(&tsv_sq).unwrap();
    let dm3 = DistanceMatrix::read_auto(&tsv_sq).unwrap();
    assert_eq!(dm3.n(), 4);
    assert!((dm3.get(1, 3) - 0.6).abs() < 1e-6);

    // 4. sketch-rs dist TSV format
    let sketch_tsv = dir.join("sketch_dist.tsv");
    std::fs::write(
        &sketch_tsv,
        "genome_a\tgenome_b\tjaccard\tcontainment_ab\tcontainment_ba\tmax_containment\tmash_ani\tcontainment_ani\tshared_hashes\thashes_a\thashes_b\n\
         G1\tG2\t0.80\t0.85\t0.85\t0.85\t99.00\t99.20\t1000\t1100\t1100\n\
         G1\tG3\t0.10\t0.15\t0.15\t0.15\t88.00\t89.00\t100\t1100\t1100\n\
         G2\tG3\t0.10\t0.15\t0.15\t0.15\t88.50\t89.20\t105\t1100\t1100\n",
    )
    .unwrap();
    let dm4 = DistanceMatrix::read_auto(&sketch_tsv).unwrap();
    assert_eq!(dm4.n(), 3);
    assert!((dm4.get(0, 1) - 0.01).abs() < 1e-6);
    assert!((dm4.get(0, 2) - 0.12).abs() < 1e-6);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn dual_dna_and_protein_genome_sketching_recovers_clades() {
    // Generate synthetic coding-rich genomes on a 4-taxon tree ((A1, A2), (B1, B2))
    // where A1/A2 share 97% DNA identity, B1/B2 share 96% DNA identity, and A vs B share ~70% DNA
    // (preserving most synonymous codons so 6-frame reduced-AA AAI signal is strong!).
    let mut rng = Rng::new(1337);
    let sense_codons: [&[u8; 3]; 16] = [
        b"GCT", b"GCC", b"GAT", b"GAC", b"GAA", b"GAG", b"TTT", b"TTC",
        b"GGT", b"GGC", b"ATT", b"ATC", b"CTG", b"TTG", b"AAA", b"AAG",
    ];
    let n_codons = 4000;
    let mut ancestor = Vec::with_capacity(n_codons * 3);
    for _ in 0..n_codons {
        ancestor.extend_from_slice(sense_codons[(rng.next_u64() as usize) % sense_codons.len()]);
    }

    let mutate = |seq: &[u8], rate: f64, rng: &mut Rng| -> Vec<u8> {
        let bases = b"ACGT";
        let mut out = seq.to_vec();
        for b in &mut out {
            if rng.next_f64() < rate {
                let mut nb = bases[(rng.next_u64() as usize) % 4];
                while nb == *b {
                    nb = bases[(rng.next_u64() as usize) % 4];
                }
                *b = nb;
            }
        }
        out
    };

    let clade_a = mutate(&ancestor, 0.10, &mut rng);
    let clade_b = mutate(&ancestor, 0.10, &mut rng);
    let g_a1 = mutate(&clade_a, 0.015, &mut rng);
    let g_a2 = mutate(&clade_a, 0.015, &mut rng);
    let g_b1 = mutate(&clade_b, 0.02, &mut rng);
    let g_b2 = mutate(&clade_b, 0.02, &mut rng);

    let cfg = GenomeConfig {
        dna_k: 21,
        dna_scale: 10,
        aa_k: 8,
        aa_scale: 5,
        min_orf_aa: 30,
        threads: 2,
    };

    let make_sketch = |name: &str, seq: &[u8]| -> GenomeSketch {
        let mut dna = Vec::new();
        let mut aa = Vec::new();
        let mut buf = Vec::new();
        sketch_contig(seq, &cfg, &mut dna, &mut aa, &mut buf);
        dna.sort_unstable();
        dna.dedup();
        aa.sort_unstable();
        aa.dedup();
        GenomeSketch {
            name: name.to_string(),
            bp: seq.len() as u64,
            dna_hashes: dna,
            aa_hashes: aa,
        }
    };

    let sketches = vec![
        make_sketch("A1", &g_a1),
        make_sketch("A2", &g_a2),
        make_sketch("B1", &g_b1),
        make_sketch("B2", &g_b2),
    ];
    let dm = pairwise_genome_distances(&sketches, &cfg);
    assert!(dm.get(0, 1) < dm.get(0, 2));
    assert!(dm.get(2, 3) < dm.get(1, 2));

    let mut tree = Tree::build_distance_tree(&dm, BuildMethod::BioNj);
    tree.bme_nni_refine(&dm);
    assert!(is_monophyletic_clade(&tree, &["A1", "A2"]));
    assert!(is_monophyletic_clade(&tree, &["B1", "B2"]));
}

#[test]
fn bootstrap_replicates_are_independent_and_seed_stable() {
    // 16-taxon ultrametric tree with short internal branches and 120 DNA sites so several clades
    // have genuinely intermediate bootstrap support (0.2..0.85), making seed instability obvious.
    let truth = make_ultrametric_truth();
    let (names, seqs) = simulate_msa_on_tree(&truth, 120, true, 202601);
    let aln = Alignment::from_raw(names, seqs, Alphabet::Dna, 1.0).unwrap();
    let dm = aln.distance_matrix(DistanceModel::JukesCantor, 1);
    let ref_tree = Tree::build_distance_tree(&dm, BuildMethod::BioNj);

    let collect_supports = |tree: &Tree| -> Vec<f64> {
        let mut s = Vec::new();
        for (u, node) in tree.nodes.iter().enumerate() {
            for e in &node.neighbors {
                if u < e.to && !tree.is_leaf(u) && !tree.is_leaf(e.to) {
                    s.push(e.support.unwrap_or(0.0));
                }
            }
        }
        s
    };

    let n_seeds = 6usize;
    let n_reps = 120usize;
    let mut per_seed: Vec<Vec<f64>> = Vec::with_capacity(n_seeds);
    for seed in 1..=(n_seeds as u64) {
        let mut t = ref_tree.clone();
        run_bootstrap(
            &aln,
            &mut t,
            DistanceModel::JukesCantor,
            BuildMethod::BioNj,
            false,
            n_reps,
            2,
            seed * 101 + 7,
        )
        .unwrap();
        per_seed.push(collect_supports(&t));
    }

    let n_edges = per_seed[0].len();
    assert!(n_edges >= 10, "expected >= 10 internal edges, got {}", n_edges);

    let mut sds: Vec<f64> = Vec::with_capacity(n_edges);
    let mut intermediate_nodes = 0usize;
    for e_idx in 0..n_edges {
        let vals: Vec<f64> = per_seed.iter().map(|v| v[e_idx]).collect();
        let mean = vals.iter().sum::<f64>() / (n_seeds as f64);
        if mean > 0.15 && mean < 0.85 {
            intermediate_nodes += 1;
        }
        let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / ((n_seeds - 1) as f64);
        sds.push(var.sqrt());
    }
    assert!(
        intermediate_nodes >= 2,
        "test alignment should have intermediate-support clades to exercise bootstrap variance"
    );

    sds.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median_sd = sds[sds.len() / 2];
    let max_sd = *sds.last().unwrap();
    // Binomial SD at B=120 is at most 0.5/sqrt(120) = 0.0456; sliding-window bug yields median SD ~0.27.
    assert!(
        median_sd < 0.075,
        "bootstrap median across-seed SD too high ({:.4}); replicates are not independent",
        median_sd
    );
    assert!(
        max_sd < 0.14,
        "bootstrap max across-seed SD too high ({:.4})",
        max_sd
    );
}

#[test]
fn square_tsv_header_alignment_and_mismatch_rejection() {
    let truth = make_non_ultrametric_truth();
    let dm = truth.patristic_matrix();
    let n = dm.n();

    let dir = std::env::temp_dir().join(format!(
        "phylotree_rs_test_header_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    // Write square TSV with rows in reversed order relative to the header.
    let mut rev_tsv = String::from("taxon");
    for name in &dm.names {
        rev_tsv.push('\t');
        rev_tsv.push_str(name);
    }
    rev_tsv.push('\n');
    for i in (0..n).rev() {
        rev_tsv.push_str(&dm.names[i]);
        for j in 0..n {
            rev_tsv.push_str(&format!("\t{:.8}", dm.get(i, j)));
        }
        rev_tsv.push('\n');
    }
    let rev_path = dir.join("rev.dist.tsv");
    std::fs::write(&rev_path, &rev_tsv).unwrap();

    let loaded = DistanceMatrix::read_auto(&rev_path).unwrap();
    assert_eq!(loaded.names, dm.names);
    for i in 0..n {
        for j in 0..n {
            assert!(
                (loaded.get(i, j) - dm.get(i, j)).abs() < 1e-7,
                "mismatch at ({}, {}): got {}, expected {}",
                i,
                j,
                loaded.get(i, j),
                dm.get(i, j)
            );
        }
    }
    let t_orig = Tree::build_distance_tree(&dm, BuildMethod::BioNj);
    let t_rev = Tree::build_distance_tree(&loaded, BuildMethod::BioNj);
    let rf = robinson_foulds(&t_orig, &t_rev).unwrap();
    assert_eq!(rf.rf_distance, 0);

    // Mismatched row label not present in header must return Err.
    let bad_path = dir.join("bad.dist.tsv");
    std::fs::write(&bad_path, "taxon\tA\tB\tC\nA\t0\t0.1\t0.2\nX\t0.1\t0\t0.3\nC\t0.2\t0.3\t0\n")
        .unwrap();
    assert!(DistanceMatrix::read_auto(&bad_path).is_err());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn protein_wag_and_scoredist_and_genome_mash_calibration() {
    // 1. Exact Whelan & Goldman (2001) WAG ML distance matches phangorn::dist.ml(model="WAG").
    let s1 = b"ARNDCQEGHILKMFPSTWYVARNDCQEGHILKMFPSTWYV".to_vec();
    let s2 = b"ARNDCQEGHILKMFPSTWYVSKNEEQEGHVLKIFPSTWYI".to_vec();
    let aln_pair = Alignment::from_raw(
        vec!["A".to_string(), "B".to_string()],
        vec![s1, s2],
        Alphabet::Protein,
        1.0,
    )
    .unwrap();
    let dm_wag_pair = aln_pair.distance_matrix(DistanceModel::Wag, 1);
    let wag_d = dm_wag_pair.get(0, 1);
    let expected_wag = 0.20297501_f64;
    assert!(
        (wag_d - expected_wag).abs() < 1e-4,
        "WAG ML distance mismatch: got {:.8}, expected {:.8}",
        wag_d,
        expected_wag
    );

    // 2. BLOSUM62 Scoredist includes the 1.337 Sonnhammer & Hollich calibration factor
    // (uncalibrated -ln(frac) on this pair is ~0.1024; with 1.337 calibration it is ~0.1369).
    let dm_blo_pair = aln_pair.distance_matrix(DistanceModel::Blosum, 1);
    let blo_d = dm_blo_pair.get(0, 1);
    assert!(
        (blo_d - 0.1369).abs() < 0.005,
        "BLOSUM62 Scoredist should apply the 1.337 calibration factor (~0.1369), got {:.4}",
        blo_d
    );

    // 3. Verify from-genomes distance matches nucleotide substitution rate at close divergence (~0.02).
    let mut rng = Rng::new(98765);
    let bases = b"ACGT";
    let genome_len = 150_000usize;
    let mut g0 = Vec::with_capacity(genome_len);
    for _ in 0..genome_len {
        g0.push(bases[(rng.next_u64() as usize) % 4]);
    }
    let mut g1 = g0.clone();
    for b in &mut g1 {
        if rng.next_f64() < 0.02 {
            let mut nb = bases[(rng.next_u64() as usize) % 4];
            while nb == *b {
                nb = bases[(rng.next_u64() as usize) % 4];
            }
            *b = nb;
        }
    }
    let cfg = GenomeConfig {
        dna_k: 21,
        dna_scale: 100,
        aa_k: 12,
        aa_scale: 25,
        min_orf_aa: 60,
        threads: 1,
    };
    let make_sk = |name: &str, seq: &[u8]| -> GenomeSketch {
        let mut dna = Vec::new();
        let mut aa = Vec::new();
        let mut buf = Vec::new();
        sketch_contig(seq, &cfg, &mut dna, &mut aa, &mut buf);
        dna.sort_unstable();
        dna.dedup();
        aa.sort_unstable();
        aa.dedup();
        GenomeSketch {
            name: name.to_string(),
            bp: seq.len() as u64,
            dna_hashes: dna,
            aa_hashes: aa,
        }
    };
    let gdm = pairwise_genome_distances(&[make_sk("G0", &g0), make_sk("G1", &g1)], &cfg);
    let d01 = gdm.get(0, 1);
    assert!(
        (0.015..=0.026).contains(&d01),
        "from-genomes distance at 2% substitution should be ~0.020, got {:.4}",
        d01
    );
}

#[test]
fn square_two_label_numeric_labels_and_incomplete_pairwise_rejection() {
    let dir = std::env::temp_dir().join(format!("phylotree_rs_test_4b_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    // 1. Two-label square TSV with header must not be misread as 3-column pairwise.
    let sq2 = dir.join("sq2.tsv");
    std::fs::write(&sq2, "taxon\tA\tB\nA\t0\t2\nB\t2\t0\n").unwrap();
    let dm2 = DistanceMatrix::read_auto(&sq2).unwrap();
    assert_eq!(dm2.names, vec!["A", "B"]);
    assert!((dm2.get(0, 1) - 2.0).abs() < 1e-12);

    // 2. Headerless two-label square TSV is also recognized cleanly.
    let sq2_nohdr = dir.join("sq2_nohdr.tsv");
    std::fs::write(&sq2_nohdr, "A\t0\t2\nB\t2\t0\n").unwrap();
    let dm2_nh = DistanceMatrix::read_auto(&sq2_nohdr).unwrap();
    assert_eq!(dm2_nh.names, vec!["A", "B"]);
    assert!((dm2_nh.get(0, 1) - 2.0).abs() < 1e-12);

    // 3. Three-label square TSV with purely numeric taxon labels parses cleanly.
    let sq_num = dir.join("sq_num.tsv");
    std::fs::write(
        &sq_num,
        "taxon\t1\t2\t3\n1\t0\t0.1\t0.4\n2\t0.1\t0\t0.5\n3\t0.4\t0.5\t0\n",
    )
    .unwrap();
    let dm_num = DistanceMatrix::read_auto(&sq_num).unwrap();
    assert_eq!(dm_num.names, vec!["1", "2", "3"]);
    assert!((dm_num.get(0, 2) - 0.4).abs() < 1e-12);
    assert!((dm_num.get(1, 2) - 0.5).abs() < 1e-12);

    // 4. Complete 3-column pairwise TSV succeeds.
    let pw_ok = dir.join("pw_ok.tsv");
    std::fs::write(&pw_ok, "a\tb\td\nA\tB\t99\nB\tC\t100\nA\tC\t150\n").unwrap();
    let dm_ok = DistanceMatrix::read_auto(&pw_ok).unwrap();
    assert_eq!(dm_ok.names, vec!["A", "B", "C"]);
    assert!((dm_ok.get(0, 2) - 150.0).abs() < 1e-12);

    // 5. Incomplete 3-column pairwise TSV is rejected instead of silently filling 1.0.
    let pw_inc = dir.join("pw_inc.tsv");
    std::fs::write(&pw_inc, "a\tb\td\nA\tB\t99\nB\tC\t100\n").unwrap();
    let err = DistanceMatrix::read_auto(&pw_inc).unwrap_err();
    assert!(err.contains("incomplete") && err.contains("A") && err.contains("C"), "{err}");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn ml_refine_wag_improves_likelihood_and_recovers_perturbed_topology() {
    use phylotree_rs::ml::ml_refine_wag;

    // Construct an 8-taxon protein alignment with clear nested clade structure ((A,B),(C,D)) | ((E,F),(G,H)).
    let aa = b"ARNDCQEGHILKMFPSTWYV";
    let n_cols = 240usize;
    let mut seqs: Vec<Vec<u8>> = (0..8)
        .map(|_| (0..n_cols).map(|c| aa[(c * 7 + 3) % 20]).collect())
        .collect();
    // Apply clade-defining substitutions along internal splits.
    for c in 0..60 {
        // Split {0,1,2,3} vs {4,5,6,7}
        let alt = aa[((c * 7 + 3) + 5) % 20];
        for t in 4..8 {
            seqs[t][c] = alt;
        }
    }
    for c in 60..120 {
        // Split {0,1} vs rest
        let alt = aa[((c * 7 + 3) + 7) % 20];
        seqs[0][c] = alt;
        seqs[1][c] = alt;
    }
    for c in 120..180 {
        // Split {2,3} vs rest
        let alt = aa[((c * 7 + 3) + 11) % 20];
        seqs[2][c] = alt;
        seqs[3][c] = alt;
    }
    for c in 180..240 {
        // Split {4,5} vs {6,7}
        let alt = aa[((c * 7 + 3) + 13) % 20];
        seqs[4][c] = alt;
        seqs[5][c] = alt;
    }
    // Add modest tip-specific substitutions so all terminal branches are positive.
    for t in 0..8 {
        for k in 0..10 {
            let c = (t * 29 + k * 23) % n_cols;
            seqs[t][c] = aa[(c + t + 1) % 20];
        }
    }

    let dir = std::env::temp_dir().join("phylotree_test_ml_wag");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let msa_path = dir.join("clades8.faa");
    let mut fasta = String::new();
    for t in 0..8 {
        fasta.push_str(&format!(">T{}\n{}\n", t, std::str::from_utf8(&seqs[t]).unwrap()));
    }
    std::fs::write(&msa_path, fasta).unwrap();

    let aln = Alignment::from_fasta(&msa_path, Alphabet::Protein, 1.0).unwrap();
    let dm = aln.distance_matrix(DistanceModel::Wag, 2);
    let mut ref_tree = Tree::build_distance_tree(&dm, BuildMethod::BioNj);
    ref_tree.bme_nni_refine(&dm);

    // Deliberately scramble topology by building a wrong distance matrix (pairing 0 with 4, 2 with 6).
    let mut bad_dm = dm.clone();
    bad_dm.set(0, 4, 0.01);
    bad_dm.set(4, 0, 0.01);
    bad_dm.set(2, 6, 0.01);
    bad_dm.set(6, 2, 0.01);
    let mut tree = Tree::build_distance_tree(&bad_dm, BuildMethod::BioNj);
    let rf_before = robinson_foulds(&tree, &ref_tree).unwrap();
    assert!(rf_before.rf_distance > 0, "perturbed tree should differ before ML refinement");

    let stats = ml_refine_wag(&mut tree, &aln, 2);
    assert!(
        stats.final_ll > stats.initial_ll + 10.0,
        "ML refinement must improve log-likelihood: {} -> {}",
        stats.initial_ll,
        stats.final_ll
    );
    assert!(stats.nni_swaps > 0, "expected ML NNI swaps to repair perturbed tree");
    let rf_after = robinson_foulds(&tree, &ref_tree).unwrap();
    assert_eq!(
        rf_after.rf_distance, 0,
        "ML refinement should recover exact clade topology (rf_after={})",
        rf_after.rf_distance
    );

    let _ = std::fs::remove_dir_all(&dir);
}
