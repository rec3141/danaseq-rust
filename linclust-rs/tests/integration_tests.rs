//! Comprehensive unit and integration tests for `linclust-rs`.

use linclust_rs::align::{verify_pair_no_diag, CovMode, GotohWorkspace};
use linclust_rs::fasta::{SeqDb, SeqType, SeqTypeMode};
use linclust_rs::io::summarize_clusters;
use linclust_rs::linclust::{run_linclust, ClusterMode, LinclustConfig};
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "linclust_rs_test_{}_{}",
        name,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Deterministic xorshift64 PRNG for reproducible synthetic test sequences.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn gen_prot(&mut self, len: usize) -> String {
        const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
        (0..len)
            .map(|_| AA[(self.next() as usize) % AA.len()] as char)
            .collect()
    }
    fn gen_dna(&mut self, len: usize) -> String {
        const NT: &[u8] = b"ACGT";
        (0..len)
            .map(|_| NT[(self.next() as usize) % 4] as char)
            .collect()
    }
    fn mutate_prot(&mut self, seq: &str, n_mut: usize) -> String {
        const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
        let mut bytes: Vec<u8> = seq.as_bytes().to_vec();
        let mut used = HashSet::new();
        while used.len() < n_mut && used.len() < bytes.len() {
            let pos = (self.next() as usize) % bytes.len();
            if used.insert(pos) {
                let mut cand = AA[(self.next() as usize) % AA.len()];
                if cand == bytes[pos] {
                    cand = AA[((self.next() as usize) + 1) % AA.len()];
                    if cand == bytes[pos] {
                        cand = if bytes[pos] == b'A' { b'W' } else { b'A' };
                    }
                }
                bytes[pos] = cand;
            }
        }
        String::from_utf8(bytes).unwrap()
    }
    fn mutate_dna(&mut self, seq: &str, n_mut: usize) -> String {
        const NT: &[u8] = b"ACGT";
        let mut bytes: Vec<u8> = seq.as_bytes().to_vec();
        let mut used = HashSet::new();
        while used.len() < n_mut && used.len() < bytes.len() {
            let pos = (self.next() as usize) % bytes.len();
            if used.insert(pos) {
                let cur = bytes[pos];
                let mut cand = NT[(self.next() as usize) % 4];
                if cand == cur {
                    cand = match cur {
                        b'A' => b'G',
                        b'C' => b'T',
                        b'G' => b'A',
                        _ => b'C',
                    };
                }
                bytes[pos] = cand;
            }
        }
        String::from_utf8(bytes).unwrap()
    }
}

fn revcomp_str(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

fn write_fasta(path: &Path, recs: &[(&str, &str)]) {
    let mut s = String::new();
    for (id, seq) in recs {
        s.push('>');
        s.push_str(id);
        s.push('\n');
        s.push_str(seq);
        s.push('\n');
    }
    fs::write(path, s).unwrap();
}

#[test]
fn test_exact_duplicate_protein_and_dna_collapse() {
    let dir = temp_dir("exact_dups");
    let mut rng = Rng(101);
    let p1 = rng.gen_prot(160);
    let p2 = rng.gen_prot(140);
    let prot_fa = dir.join("prot.faa");
    write_fasta(
        &prot_fa,
        &[
            ("p1_a", &p1),
            ("p1_b", &p1),
            ("p1_c", &p1),
            ("p2_a", &p2),
            ("p2_b", &p2),
        ],
    );
    let db = SeqDb::from_fasta_files(&[prot_fa.as_path()], SeqTypeMode::Auto).unwrap();
    assert_eq!(db.seq_type, SeqType::Protein);
    let out = run_linclust(&db, &LinclustConfig::default());
    let stats = summarize_clusters(&db, &out);
    assert_eq!(stats.num_clusters, 2);
    assert_eq!(out.exact_dups_collapsed, 3);

    let d1 = rng.gen_dna(300);
    let d2 = rng.gen_dna(250);
    let dna_fa = dir.join("dna.ffn");
    write_fasta(
        &dna_fa,
        &[
            ("d1_a", &d1),
            ("d1_b", &d1),
            ("d2_a", &d2),
            ("d2_b", &d2),
        ],
    );
    let db_d = SeqDb::from_fasta_files(&[dna_fa.as_path()], SeqTypeMode::Auto).unwrap();
    assert_eq!(db_d.seq_type, SeqType::Nucleotide);
    let out_d = run_linclust(&db_d, &LinclustConfig::default());
    let stats_d = summarize_clusters(&db_d, &out_d);
    assert_eq!(stats_d.num_clusters, 2);
    assert_eq!(out_d.exact_dups_collapsed, 2);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_mutated_protein_95pct_threshold_boundary() {
    let dir = temp_dir("prot_95pct");
    let mut rng = Rng(202);
    let base = rng.gen_prot(200);
    // 10 substitutions out of 200 residues => exact 95.0% identity.
    let mut_95 = rng.mutate_prot(&base, 10);
    let other = rng.gen_prot(200);
    let fa = dir.join("prot95.faa");
    write_fasta(&fa, &[("base", &base), ("mut95", &mut_95), ("other", &other)]);

    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Protein).unwrap();

    // At 0.90: base + mut95 merge into 1 cluster, other stays separate => 2 clusters.
    let cfg_90 = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        ..LinclustConfig::default()
    };
    let stats_90 = summarize_clusters(&db, &run_linclust(&db, &cfg_90));
    assert_eq!(stats_90.num_clusters, 2);

    // At 0.98: 95% < 98% => all 3 remain separate clusters.
    let cfg_98 = LinclustConfig {
        min_seq_id: 0.98,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        ..LinclustConfig::default()
    };
    let stats_98 = summarize_clusters(&db, &run_linclust(&db, &cfg_98));
    assert_eq!(stats_98.num_clusters, 3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cov_mode_mmseqs_fragment_semantics() {
    let dir = temp_dir("cov_modes");
    let mut rng = Rng(303);
    let full = rng.gen_prot(300);
    // Exact 50%-length internal fragment (150 aa out of 300 aa).
    let frag = &full[75..225];
    let fa = dir.join("frag.faa");
    write_fasta(&fa, &[("full", &full), ("frag50", frag)]);

    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Protein).unwrap();

    // cov-mode 0 (bidirectional, c=0.80): 150/300 = 0.50 < 0.80 => 2 clusters.
    let cfg0 = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        ..LinclustConfig::default()
    };
    let stats0 = summarize_clusters(&db, &run_linclust(&db, &cfg0));
    assert_eq!(stats0.num_clusters, 2);

    // cov-mode 1 (MMseqs2 target/member coverage, c=0.80): 150/150 = 1.00 >= 0.80 => 1 cluster.
    let cfg1 = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Target,
        ..LinclustConfig::default()
    };
    let stats1 = summarize_clusters(&db, &run_linclust(&db, &cfg1));
    assert_eq!(stats1.num_clusters, 1);
    assert_eq!(stats1.largest_cluster_rep, "full");

    // cov-mode 2 (MMseqs2 query/representative coverage, c=0.80): 150/300 = 0.50 < 0.80 => 2 clusters.
    let cfg2 = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Query,
        ..LinclustConfig::default()
    };
    let stats2 = summarize_clusters(&db, &run_linclust(&db, &cfg2));
    assert_eq!(stats2.num_clusters, 2);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_rc_invariant_nucleotide_clustering() {
    let dir = temp_dir("rc_dna");
    let mut rng = Rng(404);
    let seq_a = rng.gen_dna(500);
    let seq_a_rc = revcomp_str(&seq_a);
    // 96%-identity mutated reverse complement (20 mutations in 500 bp).
    let seq_a_rc_mut = rng.mutate_dna(&seq_a_rc, 20);
    let seq_b = rng.gen_dna(500);
    let fa = dir.join("rc.ffn");
    write_fasta(
        &fa,
        &[
            ("a_fwd", &seq_a),
            ("a_rc_exact", &seq_a_rc),
            ("a_rc_mut96", &seq_a_rc_mut),
            ("b_unrelated", &seq_b),
        ],
    );

    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Nucleotide).unwrap();
    let cfg = LinclustConfig {
        min_seq_id: 0.92,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        ..LinclustConfig::default()
    };
    let stats = summarize_clusters(&db, &run_linclust(&db, &cfg));
    assert_eq!(stats.num_clusters, 2);
    assert_eq!(stats.largest_cluster_size, 3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cascaded_pass_merges_near_duplicates() {
    let dir = temp_dir("cascaded");
    let mut rng = Rng(505);
    // Construct a family of 92%-identical proteins plus a slightly longer chimera decoy
    // that shares a 15aa motif with the family (causing kmer groups in pass 1 to pick the decoy
    // as center when kmer_per_seq is very small).
    let base = rng.gen_prot(180);
    let fam1 = rng.mutate_prot(&base, 12); // ~93.3% id
    let fam2 = rng.mutate_prot(&base, 13); // ~92.8% id
    let mut decoy = rng.gen_prot(210);
    // Splice two short motifs from `base` into `decoy` so decoy hijacks k-mer centers but fails 80% cov.
    decoy.replace_range(20..36, &base[20..36]);
    decoy.replace_range(100..116, &base[100..116]);

    let fa = dir.join("casc.faa");
    write_fasta(
        &fa,
        &[
            ("decoy", &decoy),
            ("base", &base),
            ("fam1", &fam1),
            ("fam2", &fam2),
        ],
    );
    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Protein).unwrap();

    let cfg_casc = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        kmer_per_seq: 10,
        cascaded: true,
        ..LinclustConfig::default()
    };
    let stats = summarize_clusters(&db, &run_linclust(&db, &cfg_casc));
    // Decoy is its own cluster; base + fam1 + fam2 merge cleanly into 1 cluster.
    assert_eq!(stats.num_clusters, 2);
    assert_eq!(stats.largest_cluster_size, 3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_input_transparent() {
    let dir = temp_dir("gzip_in");
    let mut rng = Rng(606);
    let p1 = rng.gen_prot(150);
    let p1_mut = rng.mutate_prot(&p1, 8); // 94.7% id
    let p2 = rng.gen_prot(150);
    let raw_fa = dir.join("input.faa");
    write_fasta(&raw_fa, &[("s1", &p1), ("s2", &p1_mut), ("s3", &p2)]);

    let status = Command::new("gzip")
        .args(["-f", raw_fa.to_str().unwrap()])
        .status()
        .expect("system gzip must be available");
    assert!(status.success());

    let gz_fa = dir.join("input.faa.gz");
    let db = SeqDb::from_fasta_files(&[gz_fa.as_path()], SeqTypeMode::Auto).unwrap();
    assert_eq!(db.len(), 3);
    assert_eq!(db.seq_type, SeqType::Protein);
    let stats = summarize_clusters(&db, &run_linclust(&db, &LinclustConfig::default()));
    assert_eq!(stats.num_clusters, 2);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_derep_genes_multisample_matrix() {
    let dir = temp_dir("derep_genes");
    let mut rng = Rng(707);
    let shared_gene = rng.gen_prot(220);
    let shared_var = rng.mutate_prot(&shared_gene, 10); // 95.5% id
    let uniq_s1 = rng.gen_prot(180);
    let uniq_s2 = rng.gen_prot(190);

    let s1_fa = dir.join("sampleA.faa");
    let s2_fa = dir.join("sampleB.faa");
    write_fasta(&s1_fa, &[("gA1", &shared_gene), ("gA2", &uniq_s1)]);
    write_fasta(&s2_fa, &[("gB1", &shared_var), ("gB2", &uniq_s2)]);

    let out_dir = dir.join("catalog_out");
    let bin = env!("CARGO_BIN_EXE_linclust-rs");
    let status = Command::new(bin)
        .args([
            "derep-genes",
            "-i",
            s1_fa.to_str().unwrap(),
            "-i",
            s2_fa.to_str().unwrap(),
            "-o",
            out_dir.to_str().unwrap(),
            "--min-seq-id",
            "0.90",
            "-c",
            "0.80",
            "--threads",
            "2",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let cat_fa = fs::read_to_string(out_dir.join("gene_catalog.fa")).unwrap();
    let n_reps = cat_fa.lines().filter(|l| l.starts_with('>')).count();
    assert_eq!(n_reps, 3);

    let map_tsv = fs::read_to_string(out_dir.join("sample_to_cluster.tsv")).unwrap();
    let rows: Vec<&str> = map_tsv.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);

    // gA1 and gB1 must map to the exact same cluster_id.
    let mut gene_to_cluster: HashMap<String, String> = HashMap::new();
    for r in rows {
        let cols: Vec<&str> = r.split('\t').collect();
        assert_eq!(cols.len(), 5);
        gene_to_cluster.insert(format!("{}:{}", cols[0], cols[1]), cols[2].to_string());
    }
    assert_eq!(gene_to_cluster["sampleA:gA1"], gene_to_cluster["sampleB:gB1"]);
    assert_ne!(gene_to_cluster["sampleA:gA2"], gene_to_cluster["sampleB:gB2"]);

    let summary = fs::read_to_string(out_dir.join("derep_summary.json")).unwrap();
    assert!(summary.contains("\"catalog_clusters\": 3"));
    assert!(summary.contains("\"shared_clusters_ge2_samples\": 1"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_thread_determinism_t1_vs_t2() {
    let dir = temp_dir("determinism");
    let mut rng = Rng(808);
    let mut recs: Vec<(String, String)> = Vec::new();
    for fam in 0..20 {
        let rep = rng.gen_prot(160 + (fam % 5) * 15);
        recs.push((format!("f{}_rep", fam), rep.clone()));
        for m in 0..4 {
            let v = rng.mutate_prot(&rep, 4 + m * 2);
            recs.push((format!("f{}_m{}", fam, m), v));
        }
    }
    let fa = dir.join("det.faa");
    let refs: Vec<(&str, &str)> = recs.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    write_fasta(&fa, &refs);

    let bin = env!("CARGO_BIN_EXE_linclust-rs");
    let p1 = dir.join("out_t1");
    let p2 = dir.join("out_t2");
    for (p, t) in [(&p1, "1"), (&p2, "2")] {
        let st = Command::new(bin)
            .args([
                "cluster",
                "-i",
                fa.to_str().unwrap(),
                "-o",
                p.to_str().unwrap(),
                "--min-seq-id",
                "0.90",
                "-c",
                "0.80",
                "--threads",
                t,
            ])
            .status()
            .unwrap();
        assert!(st.success());
    }

    let tsv1 = fs::read_to_string(format!("{}_cluster.tsv", p1.display())).unwrap();
    let tsv2 = fs::read_to_string(format!("{}_cluster.tsv", p2.display())).unwrap();
    assert_eq!(tsv1, tsv2, "cluster TSV must be bit-identical for threads=1 vs threads=2");

    let rep1 = fs::read_to_string(format!("{}_rep.fa", p1.display())).unwrap();
    let rep2 = fs::read_to_string(format!("{}_rep.fa", p2.display())).unwrap();
    assert_eq!(rep1, rep2, "rep FASTA must be bit-identical for threads=1 vs threads=2");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_zero_intra_cluster_identity_violations() {
    let dir = temp_dir("zero_violations");
    let mut rng = Rng(909);
    let mut recs: Vec<(String, String)> = Vec::new();
    for fam in 0..15 {
        let rep = rng.gen_prot(200);
        recs.push((format!("fam{:02}_0", fam), rep.clone()));
        // Mix of close homologs (95%, 88%), borderline (80%), and diverged (70%).
        for (idx, n_mut) in [10, 22, 38, 60].iter().enumerate() {
            recs.push((format!("fam{:02}_{}", fam, idx + 1), rng.mutate_prot(&rep, *n_mut)));
        }
    }
    let fa = dir.join("audit.faa");
    let refs: Vec<(&str, &str)> = recs.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    write_fasta(&fa, &refs);

    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Protein).unwrap();
    let min_id = 0.85;
    let min_cov = 0.80;

    for mode in [ClusterMode::Greedy, ClusterMode::SetCover] {
        let cfg = LinclustConfig {
            min_seq_id: min_id,
            min_cov,
            cov_mode: CovMode::Bidirectional,
            cluster_mode: mode,
            cascaded: true,
            threads: 2,
            ..LinclustConfig::default()
        };
        let out = run_linclust(&db, &cfg);
        let mut ws = GotohWorkspace::new();
        let mut checked = 0usize;
        for i in 0..db.len() {
            let r = out.rep_of[i] as usize;
            if r == i {
                continue;
            }
            let aln = verify_pair_no_diag(
                &mut ws,
                db.enc_seq(r),
                db.enc_seq(i),
                SeqType::Protein,
                min_id,
                min_cov,
                CovMode::Bidirectional,
            );
            assert!(
                aln.is_some(),
                "identity/coverage violation in {:?} for rep={} member={}",
                mode,
                db.ids[r],
                db.ids[i]
            );
            let res = aln.unwrap();
            assert!(res.seq_id + 1e-12 >= min_id);
            checked += 1;
        }
        assert!(checked >= 25, "expected substantial clustering, checked={}", checked);
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_indel_gapped_gotoh_alignment() {
    let dir = temp_dir("indels");
    let mut rng = Rng(1010);
    let base = rng.gen_prot(200);
    // Introduce a 5-residue internal deletion plus 4 substitutions (~95.5% gapped identity).
    let mut gapped = format!("{}{}", &base[..100], &base[105..]);
    gapped = rng.mutate_prot(&gapped, 4);

    let fa = dir.join("indel.faa");
    write_fasta(&fa, &[("base", &base), ("del5_mut4", &gapped)]);

    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Protein).unwrap();
    let cfg = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        ..LinclustConfig::default()
    };
    let stats = summarize_clusters(&db, &run_linclust(&db, &cfg));
    assert_eq!(stats.num_clusters, 1, "gapped 5aa deletion should cluster via banded Gotoh");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cluster_modes_greedy_vs_connected_chain() {
    let dir = temp_dir("modes_chain");
    let mut rng = Rng(1111);
    // Construct chain A (200aa) -> B (198aa, 91% id to A) -> C (196aa, 91% id to B, ~82% id to A).
    let seq_a = rng.gen_prot(200);
    // Mutate positions 0..18 for B (disjoint from C's mutations)
    let mut b_bytes: Vec<u8> = seq_a[..198].as_bytes().to_vec();
    for pos in (2..180).step_by(11).take(16) {
        b_bytes[pos] = if b_bytes[pos] == b'W' { b'G' } else { b'W' };
    }
    let seq_b = String::from_utf8(b_bytes.clone()).unwrap();
    // Mutate 16 disjoint positions from B to get C: id(B,C) ~= 91.8%, id(A,C) ~= 83.7%.
    let mut c_bytes: Vec<u8> = b_bytes[..196].to_vec();
    for pos in (6..185).step_by(11).take(16) {
        c_bytes[pos] = if c_bytes[pos] == b'P' { b'C' } else { b'P' };
    }
    let seq_c = String::from_utf8(c_bytes).unwrap();

    let fa = dir.join("chain.faa");
    write_fasta(&fa, &[("A", &seq_a), ("B", &seq_b), ("C", &seq_c)]);
    let db = SeqDb::from_fasta_files(&[fa.as_path()], SeqTypeMode::Protein).unwrap();

    // At 0.88: A-B (~91%) and B-C (~91%) pass, while A-C (~83%) fails.
    // Connected-component links A-B-C into 1 cluster.
    let cfg_cc = LinclustConfig {
        min_seq_id: 0.88,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        cluster_mode: ClusterMode::Connected,
        kmer_per_seq: 40,
        cascaded: true,
        threads: 1,
        ..LinclustConfig::default()
    };
    let stats_cc = summarize_clusters(&db, &run_linclust(&db, &cfg_cc));
    assert_eq!(stats_cc.num_clusters, 1, "connected mode should merge chain A-B-C");

    // Greedy mode forbids assigning C to A because id(A, C) < 0.88 => 2 clusters.
    let cfg_gr = LinclustConfig {
        cluster_mode: ClusterMode::Greedy,
        ..cfg_cc
    };
    let stats_gr = summarize_clusters(&db, &run_linclust(&db, &cfg_gr));
    assert_eq!(stats_gr.num_clusters, 2, "greedy mode must not violate id(A,C) < 0.88");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_deterministic_tie_breaks_empty_drops_and_multi_input_summary() {
    use linclust_rs::io::write_cluster_outputs;

    let dir = temp_dir("det_tie_and_summary");
    let mut rng = Rng(1212);
    // Palindromic DNA sequence scores identically on forward and reverse strands.
    let half = rng.gen_dna(150);
    let pal = format!("{}{}", half, revcomp_str(&half));
    let mut pal_mut = pal.clone();
    // Symmetric single-base tweak at both ends keeps forward and reverse strand scores equal.
    let b0 = if pal_mut.as_bytes()[0] == b'A' { 'C' } else { 'A' };
    let b_last = match b0 {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        _ => 'A',
    };
    pal_mut.replace_range(0..1, &b0.to_string());
    let plen = pal_mut.len();
    pal_mut.replace_range(plen - 1..plen, &b_last.to_string());

    let fa1 = dir.join("part1.ffn");
    let fa2 = dir.join("part2.ffn");
    write_fasta(&fa1, &[("pal1", &pal), ("empty1", "")]);
    write_fasta(&fa2, &[("pal2", &pal_mut)]);

    let db = SeqDb::from_fasta_files(&[fa1.as_path(), fa2.as_path()], SeqTypeMode::Nucleotide).unwrap();
    assert_eq!(db.len(), 2);
    assert_eq!(db.dropped_empty, 1);

    // Repeat verify_pair_no_diag on identical-count diagonals to confirm deterministic output.
    let mut ws = GotohWorkspace::new();
    let first = verify_pair_no_diag(&mut ws, db.enc_seq(0), db.enc_seq(1), SeqType::Nucleotide, 0.90, 0.80, CovMode::Bidirectional)
        .expect("palindromic pair must verify");
    for _ in 0..8 {
        let again = verify_pair_no_diag(&mut ws, db.enc_seq(0), db.enc_seq(1), SeqType::Nucleotide, 0.90, 0.80, CovMode::Bidirectional)
            .expect("palindromic pair must verify");
        assert_eq!(first.score, again.score);
        assert_eq!(first.n_ident, again.n_ident);
    }

    let cfg = LinclustConfig {
        min_seq_id: 0.90,
        min_cov: 0.80,
        cov_mode: CovMode::Bidirectional,
        threads: 2,
        ..LinclustConfig::default()
    };
    let out = run_linclust(&db, &cfg);
    let stats = summarize_clusters(&db, &out);
    assert_eq!(stats.num_clusters, 1);

    let out_prefix = dir.join("multi_out");
    let in_strs = vec![
        fa1.to_string_lossy().to_string(),
        fa2.to_string_lossy().to_string(),
    ];
    write_cluster_outputs(
        out_prefix.to_str().unwrap(),
        &in_strs,
        &db,
        &cfg,
        &out,
        &stats,
        0.01,
    )
    .unwrap();
    let json = fs::read_to_string(format!("{}_summary.json", out_prefix.display())).unwrap();
    assert!(json.contains("\"inputs\": ["), "summary.json must list all inputs: {}", json);
    assert!(json.contains("part1.ffn") && json.contains("part2.ffn"));
    assert!(json.contains("\"dropped_empty_seqs\": 1"));

    // Verify stop-only protein records are also counted in dropped_empty.
    let prot_fa = dir.join("stop_only.faa");
    write_fasta(&prot_fa, &[("real_p", "MKTAYIAKQRQISFVKSHFSRQ"), ("stop_p", "***")]);
    let pdb = SeqDb::from_fasta_files(&[prot_fa.as_path()], SeqTypeMode::Protein).unwrap();
    assert_eq!(pdb.len(), 1);
    assert_eq!(pdb.dropped_empty, 1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_rejects_nonfinite_kmer_scale() {
    let dir = temp_dir("nan_kmer_scale");
    let empty = dir.join("empty.fa");
    fs::write(&empty, b"").unwrap();
    let out = dir.join("out_prefix");
    let summary = PathBuf::from(format!("{}_summary.json", out.display()));

    for bad in ["NaN", "inf", "-inf", "-0.5"] {
        let status = Command::new(env!("CARGO_BIN_EXE_linclust-rs"))
            .args([
                "cluster",
                "-i",
                empty.to_str().unwrap(),
                "--kmer-per-seq-scale",
                bad,
                "-o",
                out.to_str().unwrap(),
            ])
            .status()
            .unwrap();
        assert!(!status.success(), "expected failure for --kmer-per-seq-scale {}", bad);
        assert!(!summary.exists());
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_rejects_implicit_input_output_alias() {
    let dir = temp_dir("implicit_alias");
    let prefix = dir.join("run");
    let summary_in = PathBuf::from(format!("{}_summary.json", prefix.display()));
    fs::write(&summary_in, "sentinel_summary\n").unwrap();

    let status = Command::new(env!("CARGO_BIN_EXE_linclust-rs"))
        .args([
            "cluster",
            "-i",
            summary_in.to_str().unwrap(),
            "-o",
            prefix.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(!status.success());
    assert_eq!(fs::read_to_string(&summary_in).unwrap(), "sentinel_summary\n");

    #[cfg(unix)]
    {
        let hard = dir.join("hard_in.fa");
        fs::hard_link(&summary_in, &hard).unwrap();
        let status2 = Command::new(env!("CARGO_BIN_EXE_linclust-rs"))
            .args([
                "cluster",
                "-i",
                hard.to_str().unwrap(),
                "-o",
                prefix.to_str().unwrap(),
            ])
            .status()
            .unwrap();
        assert!(!status2.success());
        assert_eq!(fs::read_to_string(&summary_in).unwrap(), "sentinel_summary\n");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn test_cli_reads_gzipped_fasta_from_stdin_pipe() {
    use std::io::Write;
    use std::process::Stdio;

    const GZ_FASTA: &[u8] = &[
        31, 139, 8, 0, 0, 0, 0, 0, 2, 3, 179, 75, 41, 205, 205, 173, 228, 114, 116, 118, 15, 65,
        198, 92, 0, 202, 16, 249, 4, 24, 0, 0, 0,
    ];

    let dir = temp_dir("pipe_gzip");
    let out_prefix = dir.join("piped");

    let mut child = Command::new(env!("CARGO_BIN_EXE_linclust-rs"))
        .args(["cluster", "-i", "/dev/stdin", "-o", out_prefix.to_str().unwrap()])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

    child.stdin.take().unwrap().write_all(GZ_FASTA).unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "linclust-rs failed on piped gzip stdin: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let rep_fa = fs::read_to_string(format!("{}_rep.fa", out_prefix.display())).unwrap();
    assert!(rep_fa.contains(">dummy"));
    assert!(rep_fa.contains("ACGTACGTACGTACGT"));

    let _ = fs::remove_dir_all(&dir);
}
