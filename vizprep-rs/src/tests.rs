//! Comprehensive unit tests for `vizprep-rs`.

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::io::{open_reader, write_json_file};
use crate::json::{JsonBuf, SplitMix64};
use crate::mag_viz::{
    classify_quality, compute_star_metrics, run_mag_viz, ContigInfo, MagVizConfig, QualityTier,
};
use crate::rna_viz::{compute_cds_tpm, rollup_bins, run_rna_viz, GeneRow, RnaVizConfig};
use crate::tetramer::{
    compute_pca, compute_tsne, count_canonical_kmers, counts_to_clr, run_tetramer, CanonicalTable,
    ProjectionMode, TetramerConfig,
};

static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let n = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "vizprep_rs_test_{}_{}_{}",
        tag,
        std::process::id(),
        n
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            other => other,
        })
        .collect()
}

#[test]
fn test_json_escaping_and_non_finite_floats() {
    let mut jb = JsonBuf::with_capacity(256);
    jb.push_char('{');
    jb.push_key("escaped");
    jb.push_str("a\"b\\c\nd\re\tf\x08g\x0ch\x00i\x1fj");
    jb.push_raw(",\"utf8\":");
    jb.push_str("α-helix µg/L");
    jb.push_raw(",\"nan\":");
    jb.push_f64_round(f64::NAN, 3);
    jb.push_raw(",\"inf\":");
    jb.push_f64_round(f64::INFINITY, 3);
    jb.push_raw(",\"neg_zero\":");
    jb.push_f64_round(-0.00001, 2);
    jb.push_raw(",\"round\":");
    jb.push_f64_round(12.3400, 4);
    jb.push_char('}');
    let s = jb.into_string();

    assert!(s.contains(r#""escaped":"a\"b\\c\nd\re\tf\bg\fh\u0000i\u001fj""#));
    assert!(s.contains(r#""utf8":"α-helix µg/L""#));
    assert!(s.contains(r#""nan":null"#));
    assert!(s.contains(r#""inf":null"#));
    assert!(s.contains(r#""neg_zero":0"#));
    assert!(s.contains(r#""round":12.34"#));
    // Verify no raw control bytes (0x00..=0x1F) remain anywhere in JSON output.
    assert!(!s.bytes().any(|b| b < 0x20));
}

#[test]
fn test_star_metrics_exact_conservation() {
    assert_eq!(classify_quality(95.0, 2.0), QualityTier::Hq);
    assert_eq!(classify_quality(90.0, 5.0), QualityTier::Hq);
    assert_eq!(classify_quality(98.81, 8.22), QualityTier::Mq);
    assert_eq!(classify_quality(50.0, 10.0), QualityTier::Mq);
    assert_eq!(classify_quality(49.99, 0.0), QualityTier::Lq);
    assert_eq!(classify_quality(95.0, 10.01), QualityTier::Lq);

    let contigs = vec![
        ContigInfo {
            id: "c_hq".into(),
            length: 5000,
            gc_pct: 52.0,
            total_depth: 10.0,
            sample_depths: vec![10.0],
        },
        ContigInfo {
            id: "c_mq".into(),
            length: 3000,
            gc_pct: 58.0,
            total_depth: 20.0,
            sample_depths: vec![20.0],
        },
        ContigInfo {
            id: "c_lq".into(),
            length: 2000,
            gc_pct: 45.0,
            total_depth: 5.0,
            sample_depths: vec![5.0],
        },
        ContigInfo {
            id: "c_unb".into(),
            length: 4000,
            gc_pct: 41.0,
            total_depth: 2.5,
            sample_depths: vec![2.5],
        },
        // Below 1kb threshold: must not enter denominator.
        ContigInfo {
            id: "c_short".into(),
            length: 800,
            gc_pct: 50.0,
            total_depth: 100.0,
            sample_depths: vec![100.0],
        },
    ];
    let mut c2b = HashMap::new();
    c2b.insert("c_hq".into(), "bin1".into());
    c2b.insert("c_mq".into(), "bin2".into());
    c2b.insert("c_lq".into(), "bin3".into());
    c2b.insert("c_short".into(), "bin1".into());

    let mut tiers = HashMap::new();
    tiers.insert("bin1".into(), QualityTier::Hq);
    tiers.insert("bin2".into(), QualityTier::Mq);
    tiers.insert("bin3".into(), QualityTier::Lq);

    let sm = compute_star_metrics("binette", &contigs, &c2b, &tiers, 1000);
    assert_eq!(sm.hq, 1);
    assert_eq!(sm.mq, 1);
    assert_eq!(sm.lq, 1);
    assert_eq!(sm.mq_plus, 2);

    // Exact conservation checks.
    assert_eq!(sm.contigs_total, 4);
    assert_eq!(sm.contigs_in_hqmq, 2);
    assert_eq!(sm.contigs_out_hqmq, 2);
    assert_eq!(sm.contigs_in_hqmq + sm.contigs_out_hqmq, sm.contigs_total);
    assert!((sm.contigs_in_pct + sm.contigs_out_pct - 100.0).abs() < 1e-9);

    assert_eq!(sm.bp_total, 14_000);
    assert_eq!(sm.bp_in_hqmq, 8_000);
    assert_eq!(sm.bp_out_hqmq, 6_000);
    assert_eq!(sm.bp_in_hqmq + sm.bp_out_hqmq, sm.bp_total);
    assert!((sm.bp_in_pct + sm.bp_out_pct - 100.0).abs() < 1e-9);

    // depth_proxy: c_hq=50k, c_mq=60k, c_lq=10k, c_unb=10k => total=130k, in=110k, out=20k
    assert!((sm.depth_proxy_total - 130_000.0).abs() < 1e-6);
    assert!((sm.depth_proxy_in_hqmq - 110_000.0).abs() < 1e-6);
    assert!((sm.depth_proxy_out_hqmq - 20_000.0).abs() < 1e-6);
    assert!((sm.depth_proxy_in_pct + sm.depth_proxy_out_pct - 100.0).abs() < 1e-9);
}

#[test]
fn test_mag_viz_missing_modules_resilience_and_gzip() {
    let root = temp_dir("mag_missing");
    let res_dir = root.join("results");
    let out_dir = root.join("out");
    fs::create_dir_all(res_dir.join("assembly")).unwrap();
    fs::write(
        res_dir.join("assembly/assembly.fasta"),
        ">ctg1\nACGTACGTACGTACGT\n>ctg2\nGGGGCCCCGGGGCCCC\n",
    )
    .unwrap();

    let cfg = MagVizConfig {
        results_dir: res_dir,
        output_dir: out_dir.clone(),
        store_dir: None,
        fasta_override: None,
        depths_override: None,
        checkm2_override: None,
        extra_bins: Vec::new(),
        primary_binner: None,
        min_star_len: 1000,
        min_contig_len: 0,
        gzip: true,
        threads: 2,
    };
    run_mag_viz(&cfg).expect("mag-viz must succeed when optional modules are absent");

    for fname in [
        "summary.json",
        "bins.json",
        "contigs.json",
        "taxonomy.json",
        "star_metrics.json",
    ] {
        let p = out_dir.join(fname);
        let gz = out_dir.join(format!("{fname}.gz"));
        assert!(p.is_file(), "missing {fname}");
        assert!(gz.is_file(), "missing {fname}.gz");
        let plain = fs::read_to_string(&p).unwrap();
        let mut rdr = open_reader(&gz).unwrap();
        let mut decomp = String::new();
        rdr.read_to_string(&mut decomp).unwrap();
        assert_eq!(plain, decomp, "gzip sidecar mismatch for {fname}");
    }
    let summary = fs::read_to_string(out_dir.join("summary.json")).unwrap();
    assert!(summary.contains(r#""n_contigs":2"#));
    assert!(summary.contains(r#""gtdbtk":false"#));
    assert!(summary.contains(r#""tiara":false"#));
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn test_canonical_kmer_rc_symmetry_and_order() {
    let t4 = CanonicalTable::build(4);
    assert_eq!(t4.n_canonical, 136);
    assert_eq!(t4.names[0], "AAAA");
    assert_eq!(t4.names[1], "AAAC");
    assert_eq!(t4.names[135], "TTAA");

    let t5 = CanonicalTable::build(5);
    assert_eq!(t5.n_canonical, 512);
    assert_eq!(t5.names[0], "AAAAA");

    // Synthetic random DNA sequence + its reverse complement must produce identical counts.
    let mut rng = SplitMix64::new(12345);
    let bases = [b'A', b'C', b'G', b'T'];
    let seq: Vec<u8> = (0..4000)
        .map(|_| bases[(rng.next_u64() & 3) as usize])
        .collect();
    let rc = revcomp(&seq);

    let (c4_fwd, tot4_fwd, gc_fwd) = count_canonical_kmers(&seq, &t4);
    let (c4_rev, tot4_rev, gc_rev) = count_canonical_kmers(&rc, &t4);
    assert_eq!(tot4_fwd, 3997);
    assert_eq!(tot4_fwd, tot4_rev);
    assert_eq!(c4_fwd, c4_rev);
    assert!((gc_fwd - gc_rev).abs() < 1e-9);

    let (c5_fwd, tot5_fwd, _) = count_canonical_kmers(&seq, &t5);
    let (c5_rev, tot5_rev, _) = count_canonical_kmers(&rc, &t5);
    assert_eq!(tot5_fwd, 3996);
    assert_eq!(tot5_fwd, tot5_rev);
    assert_eq!(c5_fwd, c5_rev);

    // CLR vector sums to 0.
    let clr = counts_to_clr(&c4_fwd);
    let clr_sum: f64 = clr.iter().map(|&x| x as f64).sum();
    assert!(clr_sum.abs() < 1e-4, "CLR sum was {clr_sum}");
}

#[test]
fn test_pca_and_tsne_determinism_and_cluster_separation() {
    let t4 = CanonicalTable::build(4);
    let mut rng = SplitMix64::new(999);
    let mut clr_flat: Vec<f32> = Vec::new();
    let n_per = 15usize;
    let d = t4.n_canonical;

    // Two distinct compositional clusters: AT-rich vs GC-rich synthetic contigs.
    for cluster in 0..2 {
        for _ in 0..n_per {
            let mut seq = Vec::with_capacity(2000);
            for _ in 0..2000 {
                let u = rng.next_f64();
                let b = if cluster == 0 {
                    if u < 0.40 { b'A' } else if u < 0.80 { b'T' } else if u < 0.90 { b'C' } else { b'G' }
                } else {
                    if u < 0.40 { b'G' } else if u < 0.80 { b'C' } else if u < 0.90 { b'A' } else { b'T' }
                };
                seq.push(b);
            }
            let (cnts, _, _) = count_canonical_kmers(&seq, &t4);
            clr_flat.extend_from_slice(&counts_to_clr(&cnts));
        }
    }
    let n = 2 * n_per;

    // Determinism of PCA-2D (same-thread bitwise and cross-thread agreement).
    let (s1, ev1, vr1) = compute_pca(&clr_flat, n, d, 2, 42, 2);
    let (s1b, _, _) = compute_pca(&clr_flat, n, d, 2, 42, 2);
    let (s2, _ev2, vr2) = compute_pca(&clr_flat, n, d, 2, 42, 1);
    assert_eq!(ev1.len(), 2);
    assert_eq!(s1, s1b);
    for (a, b) in s1.iter().zip(s2.iter()) {
        assert!((a - b).abs() < 1e-10, "PCA not deterministic across threads: {a} vs {b}");
    }
    for (a, b) in vr1.iter().zip(vr2.iter()) {
        assert!((a - b).abs() < 1e-10);
    }
    // PC1 must explain strong variance and separate cluster 0 from cluster 1.
    assert!(vr1[0] > 0.5, "expected PC1 variance > 0.5, got {}", vr1[0]);
    let mean_c0: f64 = (0..n_per).map(|i| s1[i * 2]).sum::<f64>() / n_per as f64;
    let mean_c1: f64 = (n_per..n).map(|i| s1[i * 2]).sum::<f64>() / n_per as f64;
    assert!(
        (mean_c0 - mean_c1).abs() > 1.0,
        "clusters not separated on PC1: {mean_c0} vs {mean_c1}"
    );

    // Determinism of Barnes-Hut 2D t-SNE (same seed -> bitwise identical coordinates across thread counts).
    let (t1, _) = compute_tsne(&clr_flat, n, d, 8.0, 60, 0.5, 42, 1);
    let (t2, _) = compute_tsne(&clr_flat, n, d, 8.0, 60, 0.5, 42, 2);
    let (t4, _) = compute_tsne(&clr_flat, n, d, 8.0, 60, 0.5, 42, 4);
    assert_eq!(t1.len(), n);
    for i in 0..n {
        assert_eq!(t1[i].0.to_bits(), t2[i].0.to_bits(), "t1 vs t2 x mismatch at {i}");
        assert_eq!(t1[i].1.to_bits(), t2[i].1.to_bits(), "t1 vs t2 y mismatch at {i}");
        assert_eq!(t1[i].0.to_bits(), t4[i].0.to_bits(), "t1 vs t4 x mismatch at {i}");
        assert_eq!(t1[i].1.to_bits(), t4[i].1.to_bits(), "t1 vs t4 y mismatch at {i}");
        assert!(t1[i].0.is_finite() && t1[i].1.is_finite());
    }
    // Verify PCA scores are also bitwise identical across threads.
    for (a, b) in s1.iter().zip(s2.iter()) {
        assert_eq!(a.to_bits(), b.to_bits(), "PCA not bitwise deterministic across threads");
    }
}

#[test]
fn test_tetramer_cli_end_to_end() {
    let root = temp_dir("tetramer_e2e");
    let fasta = root.join("seqs.fa");
    let mut fa_txt = String::new();
    let mut rng = SplitMix64::new(7);
    let bases = [b'A', b'C', b'G', b'T'];
    for idx in 0..8 {
        fa_txt.push_str(&format!(">ctg_{idx}\n"));
        for _ in 0..1200 {
            fa_txt.push(bases[(rng.next_u64() & 3) as usize] as char);
        }
        fa_txt.push('\n');
    }
    fs::write(&fasta, fa_txt).unwrap();

    let lrn = root.join("out.lrn");
    let lens = root.join("out.lengths");
    let ctsv = root.join("coords.tsv");
    let cjson = root.join("coords.json");

    let cfg = TetramerConfig {
        fasta,
        k: 4,
        min_len: 1000,
        max_len: 10_000_000,
        mask_ambig: 50,
        output_lrn: Some(lrn.clone()),
        header: true,
        lengths_out: Some(lens.clone()),
        project: ProjectionMode::Pca,
        coords_tsv: Some(ctsv.clone()),
        coords_json: Some(cjson.clone()),
        gzip: false,
        seed: 42,
        perplexity: 5.0,
        tsne_iters: 50,
        theta: 0.5,
        threads: 2,
    };
    run_tetramer(&cfg).unwrap();

    let lrn_txt = fs::read_to_string(&lrn).unwrap();
    let lrn_lines: Vec<&str> = lrn_txt.lines().collect();
    assert_eq!(lrn_lines.len(), 9); // header + 8 contigs
    assert_eq!(lrn_lines[0].split('\t').count(), 137);
    assert_eq!(lrn_lines[1].split('\t').count(), 137);

    let len_txt = fs::read_to_string(&lens).unwrap();
    assert_eq!(len_txt.lines().count(), 8);

    let cjson_txt = fs::read_to_string(&cjson).unwrap();
    assert!(cjson_txt.contains(r#""n_features":136"#));
    assert!(cjson_txt.contains(r#""n_points":8"#));
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn test_rna_tpm_and_bin_rollup_math() {
    let mut genes = vec![
        GeneRow {
            id: "g1".into(),
            contig: "c1".into(),
            length: 1000,
            gtype: "cds".into(),
            gene: "dnaA".into(),
            product: "initiator".into(),
            ko: Some("K02313".into()),
            cog: Some("L".into()),
            cazy: None,
            counts: vec![100.0, 200.0],
            tpm: vec![],
        },
        GeneRow {
            id: "g2".into(),
            contig: "c2".into(),
            length: 2000,
            gtype: "cds".into(),
            gene: "gyrB".into(),
            product: "gyrase".into(),
            ko: Some("K02470".into()),
            cog: Some("L".into()),
            cazy: None,
            counts: vec![200.0, 200.0],
            tpm: vec![],
        },
        GeneRow {
            id: "g3".into(),
            contig: "c3".into(),
            length: 500,
            gtype: "cds".into(),
            gene: "".into(),
            product: "hypothetical protein".into(),
            ko: None,
            cog: None,
            cazy: Some("GH13".into()),
            counts: vec![100.0, 0.0],
            tpm: vec![],
        },
        // High-count rRNA gene must NOT dilute CDS TPM denominator!
        GeneRow {
            id: "r1".into(),
            contig: "c1".into(),
            length: 1500,
            gtype: "rrna".into(),
            gene: "16S".into(),
            product: "16S ribosomal RNA".into(),
            ko: None,
            cog: None,
            cazy: None,
            counts: vec![10_000.0, 10_000.0],
            tpm: vec![],
        },
    ];

    let rpk_sum = compute_cds_tpm(&mut genes, 2);
    // Sample 0 CDS RPK: g1=100/1=100, g2=200/2=100, g3=100/0.5=200 => sum=400
    assert!((rpk_sum[0] - 400.0).abs() < 1e-9);
    // Sample 1 CDS RPK: g1=200/1=200, g2=200/2=100, g3=0 => sum=300
    assert!((rpk_sum[1] - 300.0).abs() < 1e-9);

    assert!((genes[0].tpm[0] - 250_000.0).abs() < 1e-6);
    assert!((genes[1].tpm[0] - 250_000.0).abs() < 1e-6);
    assert!((genes[2].tpm[0] - 500_000.0).abs() < 1e-6);

    let mut c2b = HashMap::new();
    c2b.insert("c1".into(), "mag_A".into());
    c2b.insert("c2".into(), "mag_B".into());
    // c3 is unbinned

    let (per_bin, unb_c, unb_t) = rollup_bins(&genes, &c2b, 2);
    for s in 0..2 {
        let sum_tpm: f64 = per_bin.values().map(|v| v.2[s]).sum::<f64>() + unb_t[s];
        assert!(
            (sum_tpm - 1_000_000.0).abs() < 1e-4,
            "sample {s} bin+unbinned TPM sum = {sum_tpm}"
        );
        let sum_cnt: f64 = per_bin.values().map(|v| v.1[s]).sum::<f64>() + unb_c[s];
        let cds_cnt: f64 = genes[..3].iter().map(|g| g.counts[s]).sum();
        assert!((sum_cnt - cds_cnt).abs() < 1e-9);
    }

    // End-to-end rna-viz CLI test.
    let root = temp_dir("rna_e2e");
    let counts_p = root.join("counts.tsv");
    let bins_p = root.join("bins.tsv");
    let meta_p = root.join("meta.tsv");
    let ann_p = root.join("ann.tsv");
    let out_dir = root.join("out");

    fs::write(
        &counts_p,
        "# featcount-rs\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tS1.sorted.bam\tS2.sorted.bam\n\
         g1\tc1\t1\t1000\t+\t1000\t100\t200\n\
         g2\tc2\t1\t2000\t+\t2000\t200\t200\n\
         g3\tc3\t1\t500\t-\t500\t100\t0\n\
         r1\tc1\t1100\t2600\t+\t1500\t10000\t10000\n",
    )
    .unwrap();
    fs::write(&bins_p, "c1\tmag_A\nc2\tmag_B\n").unwrap();
    fs::write(&meta_p, "sample\ttemp_c\nS1_R1.fastq.gz\t-2.0\nS2\t4.0\n").unwrap();
    fs::write(
        &ann_p,
        "c1\tcds\t1\t1000\t+\tg1\tdnaA\tinitiator\tKEGG:K02313,COG:COG0593\n\
         c1\trrna\t1100\t2600\t+\tr1\t16S\t16S rRNA\t\n",
    )
    .unwrap();

    let cfg = RnaVizConfig {
        counts: counts_p,
        tpm: None,
        output_dir: out_dir.clone(),
        ref_name: "polar".into(),
        title: "Polar RNA".into(),
        mag_url: None,
        metadata: Some(meta_p),
        annotation: Some(ann_p),
        kegg: None,
        ko_names: None,
        bins: Some(bins_p),
        checkm2: None,
        gtdbtk: None,
        rrna_tax_dir: None,
        top_genes: 10,
        top_functions: 10,
        top_taxa: 10,
        gzip: false,
        _threads: 2,
    };
    run_rna_viz(&cfg).unwrap();
    let es = fs::read_to_string(out_dir.join("expression_summary.json")).unwrap();
    assert!(es.contains(r#""n_cds":3"#));
    assert!(es.contains(r#""n_rrna":1"#));
    assert!(es.contains(r#""K02313""#));
    assert!(es.contains(r#""temp_c":"-2.0""#));
    let _ = write_json_file(root.join("smoke.json"), "{}", false);
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn test_tetramer_rejects_aliased_outputs_preserving_input() {
    let root = temp_dir("tetramer_alias");
    let fasta = root.join("input.fa");
    let original = b">c1\nACGTACGTACGT\n";
    fs::write(&fasta, original).unwrap();

    // Direct self-aliasing on --output must fail before opening/truncating.
    let cfg_same = TetramerConfig {
        fasta: fasta.clone(),
        k: 4,
        min_len: 1,
        max_len: 0,
        mask_ambig: 0,
        output_lrn: Some(fasta.clone()),
        header: true,
        lengths_out: None,
        project: ProjectionMode::None,
        coords_tsv: None,
        coords_json: None,
        gzip: false,
        seed: 42,
        perplexity: 10.0,
        tsne_iters: 10,
        theta: 0.5,
        threads: 1,
    };
    let err = run_tetramer(&cfg_same).unwrap_err();
    assert!(err.contains("aliases input"), "unexpected error: {err}");
    assert_eq!(fs::read(&fasta).unwrap(), original);

    // Hardlink alias on --lengths-out must fail without modifying input.
    let hard = root.join("hard_lengths.tsv");
    fs::hard_link(&fasta, &hard).unwrap();
    let mut cfg_hard = cfg_same.clone();
    cfg_hard.output_lrn = None;
    cfg_hard.lengths_out = Some(hard.clone());
    let err_h = run_tetramer(&cfg_hard).unwrap_err();
    assert!(err_h.contains("aliases input"), "unexpected error: {err_h}");
    assert_eq!(fs::read(&fasta).unwrap(), original);

    // Symlink alias on --output must fail without modifying input.
    let sym = root.join("sym_out.lrn");
    std::os::unix::fs::symlink(&fasta, &sym).unwrap();
    let mut cfg_sym = cfg_same.clone();
    cfg_sym.output_lrn = Some(sym);
    let err_s = run_tetramer(&cfg_sym).unwrap_err();
    assert!(err_s.contains("aliases input"), "unexpected error: {err_s}");
    assert_eq!(fs::read(&fasta).unwrap(), original);

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn test_gzip_writer_propagates_dev_full_error() {
    use std::path::Path;
    if !Path::new("/dev/full").exists() {
        return;
    }
    let root = temp_dir("gz_full");
    let fasta = root.join("in.fa");
    fs::write(&fasta, ">c1\nACGTACGTACGTACGT\n").unwrap();
    let full_gz = root.join("fail.gz");
    std::os::unix::fs::symlink("/dev/full", &full_gz).unwrap();

    let cfg = TetramerConfig {
        fasta,
        k: 4,
        min_len: 1,
        max_len: 0,
        mask_ambig: 0,
        output_lrn: Some(full_gz),
        header: true,
        lengths_out: None,
        project: ProjectionMode::None,
        coords_tsv: None,
        coords_json: None,
        gzip: false,
        seed: 42,
        perplexity: 10.0,
        tsne_iters: 10,
        theta: 0.5,
        threads: 1,
    };
    assert!(
        run_tetramer(&cfg).is_err(),
        "gzip output to /dev/full must propagate an error"
    );

    let _ = fs::remove_dir_all(&root);
}
