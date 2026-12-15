//! Comprehensive unit tests for `nclb-euk-rs`:
//! 3-species 30 Mb fungal megachimera peeling (>=99% purity), homogeneous 26 Mb yeast guard,
//! multi-sample vs single-sample binning, eukaryotic QC (external hits + built-in 60-family scanner),
//! gzip streaming via system libz, and deterministic repeatability.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;
use std::process::Command;

use crate::bin_cmd::{run_bin, BinArgs};
use crate::cluster::{recursive_partition, EukDataset, PartitionConfig};
use crate::features::{extract_all_features, KmerTables};
use crate::io::{
    read_contig2bin, read_fasta_filtered, write_bins_fasta_from_file, ContigRecord, DepthMatrix,
};
use crate::linalg::Rng64;
use crate::peel_cmd::{run_peel, PeelArgs};
use crate::qc::{
    builtin_euk60_catalog, load_custom_markers, parse_external_hits,
    parse_external_hits_with_thresholds, run_qc, score_bin_qc, QcArgs,
};

/// Generates a synthetic eukaryotic contig with target GC, CpG multiplier, and Markov-1 dinucleotide bias.
fn synth_euk_contig(
    id: &str,
    len: usize,
    gc: f64,
    cpg_bias: f64,
    rng: &mut Rng64,
) -> ContigRecord {
    let p_g = gc * 0.5;
    let p_c = gc * 0.5;
    let p_a = (1.0 - gc) * 0.5;
    let p_t = (1.0 - gc) * 0.5;
    let mut seq = Vec::with_capacity(len);
    let mut prev = 0u8;
    for i in 0..len {
        let mut probs = [p_a, p_c, p_g, p_t];
        if i > 0 && prev == b'C' {
            probs[2] *= cpg_bias;
        }
        let s: f64 = probs.iter().sum();
        let u = rng.next_f64() * s;
        let base = if u < probs[0] {
            b'A'
        } else if u < probs[0] + probs[1] {
            b'C'
        } else if u < probs[0] + probs[1] + probs[2] {
            b'G'
        } else {
            b'T'
        };
        seq.push(base);
        prev = base;
    }
    ContigRecord {
        id: id.to_string(),
        seq,
    }
}

fn write_fasta(path: &PathBuf, recs: &[ContigRecord]) {
    let mut f = File::create(path).unwrap();
    for r in recs {
        writeln!(f, ">{}", r.id).unwrap();
        f.write_all(&r.seq).unwrap();
        writeln!(f).unwrap();
    }
}

fn temp_test_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "nclb_euk_rs_test_{}_{}",
        tag,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_kmer_tables_canonical_counts() {
    let t = KmerTables::build();
    let max2 = *t.k2_map.iter().max().unwrap() as usize;
    let max4 = *t.k4_map.iter().max().unwrap() as usize;
    let max5 = *t.k5_map.iter().max().unwrap() as usize;
    assert_eq!(max2 + 1, 10);
    assert_eq!(max4 + 1, 136);
    assert_eq!(max5 + 1, 512);
    // Reverse complement of CG is CG itself.
    assert_eq!(t.k2_map[6] as usize, t.cpg_idx);
}

#[test]
fn test_three_species_30mb_megachimera_peel_purity_ge_99() {
    let dir = temp_test_dir("mega30mb");
    let mut rng = Rng64::new(101);

    // Build 3 distinct 10 Mb yeasts (100 contigs x 100 kb each -> 30 Mb total) merged into one megachimera bin.
    let species = [
        ("spA", 0.36, 0.70, [18.0f32, 3.0, 1.0, 12.0]),
        ("spB", 0.48, 0.95, [2.0f32, 22.0, 14.0, 1.5]),
        ("spC", 0.60, 1.25, [1.5f32, 4.0, 25.0, 19.0]),
    ];

    let mut recs = Vec::new();
    let mut truth: HashMap<String, String> = HashMap::new();
    let mut c2b_lines = Vec::new();
    let mut depth_lines = vec![
        "contigName\tcontigLen\ttotalAvgDepth\ts0.bam\ts0.bam-var\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\ts3.bam\ts3.bam-var".to_string(),
    ];

    for (sp_name, gc, cpg, deps) in &species {
        for i in 0..100 {
            let cid = format!("{}_ctg{:03}", sp_name, i);
            let jitter_gc = gc + (rng.next_f64() - 0.5) * 0.012;
            recs.push(synth_euk_contig(&cid, 100_000, jitter_gc, *cpg, &mut rng));
            truth.insert(cid.clone(), (*sp_name).to_string());
            c2b_lines.push(format!("{}\tmega_001", cid));
            let d0 = (deps[0] as f64 * (0.90 + 0.20 * rng.next_f64())).max(0.0);
            let d1 = (deps[1] as f64 * (0.90 + 0.20 * rng.next_f64())).max(0.0);
            let d2 = (deps[2] as f64 * (0.90 + 0.20 * rng.next_f64())).max(0.0);
            let d3 = (deps[3] as f64 * (0.90 + 0.20 * rng.next_f64())).max(0.0);
            let tot = d0 + d1 + d2 + d3;
            depth_lines.push(format!(
                "{}\t100000\t{:.3}\t{:.3}\t1.0\t{:.3}\t1.0\t{:.3}\t1.0\t{:.3}\t1.0",
                cid, tot, d0, d1, d2, d3
            ));
        }
    }

    let fa_path = dir.join("mega.fa");
    let dep_path = dir.join("depths.txt");
    let bins_in = dir.join("input_bins.tsv");
    let bins_out = dir.join("peeled.tsv");
    let rep_path = dir.join("peel_report.json");

    write_fasta(&fa_path, &recs);
    fs::write(&dep_path, depth_lines.join("\n") + "\n").unwrap();
    fs::write(&bins_in, c2b_lines.join("\n") + "\n").unwrap();

    let args = PeelArgs {
        fasta: fa_path,
        bins: bins_in,
        depths: Some(dep_path),
        out: bins_out.clone(),
        report: Some(rep_path),
        min_contig_len: 1000,
        mega_bp: 25_000_000,
        min_daughter_bp: 2_000_000,
        drop_unassigned: false,
        threads: 2,
        seed: 42,
        ..PeelArgs::default()
    };
    run_peel(&args).unwrap();

    let out_pairs = read_contig2bin(&bins_out).unwrap();
    // All 300 contigs preserved (drop_unassigned=false).
    assert_eq!(out_pairs.len(), 300);

    let mut by_bin: HashMap<String, HashMap<String, usize>> = HashMap::new();
    for (cid, bid) in &out_pairs {
        let sp = truth.get(cid).unwrap().clone();
        *by_bin.entry(bid.clone()).or_default().entry(sp).or_insert(0) += 1;
    }
    assert_eq!(
        by_bin.len(),
        3,
        "expected exactly 3 peeled daughter genomes, got {:?}",
        by_bin
    );

    let mut total_correct = 0usize;
    let mut recovered_species = std::collections::HashSet::new();
    for (_bid, sp_counts) in &by_bin {
        let (&best_cnt, best_sp) = sp_counts
            .iter()
            .map(|(sp, c)| (c, sp))
            .max_by_key(|(c, _)| *c)
            .unwrap();
        let tot: usize = sp_counts.values().sum();
        let purity = best_cnt as f64 / tot as f64;
        assert!(purity >= 0.99, "daughter purity {:.4} < 0.99", purity);
        total_correct += best_cnt;
        recovered_species.insert(best_sp.clone());
    }
    assert_eq!(recovered_species.len(), 3);
    assert!((total_correct as f64 / 300.0) >= 0.99);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_homogeneous_26mb_single_yeast_never_split() {
    let dir = temp_test_dir("pure26mb");
    let mut rng = Rng64::new(202);

    // Simulate a pure 26 Mb Cryptococcus neoformans-like genome (130 contigs x 200 kb, GC ~ 0.484 +/- 0.010).
    let mut recs = Vec::new();
    let mut c2b_lines = Vec::new();
    let mut depth_lines = vec![
        "contigName\tcontigLen\ttotalAvgDepth\ts0.bam\ts0.bam-var\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var".to_string(),
    ];
    for i in 0..130 {
        let cid = format!("cneo_chr{:03}", i);
        let gc = 0.484 + (rng.next_f64() - 0.5) * 0.016;
        recs.push(synth_euk_contig(&cid, 200_000, gc, 0.92, &mut rng));
        c2b_lines.push(format!("{}\tcneo_pure", cid));
        let d0 = 15.0 * (0.92 + 0.16 * rng.next_f64());
        let d1 = 8.0 * (0.92 + 0.16 * rng.next_f64());
        let d2 = 22.0 * (0.92 + 0.16 * rng.next_f64());
        depth_lines.push(format!(
            "{}\t200000\t{:.3}\t{:.3}\t1.0\t{:.3}\t1.0\t{:.3}\t1.0",
            cid,
            d0 + d1 + d2,
            d0,
            d1,
            d2
        ));
    }

    let fa_path = dir.join("cneo.fa");
    let dep_path = dir.join("depths.txt");
    let bins_in = dir.join("pure.tsv");
    let bins_peel = dir.join("peel_out.tsv");
    let bins_bin = dir.join("bin_out.tsv");

    write_fasta(&fa_path, &recs);
    fs::write(&dep_path, depth_lines.join("\n") + "\n").unwrap();
    fs::write(&bins_in, c2b_lines.join("\n") + "\n").unwrap();

    // 1. Peel guard: must NOT split pure 26 Mb yeast.
    run_peel(&PeelArgs {
        fasta: fa_path.clone(),
        bins: bins_in,
        depths: Some(dep_path.clone()),
        out: bins_peel.clone(),
        mega_bp: 25_000_000,
        min_daughter_bp: 2_000_000,
        threads: 2,
        seed: 42,
        ..PeelArgs::default()
    })
    .unwrap();
    let peel_pairs = read_contig2bin(&bins_peel).unwrap();
    let peel_bins: std::collections::HashSet<_> = peel_pairs.iter().map(|(_, b)| b.as_str()).collect();
    assert_eq!(
        peel_bins.len(),
        1,
        "pure 26 Mb yeast must not be split by peel, got {:?}",
        peel_bins
    );

    // 2. Standalone bin guard: must produce 1 intact 26 Mb bin (never falsely capped or split).
    run_bin(&BinArgs {
        fasta: fa_path,
        depths: Some(dep_path),
        out: bins_bin.clone(),
        min_contig_len: 2500,
        min_bin_bp: 2_000_000,
        max_bin_bp: 80_000_000,
        threads: 2,
        seed: 42,
        ..BinArgs::default()
    })
    .unwrap();
    let bin_pairs = read_contig2bin(&bins_bin).unwrap();
    let bin_ids: std::collections::HashSet<_> = bin_pairs.iter().map(|(_, b)| b.as_str()).collect();
    assert_eq!(
        bin_ids.len(),
        1,
        "pure 26 Mb yeast must remain 1 single bin, got {:?}",
        bin_ids
    );
    assert_eq!(bin_pairs.len(), 130);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multisample_vs_singlesample_euk_binning() {
    let mut rng = Rng64::new(303);

    // Case A: Two identical-GC (0.48) fungi separable ONLY by multi-sample co-abundance.
    let mut recs = Vec::new();
    let mut dm_rows = HashMap::new();
    let mut dm_tot = HashMap::new();
    for i in 0..40 {
        let c1 = format!("f1_{:02}", i);
        recs.push(synth_euk_contig(&c1, 80_000, 0.48, 0.90, &mut rng));
        let v1 = vec![20.0f32, 2.0, 15.0, 1.0];
        dm_tot.insert(c1.clone(), v1.iter().sum());
        dm_rows.insert(c1, v1);

        let c2 = format!("f2_{:02}", i);
        recs.push(synth_euk_contig(&c2, 80_000, 0.48, 0.90, &mut rng));
        let v2 = vec![2.0f32, 22.0, 1.5, 18.0];
        dm_tot.insert(c2.clone(), v2.iter().sum());
        dm_rows.insert(c2, v2);
    }
    let dm = DepthMatrix {
        sample_names: vec!["s0".into(), "s1".into(), "s2".into(), "s3".into()],
        n_samples: 4,
        rows: dm_rows,
        total_depth: dm_tot,
    };
    let feats = extract_all_features(&recs, 2);
    let ds_multi = EukDataset::build(feats.clone(), Some(&dm));
    let cfg = PartitionConfig {
        min_child_bp: 1_500_000,
        seed: 42,
        ..PartitionConfig::default()
    };
    let (cl_multi, _) = recursive_partition(&ds_multi, (0..recs.len()).collect(), &cfg, false);
    assert_eq!(
        cl_multi.len(),
        2,
        "multi-sample co-abundance must separate 2 identical-GC fungi"
    );

    // Case B: Single-sample binning of 2 yeasts with distinct GC & single-sample depth.
    let mut recs_s = Vec::new();
    let mut s_rows = HashMap::new();
    let mut s_tot = HashMap::new();
    for i in 0..40 {
        let c1 = format!("y1_{:02}", i);
        recs_s.push(synth_euk_contig(&c1, 80_000, 0.34, 0.72, &mut rng));
        let d1 = 6.0f32 + (rng.next_f64() as f32) * 1.2;
        s_rows.insert(c1.clone(), vec![d1]);
        s_tot.insert(c1, d1);

        let c2 = format!("y2_{:02}", i);
        recs_s.push(synth_euk_contig(&c2, 80_000, 0.49, 1.15, &mut rng));
        let d2 = 24.0f32 + (rng.next_f64() as f32) * 3.0;
        s_rows.insert(c2.clone(), vec![d2]);
        s_tot.insert(c2, d2);
    }
    let dm_single = DepthMatrix {
        sample_names: vec!["s0".into()],
        n_samples: 1,
        rows: s_rows,
        total_depth: s_tot,
    };
    let feats_s = extract_all_features(&recs_s, 2);
    let ds_single = EukDataset::build(feats_s, Some(&dm_single));
    let (cl_single, _) = recursive_partition(&ds_single, (0..recs_s.len()).collect(), &cfg, false);
    assert_eq!(
        cl_single.len(),
        2,
        "single-sample binning must cleanly separate 2 yeasts"
    );
}

#[test]
fn test_qc_builtin60_and_external_hits_modes() {
    let cat = builtin_euk60_catalog();
    assert_eq!(cat.len(), 60);

    // Encode 12 distinct universal eukaryotic marker motifs into synthetic contigs (both strands).
    let mut rng = Rng64::new(404);
    let mut base_rec = synth_euk_contig("euk_ctg1", 60_000, 0.45, 0.90, &mut rng);
    let aa_to_codon = |aa: u8| -> &'static [u8; 3] {
        match aa {
            b'A' => b"GCT",
            b'C' => b"TGC",
            b'D' => b"GAT",
            b'E' => b"GAA",
            b'F' => b"TTC",
            b'G' => b"GGT",
            b'H' => b"CAT",
            b'I' => b"ATC",
            b'K' => b"AAA",
            b'L' => b"CTG",
            b'M' => b"ATG",
            b'N' => b"AAC",
            b'P' => b"CCG",
            b'Q' => b"CAG",
            b'R' => b"CGT",
            b'S' => b"TCT",
            b'T' => b"ACT",
            b'V' => b"GTT",
            b'W' => b"TGG",
            b'Y' => b"TAC",
            _ => b"GCT",
        }
    };
    // Embed unique first motifs from families 0..12 inside 80-aa stop-free coding frames spaced > 4000 bp apart.
    let sense_codons: [&[u8; 3]; 8] = [b"GCT", b"GAT", b"GAA", b"GGT", b"ATC", b"CTG", b"CCG", b"GTT"];
    for fi in 0..12 {
        let motif = cat[fi].motifs[0].as_bytes();
        let orf_start = 1400 + fi * 4500;
        for c in 0..80 {
            let cod = sense_codons[(c + fi) % sense_codons.len()];
            base_rec.seq[orf_start + c * 3..orf_start + c * 3 + 3].copy_from_slice(cod);
        }
        let offset = orf_start + 30 * 3;
        for (k, &aa) in motif.iter().enumerate() {
            let cod = aa_to_codon(aa);
            base_rec.seq[offset + k * 3..offset + k * 3 + 3].copy_from_slice(cod);
        }
    }

    let row = score_bin_qc("syn_euk", &[base_rec.clone()], &cat, None, "builtin_60", 2);
    assert!(
        row.markers_found >= 12,
        "expected >=12 embedded motifs found, got {}",
        row.markers_found
    );
    assert_eq!(row.n50, 60_000);
    assert!(row.gc_pct > 40.0 && row.gc_pct < 55.0);
    assert!(row.intron_proxy > 0.0);

    // External hits mode: supply 56 unique markers (93.3% completeness) + 1 duplicate (1.67% contamination) -> HQ.
    let dir = temp_test_dir("qc_hits");
    let hits_path = dir.join("hmmer.tbl");
    let mut hf = File::create(&hits_path).unwrap();
    writeln!(hf, "# target_name accession query_name query_acc E-value").unwrap();
    for fi in 0..56 {
        writeln!(
            hf,
            "euk_ctg1_{}\t-\t{}\t{}\t1e-50",
            fi + 1,
            cat[fi].symbol,
            cat[fi].aliases[0]
        )
        .unwrap();
    }
    // Add 1 duplicate copy of family 0 on a separate ORF.
    writeln!(
        hf,
        "euk_ctg1_999\t-\t{}\t{}\t1e-45",
        cat[0].symbol, cat[0].aliases[0]
    )
    .unwrap();
    drop(hf);

    let hit_map = parse_external_hits(&hits_path, &cat).unwrap();
    let row_ext = score_bin_qc(
        "syn_euk",
        &[base_rec.clone()],
        &cat,
        Some(&hit_map),
        "external_hits",
        2,
    );
    assert_eq!(row_ext.markers_found, 56);
    assert_eq!(row_ext.markers_dup, 1);
    assert!((row_ext.completeness_pct - (56.0 / 60.0 * 100.0)).abs() < 0.05);
    assert!((row_ext.contamination_pct - (1.0 / 60.0 * 100.0)).abs() < 0.05);
    assert_eq!(row_ext.quality_tier, "HQ");

    // End-to-end `run_qc` CLI path.
    let fa_path = dir.join("syn.fa");
    write_fasta(&fa_path, &[base_rec]);
    let qc_out = dir.join("qc.tsv");
    let qc_rep = dir.join("qc.json");
    run_qc(&QcArgs {
        fasta: Some(fa_path),
        hits: Some(hits_path),
        out: qc_out.clone(),
        report: Some(qc_rep.clone()),
        min_contig_len: 500,
        threads: 2,
        ..QcArgs::default()
    })
    .unwrap();
    let tsv = fs::read_to_string(&qc_out).unwrap();
    assert!(tsv.contains("\tHQ\t"));
    assert!(qc_rep.exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_fasta_streaming_via_libz() {
    let dir = temp_test_dir("gztest");
    let fa_plain = dir.join("test.fa");
    let mut rng = Rng64::new(505);
    let recs = vec![
        synth_euk_contig("c1", 4000, 0.42, 0.9, &mut rng),
        synth_euk_contig("c2", 5500, 0.54, 1.1, &mut rng),
    ];
    write_fasta(&fa_plain, &recs);

    let status = Command::new("gzip").arg("-f").arg(&fa_plain).status().unwrap();
    assert!(status.success());
    let fa_gz = dir.join("test.fa.gz");

    let (loaded, seen) = read_fasta_filtered(&fa_gz, 3000, None).unwrap();
    assert_eq!(seen, 2);
    assert_eq!(loaded.len(), 2);
    assert_eq!(loaded[0].id, "c1");
    assert_eq!(loaded[0].seq.len(), 4000);
    assert_eq!(loaded[1].id, "c2");
    assert_eq!(loaded[1].seq.len(), 5500);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_deterministic_bin_repeatability() {
    let dir = temp_test_dir("det");
    let mut rng = Rng64::new(606);
    let mut recs = Vec::new();
    for i in 0..35 {
        recs.push(synth_euk_contig(&format!("a_{:02}", i), 70_000, 0.35, 0.75, &mut rng));
        recs.push(synth_euk_contig(&format!("b_{:02}", i), 70_000, 0.55, 1.20, &mut rng));
    }
    let fa = dir.join("det.fa");
    write_fasta(&fa, &recs);

    let out1 = dir.join("out1.tsv");
    let out2 = dir.join("out2.tsv");
    for out in [&out1, &out2] {
        run_bin(&BinArgs {
            fasta: fa.clone(),
            out: out.clone(),
            min_contig_len: 2500,
            min_bin_bp: 1_500_000,
            threads: 2,
            seed: 42,
            ..BinArgs::default()
        })
        .unwrap();
    }
    assert_eq!(
        fs::read_to_string(&out1).unwrap(),
        fs::read_to_string(&out2).unwrap()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_qc_shared_pfam_gene_ids_metaeuk_and_evalue_filter() {
    let cat = builtin_euk60_catalog();
    let dir = temp_test_dir("qc_edge_hits");
    let mut rng = Rng64::new(707);

    // Contigs covering underscore-free (hifiasm, Canu), MEGAHIT, and SPAdes names.
    let ctgs = vec![
        synth_euk_contig("s1.ctg000001l", 2000, 0.45, 0.9, &mut rng),
        synth_euk_contig("tig00000002", 2000, 0.45, 0.9, &mut rng),
        synth_euk_contig("k141_3", 2000, 0.45, 0.9, &mut rng),
        synth_euk_contig("NODE_4_length_2000_cov_3.1", 2000, 0.45, 0.9, &mut rng),
    ];

    // 1. Shared Pfam PF00125.24 across 4 distinct histone genes -> 4 found, 0 duplicated.
    let pfam_path = dir.join("pfam_hist.tsv");
    fs::write(
        &pfam_path,
        "k141_3_1\tPF00125.24\nk141_3_2\tPF00125.24\nk141_3_3\tPF00125.24\nk141_3_4\tPF00125.24\n",
    )
    .unwrap();
    let pfam_hits = parse_external_hits(&pfam_path, &cat).unwrap();
    let row_hist = score_bin_qc("hist4", &ctgs, &cat, Some(&pfam_hits), "external_hits", 1);
    assert_eq!(row_hist.markers_found, 4);
    assert_eq!(row_hist.markers_dup, 0);
    assert!((row_hist.completeness_pct - (4.0 / 60.0 * 100.0)).abs() < 0.05);
    assert!((row_hist.contamination_pct - 0.0).abs() < 1e-6);

    // 5th histone gene with PF00125.24 -> 4 found, 1 duplicated (1.67% contamination).
    let pfam5_path = dir.join("pfam_hist5.tsv");
    fs::write(
        &pfam5_path,
        "k141_3_1\tPF00125.24\nk141_3_2\tPF00125.24\nk141_3_3\tPF00125.24\nk141_3_4\tPF00125.24\nk141_3_5\tPF00125.24\n",
    )
    .unwrap();
    let pfam5_hits = parse_external_hits(&pfam5_path, &cat).unwrap();
    let row_hist5 = score_bin_qc("hist5", &ctgs, &cat, Some(&pfam5_hits), "external_hits", 1);
    assert_eq!(row_hist5.markers_found, 4);
    assert_eq!(row_hist5.markers_dup, 1);
    assert!((row_hist5.contamination_pct - (1.0 / 60.0 * 100.0)).abs() < 0.05);

    // 2. Underscore-free Prodigal gene IDs + MetaEuk pipe header + KOG accessions.
    let ids_path = dir.join("mixed_ids.tsv");
    fs::write(
        &ids_path,
        "s1.ctg000001l_1\tRPL3\n\
         tig00000002_7\tKOG0889\n\
         k141_3_2\tEF1A\n\
         NODE_4_length_2000_cov_3.1_1\tPCNA\n\
         ref123|s1.ctg000001l|+|250|1e-40|1|100|300\tPF00623.22\n",
    )
    .unwrap();
    let id_hits = parse_external_hits(&ids_path, &cat).unwrap();
    let row_ids = score_bin_qc("mixed", &ctgs, &cat, Some(&id_hits), "external_hits", 1);
    assert_eq!(row_ids.markers_found, 5);
    assert_eq!(row_ids.markers_dup, 0);

    // 3. E-value and bitscore filtering on HMMER tblout and BLAST m8 rejects weak hits.
    let weak_tbl = dir.join("weak.tbl");
    fs::write(
        &weak_tbl,
        "s1.ctg000001l_1 - RPL3 KOG0831 1e-80 300.0 0.0 1e-80 300.0 0.0 1.0 1 0 0 1 1 1 1 -\n\
         tig00000002_2   - RPL3 KOG0831 5.0   2.1   0.0 5.0   2.1   0.0 1.0 1 0 0 1 1 1 1 -\n\
         k141_3_9        - RPS3 KOG0889 1e-7  15.0  0.0 1e-7  15.0  0.0 1.0 1 0 0 1 1 1 1 -\n",
    )
    .unwrap();
    let weak_hits = parse_external_hits(&weak_tbl, &cat).unwrap();
    let row_weak = score_bin_qc("weak", &ctgs, &cat, Some(&weak_hits), "external_hits", 1);
    assert_eq!(row_weak.markers_found, 1);
    assert_eq!(row_weak.markers_dup, 0);
    assert_eq!(row_weak.contamination_pct, 0.0);

    let blast_m8 = dir.join("blast.m8");
    fs::write(
        &blast_m8,
        "s1.ctg000001l_1\tRPL3\t95.0\t200\t10\t0\t1\t200\t1\t200\t1e-60\t220.0\n\
         tig00000002_2\tRPL3\t30.0\t40\t28\t1\t1\t40\t1\t40\t2.5\t18.0\n",
    )
    .unwrap();
    let blast_hits = parse_external_hits(&blast_m8, &cat).unwrap();
    let row_blast = score_bin_qc("blast", &ctgs, &cat, Some(&blast_hits), "external_hits", 1);
    assert_eq!(row_blast.markers_found, 1);
    assert_eq!(row_blast.markers_dup, 0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_qc_builtin_motif_random_5mb_low_false_positives() {
    let cat = builtin_euk60_catalog();
    for (seed, gc) in [(801u64, 0.30), (802, 0.45), (803, 0.65)] {
        let mut rng = Rng64::new(seed);
        let recs: Vec<ContigRecord> = (0..100)
            .map(|i| synth_euk_contig(&format!("r{i}"), 50_000, gc, 1.0, &mut rng))
            .collect();
        let row = score_bin_qc("rnd", &recs, &cat, None, "builtin_60", 2);
        assert!(
            row.markers_found <= 1,
            "expected <= 1 spurious family on random 5 Mb DNA at GC={:.2}, got {}",
            gc,
            row.markers_found
        );
    }
}

#[test]
fn test_peel_bins_dir_preserves_short_contigs_matching_tsv() {
    let dir = temp_test_dir("peel_short_ctg");
    let mut rng = Rng64::new(909);
    let mut recs = Vec::new();
    let mut c2b = Vec::new();
    for i in 0..10 {
        let cid = format!("z_{i}");
        recs.push(synth_euk_contig(&cid, 2500, 0.45, 1.0, &mut rng));
        c2b.push(format!("{cid}\tbinZ"));
    }
    // Include an 800 bp contig shorter than default --min-contig-len (1000).
    recs.push(synth_euk_contig("Z_short", 800, 0.45, 1.0, &mut rng));
    c2b.push("Z_short\tbinZ".to_string());

    let fa = dir.join("asm.fa");
    let bins_in = dir.join("in.tsv");
    let bins_out = dir.join("out.tsv");
    let bins_dir = dir.join("peel_bins");
    write_fasta(&fa, &recs);
    fs::write(&bins_in, c2b.join("\n") + "\n").unwrap();

    run_peel(&PeelArgs {
        fasta: fa,
        bins: bins_in,
        out: bins_out.clone(),
        bins_dir: Some(bins_dir.clone()),
        min_contig_len: 1000,
        threads: 2,
        ..PeelArgs::default()
    })
    .unwrap();

    let out_pairs = read_contig2bin(&bins_out).unwrap();
    assert_eq!(out_pairs.len(), 11);
    let (bin_recs, _) = read_fasta_filtered(&bins_dir.join("binZ.fa"), 0, None).unwrap();
    assert_eq!(bin_recs.len(), 11);
    assert!(bin_recs.iter().any(|r| r.id == "Z_short" && r.seq.len() == 800));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_qc_min_len_filter_does_not_reassign_hit_owner() {
    let dir = temp_test_dir("qc_post_filter_owner");
    let fa = dir.join("asm.fa");
    let bins = dir.join("bins.tsv");
    let markers = dir.join("markers.tsv");
    let hits = dir.join("hits.tsv");
    let out1 = dir.join("qc_m1.tsv");
    let out5 = dir.join("qc_m5.tsv");

    fs::write(&fa, ">x\nACGTACGTACGTACGT\n>x_1\nAC\n").unwrap();
    fs::write(&bins, "x\tA\nx_1\tB\n").unwrap();
    fs::write(&markers, "X1\tX1\tX1\tAAAAAAAA\n").unwrap();
    fs::write(&hits, "x_1\tX1\n").unwrap();

    // At min_contig_len = 1: B gets the hit (100%, HQ) and A stays at 0% (LQ).
    run_qc(&QcArgs {
        fasta: Some(fa.clone()),
        bins: Some(bins.clone()),
        hits: Some(hits.clone()),
        euk_markers: Some(markers.clone()),
        out: out1.clone(),
        min_contig_len: 1,
        threads: 1,
        ..QcArgs::default()
    })
    .unwrap();
    let t1 = fs::read_to_string(&out1).unwrap();
    let row_a1 = t1.lines().find(|l| l.starts_with("A\t")).unwrap();
    let row_b1 = t1.lines().find(|l| l.starts_with("B\t")).unwrap();
    assert!(row_a1.contains("\t0.00\t0.00\tLQ\t"), "A at m=1: {}", row_a1);
    assert!(row_b1.contains("\t100.00\t0.00\tHQ\t"), "B at m=1: {}", row_b1);

    // At min_contig_len = 5: x_1 is filtered out, yet exact ownership stays with x_1 so A remains 0% (LQ).
    run_qc(&QcArgs {
        fasta: Some(fa.clone()),
        bins: Some(bins.clone()),
        hits: Some(hits),
        euk_markers: Some(markers.clone()),
        out: out5.clone(),
        min_contig_len: 5,
        threads: 1,
        ..QcArgs::default()
    })
    .unwrap();
    let t5 = fs::read_to_string(&out5).unwrap();
    let row_a5 = t5.lines().find(|l| l.starts_with("A\t")).unwrap();
    assert!(
        row_a5.contains("\t0.00\t0.00\tLQ\t"),
        "A must stay 0% when x_1 is filtered out: {}",
        row_a5
    );

    // Genuine ORF suffix x_2 (not an input contig ID) still resolves to contig x in bin A.
    let hits_orf = dir.join("hits_orf.tsv");
    let out_orf = dir.join("qc_orf.tsv");
    fs::write(&hits_orf, "x_2\tX1\n").unwrap();
    run_qc(&QcArgs {
        fasta: Some(fa),
        bins: Some(bins),
        hits: Some(hits_orf),
        euk_markers: Some(markers),
        out: out_orf.clone(),
        min_contig_len: 5,
        threads: 1,
        ..QcArgs::default()
    })
    .unwrap();
    let torf = fs::read_to_string(&out_orf).unwrap();
    let row_aorf = torf.lines().find(|l| l.starts_with("A\t")).unwrap();
    assert!(row_aorf.contains("\t100.00\t0.00\tHQ\t"), "ORF hit on x: {}", row_aorf);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_qc_external_hits_numeric_domtblout_malformed_fields_and_nonfinite_limits() {
    let dir = temp_test_dir("qc_format_checks");
    let markers_p = dir.join("markers.tsv");
    fs::write(&markers_p, "X1\tX1\tX1\tAAAAAAAA\n").unwrap();
    let cat = load_custom_markers(&markers_p).unwrap();

    // 1. Numeric query_name `123` with accession `X1` in domtblout must not be hijacked by BLAST m8.
    let num_dom = dir.join("numeric.dom");
    fs::write(
        &num_dom,
        "x - 16 123 X1 16 1e-20 80.0 0.0 1 1 1e-20 1e-20 80.0 0.0 1 16 1 16 1 16 0.99 -\n",
    )
    .unwrap();
    let parsed_dom = parse_external_hits_with_thresholds(&num_dom, &cat, 1e-5, 30.0).unwrap();
    assert_eq!(parsed_dom.hits.len(), 1);
    assert_eq!(parsed_dom.hits[0].raw_target, "x");

    // 2. Standard tblout with E-value = NA must return Err (never fall through to generic TSV).
    let bad_eval = dir.join("bad_eval.tbl");
    fs::write(
        &bad_eval,
        "x - X1 - NA 1.0 0.0 1e-10 40.0 0.0 1.0 1 0 0 1 1 1 1 -\n",
    )
    .unwrap();
    assert!(parse_external_hits_with_thresholds(&bad_eval, &cat, 1e-5, 30.0).is_err());

    // 3. Standard tblout with valid E-value and score = NA must return Err (never bypass min_bitscore).
    let bad_score = dir.join("bad_score.tbl");
    fs::write(
        &bad_score,
        "x - X1 - 1e-50 NA 0.0 1e-50 40.0 0.0 1.0 1 0 0 1 1 1 1 -\n",
    )
    .unwrap();
    assert!(parse_external_hits_with_thresholds(&bad_score, &cat, 1e-5, 30.0).is_err());

    // 4. Non-finite limits (NaN / Inf / negative E-value) must be rejected.
    let good_tbl = dir.join("good.tbl");
    fs::write(
        &good_tbl,
        "x - X1 - 1.0 5.0 0.0 1.0 5.0 0.0 1.0 1 0 0 1 1 1 1 -\n",
    )
    .unwrap();
    assert!(parse_external_hits_with_thresholds(&good_tbl, &cat, f64::NAN, 30.0).is_err());
    assert!(parse_external_hits_with_thresholds(&good_tbl, &cat, 1e-5, f64::NAN).is_err());
    assert!(parse_external_hits_with_thresholds(&good_tbl, &cat, -1.0, 30.0).is_err());
    assert!(parse_external_hits_with_thresholds(&good_tbl, &cat, f64::INFINITY, 30.0).is_err());

    // CLI parser also rejects NaN limits.
    let cli_nan = crate::parse_qc(&[
        "--fasta".into(),
        "a.fa".into(),
        "-o".into(),
        "out.tsv".into(),
        "--max-evalue".into(),
        "NaN".into(),
        "--min-bitscore".into(),
        "NaN".into(),
    ]);
    assert!(cli_nan.is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_peel_rejects_unmatched_mapping_ids_before_publishing_outputs() {
    let dir = temp_test_dir("peel_unmatched");
    let fa = dir.join("asm.fa");
    let bins_in = dir.join("in.tsv");
    let bins_out = dir.join("out.tsv");
    let bins_dir = dir.join("bins_out");

    fs::write(&fa, ">x\nACGTACGTACGTACGT\n").unwrap();
    fs::write(&bins_in, "x\tA\ny\tB\n").unwrap();

    let err = run_peel(&PeelArgs {
        fasta: fa.clone(),
        bins: bins_in,
        out: bins_out.clone(),
        bins_dir: Some(bins_dir.clone()),
        min_contig_len: 1,
        threads: 1,
        ..PeelArgs::default()
    })
    .unwrap_err();
    assert!(err.contains("absent from FASTA"), "err: {}", err);
    assert!(err.contains("y"), "err: {}", err);
    assert!(!bins_out.exists(), "output TSV must not be published on unmatched IDs");
    assert!(!bins_dir.exists(), "bins_dir must not be published on unmatched IDs");

    // Direct streaming writer also diagnoses missing mapped contigs and handles valid streaming cleanly.
    let mut good_map = HashMap::new();
    good_map.insert("x".to_string(), "A".to_string());
    let n_bins = write_bins_fasta_from_file(&fa, &bins_dir, &good_map).unwrap();
    assert_eq!(n_bins, 1);
    let a_txt = fs::read_to_string(bins_dir.join("A.fa")).unwrap();
    assert_eq!(a_txt, ">x\nACGTACGTACGTACGT\n");

    let mut bad_map = good_map.clone();
    bad_map.insert("y".to_string(), "B".to_string());
    assert!(write_bins_fasta_from_file(&fa, &dir.join("bad_bins"), &bad_map).is_err());

    let _ = fs::remove_dir_all(&dir);
}
