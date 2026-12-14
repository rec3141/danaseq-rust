use std::collections::HashMap;
use std::fs;
use std::io::{Cursor, Read};
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use skani_coverm_rs::ani::{
    compare_sketches, compute_dist_parallel, compute_triangle_parallel, format_phylip_triangle,
    format_skani_tsv, sketch_contigs, sketch_fasta_file, AniConfig,
};
use skani_coverm_rs::cluster::{
    cluster_genomes, AfCriterion, ClusterConfig, GenomeQuality, LinkageMethod,
};
use skani_coverm_rs::coverm::{
    format_coverm_tsv, profile_multi_bam, CovermConfig, CovermMethod, GenomeBin, MinIdentityPolicy,
};
use skani_coverm_rs::skdb::{load_skdb, save_skdb};
use skani_coverm_rs::zlib::{compress_bgzf, BgzfParallelReader, BgzfSeqReader};

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next() >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

fn random_dna(len: usize, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut rng = Lcg(seed);
    (0..len)
        .map(|_| BASES[(rng.next() >> 62) as usize])
        .collect()
}

fn mutate_dna(seq: &[u8], sub_rate: f64, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut rng = Lcg(seed);
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq {
        if rng.next_f64() < sub_rate {
            let cur = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
            let delta = 1 + ((rng.next() >> 60) as usize % 3);
            out.push(BASES[(cur + delta) % 4]);
        } else {
            out.push(b);
        }
    }
    out
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn unique_tmp_dir(tag: &str) -> PathBuf {
    let ns = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("skani_coverm_test_{}_{}", tag, ns));
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Encodes a minimal valid BGZF-compressed BAM file in pure Rust for testing.
struct SyntheticBamRecord {
    ref_id: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    qname: &'static str,
    cigar_ops: Vec<(u32, u32)>, // (op_code, len): 0=M, 1=I, 2=D, 4=S
    seq_len: usize,
    nm: Option<u32>,
}

fn build_synthetic_bam(contigs: &[(&str, u32)], records: &[SyntheticBamRecord], sorted: bool) -> Vec<u8> {
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let hdr_text = if sorted {
        "@HD\tVN:1.6\tSO:coordinate\n"
    } else {
        "@HD\tVN:1.6\tSO:unsorted\n"
    };
    raw.extend_from_slice(&(hdr_text.len() as u32).to_le_bytes());
    raw.extend_from_slice(hdr_text.as_bytes());
    raw.extend_from_slice(&(contigs.len() as u32).to_le_bytes());
    for &(name, len) in contigs {
        let mut nb = name.as_bytes().to_vec();
        nb.push(0);
        raw.extend_from_slice(&(nb.len() as u32).to_le_bytes());
        raw.extend_from_slice(&nb);
        raw.extend_from_slice(&len.to_le_bytes());
    }

    for rec in records {
        let mut qname = rec.qname.as_bytes().to_vec();
        qname.push(0);
        let l_read_name = qname.len() as u8;
        let n_cigar_op = rec.cigar_ops.len() as u16;
        let seq_bytes = (rec.seq_len + 1) / 2;
        let mut aux = Vec::new();
        if let Some(nm) = rec.nm {
            aux.extend_from_slice(b"NMi");
            aux.extend_from_slice(&(nm as i32).to_le_bytes());
        }
        let block_size =
            32 + qname.len() + rec.cigar_ops.len() * 4 + seq_bytes + rec.seq_len + aux.len();
        raw.extend_from_slice(&(block_size as u32).to_le_bytes());
        raw.extend_from_slice(&rec.ref_id.to_le_bytes());
        raw.extend_from_slice(&rec.pos.to_le_bytes());
        raw.push(l_read_name);
        raw.push(rec.mapq);
        raw.extend_from_slice(&0u16.to_le_bytes()); // bin
        raw.extend_from_slice(&n_cigar_op.to_le_bytes());
        raw.extend_from_slice(&rec.flag.to_le_bytes());
        raw.extend_from_slice(&(rec.seq_len as i32).to_le_bytes());
        raw.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        raw.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        raw.extend_from_slice(&0i32.to_le_bytes()); // tlen
        raw.extend_from_slice(&qname);
        for &(op, len) in &rec.cigar_ops {
            let word = (len << 4) | (op & 0xF);
            raw.extend_from_slice(&word.to_le_bytes());
        }
        raw.extend(std::iter::repeat(0x11u8).take(seq_bytes)); // packed 'A' bases
        raw.extend(std::iter::repeat(30u8).take(rec.seq_len)); // Phred 30
        raw.extend_from_slice(&aux);
    }

    compress_bgzf(&raw).expect("compress synthetic BAM")
}

#[test]
fn ani_planted_accuracy_99_5_to_85() {
    let base = random_dna(1_000_000, 42);
    let cfg = AniConfig::default();
    let ref_sk = sketch_contigs("ref.fa".to_string(), &[("chr1", &base)], &cfg);

    let targets = [99.5, 97.0, 95.0, 90.0, 85.0];
    let mut abs_errs = Vec::new();

    for (idx, &true_ani) in targets.iter().enumerate() {
        let mut_rate = (100.0 - true_ani) / 100.0;
        let mutated = mutate_dna(&base, mut_rate, 100 + idx as u64);
        let qry_sk = sketch_contigs(format!("q_{}.fa", true_ani), &[("chr1", &mutated)], &cfg);
        let res = compare_sketches(&ref_sk, &qry_sk, 0, 1, &cfg)
            .unwrap_or_else(|| panic!("expected alignment at {}% ANI", true_ani));

        let err = (res.ani - true_ani).abs();
        abs_errs.push(err);
        assert!(
            err < 0.7,
            "ANI error too high at planted {}%: got {:.3}% (kmer={:.3}%, base={:?}, err={:.3}%)",
            true_ani,
            res.ani,
            res.ani_kmer,
            res.ani_base,
            err
        );
        assert!(
            res.af_ref > 95.0 && res.af_query > 95.0,
            "expected >95% AF at {}% ANI, got ref={:.2}%, qry={:.2}%",
            true_ani,
            res.af_ref,
            res.af_query
        );
    }

    let mae = abs_errs.iter().sum::<f64>() / (abs_errs.len() as f64);
    assert!(
        mae < 0.40,
        "ANI MAE across 99.5%..85.0% must be < 0.40%, got {:.4}% (errs={:?})",
        mae,
        abs_errs
    );
}

#[test]
fn ani_reverse_complement_invariance() {
    let base = random_dna(600_000, 777);
    let rc_mut = revcomp(&mutate_dna(&base, 0.04, 888)); // 96.0% ANI on opposite strand
    let cfg = AniConfig::default();
    let s1 = sketch_contigs("fwd.fa".to_string(), &[("c1", &base)], &cfg);
    let s2 = sketch_contigs("rev.fa".to_string(), &[("c1", &rc_mut)], &cfg);
    let res = compare_sketches(&s1, &s2, 0, 1, &cfg).expect("RC alignment");
    assert!(
        (res.ani - 96.0).abs() < 0.5,
        "RC ANI mismatch: got {:.3}%",
        res.ani
    );
    assert!(res.af_ref > 95.0 && res.af_query > 95.0);
}

#[test]
fn ani_shared_plasmid_mge_trap() {
    let chr_a = random_dna(1_000_000, 1111);
    let chr_b = random_dna(1_000_000, 2222);
    let shared_plasmid = random_dna(50_000, 3333);

    let cfg = AniConfig::default();
    let sk_a = sketch_contigs(
        "species_a.fa".to_string(),
        &[("chrA", &chr_a), ("plasmid_shared", &shared_plasmid)],
        &cfg,
    );
    let sk_b = sketch_contigs(
        "species_b.fa".to_string(),
        &[("chrB", &chr_b), ("plasmid_shared", &shared_plasmid)],
        &cfg,
    );

    let res = compare_sketches(&sk_a, &sk_b, 0, 1, &cfg).expect("shared plasmid chain detected");
    assert!(
        res.ani > 99.5,
        "shared identical plasmid should yield ~100% local ANI, got {:.2}%",
        res.ani
    );
    assert!(
        res.af_ref > 3.5 && res.af_ref < 6.5 && res.af_query > 3.5 && res.af_query < 6.5,
        "expected ~4.76% AF from 50kb/1.05Mb plasmid, got ref={:.2}%, qry={:.2}%",
        res.af_ref,
        res.af_query
    );

    // Clustering at species level (--ani 95 --af 15) must NOT merge these two unrelated species.
    let cl_cfg = ClusterConfig {
        ani_threshold: 95.0,
        af_threshold: 15.0,
        method: LinkageMethod::Single,
        af_criterion: AfCriterion::Max,
    };
    let clusters = cluster_genomes(&[sk_a, sk_b], &[res], &cl_cfg, None);
    let distinct_clusters: std::collections::HashSet<usize> =
        clusters.iter().map(|c| c.cluster_id).collect();
    assert_eq!(
        distinct_clusters.len(),
        2,
        "MGE plasmid trap must remain 2 separate species clusters"
    );
}

#[test]
fn ani_cluster_species_95_and_strain_99_with_quality() {
    let sp1_base = random_dna(600_000, 5001);
    let sp1_strain_b = mutate_dna(&sp1_base, 0.004, 5002); // ~99.6% ANI
    let sp1_distant = mutate_dna(&sp1_base, 0.030, 5003); // ~97.0% ANI
    let sp2_base = random_dna(600_000, 5004); // unrelated species

    let cfg = AniConfig::default();
    let sketches = vec![
        sketch_contigs("sp1_a.fa".to_string(), &[("c1", &sp1_base)], &cfg),
        sketch_contigs("sp1_b.fa".to_string(), &[("c1", &sp1_strain_b)], &cfg),
        sketch_contigs("sp1_c.fa".to_string(), &[("c1", &sp1_distant)], &cfg),
        sketch_contigs("sp2.fa".to_string(), &[("c1", &sp2_base)], &cfg),
    ];
    let pairs = compute_triangle_parallel(&sketches, &cfg, false);

    let mut qmap = HashMap::new();
    qmap.insert(
        "sp1_a".to_string(),
        GenomeQuality {
            completeness: 88.0,
            contamination: 2.0,
        },
    );
    qmap.insert(
        "sp1_b".to_string(),
        GenomeQuality {
            completeness: 99.0,
            contamination: 0.5,
        },
    );
    qmap.insert(
        "sp1_c".to_string(),
        GenomeQuality {
            completeness: 92.0,
            contamination: 1.0,
        },
    );
    qmap.insert(
        "sp2".to_string(),
        GenomeQuality {
            completeness: 95.0,
            contamination: 0.5,
        },
    );

    // Species clustering at 95% ANI, 15% AF -> 2 clusters; sp1_b must be chosen as representative of sp1.
    for method in [LinkageMethod::Single, LinkageMethod::Average] {
        let sp_cfg = ClusterConfig {
            ani_threshold: 95.0,
            af_threshold: 15.0,
            method,
            af_criterion: AfCriterion::Max,
        };
        let sp_assign = cluster_genomes(&sketches, &pairs, &sp_cfg, Some(&qmap));
        let n_clusters: std::collections::HashSet<usize> =
            sp_assign.iter().map(|a| a.cluster_id).collect();
        assert_eq!(n_clusters.len(), 2, "expected 2 species clusters for {:?}", method);

        let sp1_rep = sp_assign
            .iter()
            .find(|a| a.cluster_size == 3 && a.is_representative)
            .expect("3-member sp1 cluster rep");
        assert_eq!(
            sketches[sp1_rep.genome_idx].file_path, "sp1_b.fa",
            "highest-quality genome sp1_b must be representative"
        );
    }

    // Strain clustering at 99% ANI, 50% AF -> 3 clusters (sp1_a+sp1_b, sp1_c, sp2).
    let st_cfg = ClusterConfig {
        ani_threshold: 99.0,
        af_threshold: 50.0,
        method: LinkageMethod::Single,
        af_criterion: AfCriterion::Max,
    };
    let st_assign = cluster_genomes(&sketches, &pairs, &st_cfg, Some(&qmap));
    let n_strains: std::collections::HashSet<usize> =
        st_assign.iter().map(|a| a.cluster_id).collect();
    assert_eq!(n_strains.len(), 3, "expected 3 strain clusters at 99% ANI");
}

#[test]
fn ani_sketch_skdb_roundtrip_and_search() {
    let dir = unique_tmp_dir("skdb");
    let seq1 = random_dna(300_000, 9001);
    let seq2 = mutate_dna(&seq1, 0.02, 9002); // 98% ANI

    let cfg = AniConfig::default();
    let sk1 = sketch_contigs("g1.fa".to_string(), &[("c1", &seq1)], &cfg);
    let sk2 = sketch_contigs("g2.fa".to_string(), &[("c1", &seq2)], &cfg);

    let db_path = dir.join("test.skdb");
    save_skdb(&db_path, &[sk1.clone()]).expect("save_skdb");
    let loaded = load_skdb(&db_path).expect("load_skdb");

    assert_eq!(loaded.len(), 1);
    assert_eq!(loaded[0].file_path, sk1.file_path);
    assert_eq!(loaded[0].total_len, sk1.total_len);
    assert_eq!(loaded[0].n50, sk1.n50);
    assert_eq!(loaded[0].markers, sk1.markers);
    assert_eq!(loaded[0].kmer_table, sk1.kmer_table);
    assert_eq!(loaded[0].flanks, sk1.flanks);

    let direct = compute_dist_parallel(&[sk1], &[sk2.clone()], &cfg);
    let searched = compute_dist_parallel(&loaded, &[sk2], &cfg);
    assert_eq!(direct.len(), 1);
    assert_eq!(searched.len(), 1);
    assert!((direct[0].ani - searched[0].ani).abs() < 1e-12);
    assert!((direct[0].af_ref - searched[0].af_ref).abs() < 1e-12);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn bgzf_and_gzip_fasta_io_roundtrip() {
    let dir = unique_tmp_dir("bgzf");
    let mut payload = Vec::with_capacity(180_000);
    for i in 0..180_000usize {
        payload.push(((i * 31 + 7) & 0xff) as u8);
    }
    let bgz = compress_bgzf(&payload).expect("compress_bgzf");

    let mut seq_r = BgzfSeqReader::new(Cursor::new(bgz.clone())).expect("BgzfSeqReader");
    let mut out_seq = Vec::new();
    seq_r.read_to_end(&mut out_seq).expect("read seq");
    assert_eq!(out_seq, payload);

    let bgz_path = dir.join("multi.bgz");
    fs::write(&bgz_path, &bgz).unwrap();
    let mut par_r = BgzfParallelReader::open(&bgz_path, 2).expect("BgzfParallelReader");
    let mut out_par = Vec::new();
    par_r.read_to_end(&mut out_par).expect("read par");
    assert_eq!(out_par, payload);

    // Gzipped FASTA (BGZF is valid gzip) must sketch identically to plain FASTA.
    let dna = random_dna(150_000, 4242);
    let fasta_bytes = format!(">contig_gz\n{}\n", String::from_utf8(dna).unwrap()).into_bytes();
    let plain_fa = dir.join("g.fa");
    let gz_fa = dir.join("g.fa.gz");
    fs::write(&plain_fa, &fasta_bytes).unwrap();
    fs::write(&gz_fa, compress_bgzf(&fasta_bytes).unwrap()).unwrap();

    let cfg = AniConfig::default();
    let sk_plain = sketch_fasta_file(&plain_fa, &cfg).expect("sketch plain");
    let sk_gz = sketch_fasta_file(&gz_fa, &cfg).expect("sketch gz");
    assert_eq!(sk_plain.total_len, sk_gz.total_len);
    assert_eq!(sk_plain.kmer_table, sk_gz.kmer_table);
    assert_eq!(sk_plain.flanks, sk_gz.flanks);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_genome_trimmed_mean_repeat_spike_and_metrics() {
    let dir = unique_tmp_dir("coverm_spike");

    // g1: 10,000 bp contig with exact 10x uniform coverage + 100x spike on first 200 bp (2% of length).
    // g2: 10,000 bp contig with exact 2x coverage over 5,000 bp (covered_fraction = 0.50).
    // Plus 200 unmapped primary reads.
    let mut records = Vec::new();
    // 10x uniform across g1 (1000 reads of 100 bp)
    for rep in 0..10 {
        for blk in 0..100 {
            let _ = rep;
            records.push(SyntheticBamRecord {
                ref_id: 0,
                pos: blk * 100,
                mapq: 60,
                flag: 0,
                qname: "u1",
                cigar_ops: vec![(0, 100)],
                seq_len: 100,
                nm: Some(0),
            });
        }
    }
    // 100x repeat spike on [0, 200) of g1 (200 reads of 100 bp -> depth 110x on 2% of genome!)
    for _ in 0..100 {
        for blk in 0..2 {
            records.push(SyntheticBamRecord {
                ref_id: 0,
                pos: blk * 100,
                mapq: 60,
                flag: 0,
                qname: "sp",
                cigar_ops: vec![(0, 100)],
                seq_len: 100,
                nm: Some(0),
            });
        }
    }
    // Sort g1 reads by pos for coordinate-sorted BAM validity.
    records.sort_by_key(|r| (r.ref_id, r.pos));

    // g2: 2x over [0, 5000) -> 100 reads of 100 bp.
    let mut g2_recs = Vec::new();
    for _ in 0..2 {
        for blk in 0..50 {
            g2_recs.push(SyntheticBamRecord {
                ref_id: 1,
                pos: blk * 100,
                mapq: 60,
                flag: 0,
                qname: "u2",
                cigar_ops: vec![(0, 100)],
                seq_len: 100,
                nm: Some(0),
            });
        }
    }
    g2_recs.sort_by_key(|r| r.pos);
    records.extend(g2_recs);

    // 200 unmapped primary reads.
    for _ in 0..200 {
        records.push(SyntheticBamRecord {
            ref_id: -1,
            pos: -1,
            mapq: 0,
            flag: 4,
            qname: "un",
            cigar_ops: vec![],
            seq_len: 100,
            nm: None,
        });
    }

    let bam_path = dir.join("spike.bam");
    fs::write(
        &bam_path,
        build_synthetic_bam(&[("c_g1", 10_000), ("c_g2", 10_000)], &records, true),
    )
    .unwrap();

    let bins = vec![
        GenomeBin {
            name: "g1".to_string(),
            contigs: vec![("c_g1".to_string(), 10_000)],
        },
        GenomeBin {
            name: "g2".to_string(),
            contigs: vec![("c_g2".to_string(), 10_000)],
        },
    ];

    let cfg = CovermConfig {
        methods: vec![
            CovermMethod::RelativeAbundance,
            CovermMethod::TrimmedMean,
            CovermMethod::Mean,
            CovermMethod::CoveredFraction,
            CovermMethod::CoveredBases,
            CovermMethod::Rpkm,
            CovermMethod::Tpm,
            CovermMethod::Count,
        ],
        min_read_percent_identity: MinIdentityPolicy::Fixed(95.0),
        min_read_aligned_percent: 75.0,
        min_covered_fraction: 0.10,
        trim_min: 5.0,
        trim_max: 95.0,
        ..Default::default()
    };

    let (names, profiles) = profile_multi_bam(&[bam_path], Some(&bins), &cfg).expect("coverm");
    assert_eq!(names, vec!["g1", "g2"]);
    let p = &profiles[0];
    let g1 = &p.entities[0];
    let g2 = &p.entities[1];

    // g1 mean is inflated by the 100x spike: (9800*10 + 200*110)/10000 = 12.0.
    // g1 trimmed_mean (dropping top 5% & bottom 5%) drops the entire 2% spike -> EXACTLY 10.0!
    assert!((g1.mean - 12.0).abs() < 1e-9, "g1 mean={}", g1.mean);
    assert!(
        (g1.trimmed_mean - 10.0).abs() < 1e-9,
        "g1 trimmed_mean must be immune to 100x spike: got {}",
        g1.trimmed_mean
    );
    assert!((g1.covered_fraction - 1.0).abs() < 1e-9);
    assert_eq!(g1.covered_bases, 10_000);
    assert_eq!(g1.count, 1200);

    // g2 has 50% covered at 2x -> mean = 1.0, covered_fraction = 0.50, count = 100.
    assert!((g2.mean - 1.0).abs() < 1e-9, "g2 mean={}", g2.mean);
    assert!((g2.covered_fraction - 0.50).abs() < 1e-9);
    assert_eq!(g2.covered_bases, 5_000);
    assert_eq!(g2.count, 100);

    // Total primary reads = 1200 + 100 + 200 = 1500. Unmapped = 200/1500 = 13.333333%.
    assert!((p.unmapped_pct - (200.0 / 1500.0 * 100.0)).abs() < 1e-6);
    let total_rel = p.unmapped_pct + g1.relative_abundance + g2.relative_abundance;
    assert!(
        (total_rel - 100.0).abs() < 1e-6,
        "relative_abundance + unmapped must sum to 100.0%, got {}",
        total_rel
    );

    // RPKM & TPM exact check: passing_reads = 1300, lengths = 10kb each.
    let exp_rpkm_g1 = 1200.0 * 1e9 / (10_000.0 * 1300.0);
    let exp_tpm_g1 = 1e6 * (1200.0 / 1300.0);
    assert!((g1.rpkm - exp_rpkm_g1).abs() < 1e-4);
    assert!((g1.tpm - exp_tpm_g1).abs() < 1e-4);
    assert!(((g1.tpm + g2.tpm) - 1e6).abs() < 1e-4);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_filtering_identity_aligned_proper_pairs_and_min_cov() {
    let dir = unique_tmp_dir("coverm_filt");
    let records = vec![
        // Good proper pair read (100% ID, 100% aligned): PASSES.
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0x1 | 0x2,
            qname: "ok",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        // Low identity read (NM=10 on 100M -> 90% < 95%): FILTERED.
        SyntheticBamRecord {
            ref_id: 0,
            pos: 100,
            mapq: 60,
            flag: 0x1 | 0x2,
            qname: "lowid",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(10),
        },
        // Soft-clipped read (50M50S -> 50% aligned < 75%): FILTERED.
        SyntheticBamRecord {
            ref_id: 0,
            pos: 200,
            mapq: 60,
            flag: 0x1 | 0x2,
            qname: "clip",
            cigar_ops: vec![(0, 50), (4, 50)],
            seq_len: 100,
            nm: Some(0),
        },
        // Improper pair (paired 0x1 without 0x2): FILTERED by --proper-pairs-only.
        SyntheticBamRecord {
            ref_id: 0,
            pos: 300,
            mapq: 60,
            flag: 0x1,
            qname: "improp",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        // Supplementary alignment (0x800): FILTERED by --exclude-supplementary.
        SyntheticBamRecord {
            ref_id: 0,
            pos: 400,
            mapq: 60,
            flag: 0x800,
            qname: "supp",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        // Single read on c2 (100 / 2000 = 5% < 10% min_covered_fraction): gated to 0 mean!
        SyntheticBamRecord {
            ref_id: 1,
            pos: 0,
            mapq: 60,
            flag: 0x1 | 0x2,
            qname: "sparse",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
    ];

    let bam_path = dir.join("filt.bam");
    fs::write(
        &bam_path,
        build_synthetic_bam(&[("c1", 500), ("c2", 2000)], &records, true),
    )
    .unwrap();

    let cfg = CovermConfig {
        methods: vec![CovermMethod::Mean, CovermMethod::CoveredFraction, CovermMethod::Count],
        min_read_percent_identity: MinIdentityPolicy::Fixed(95.0),
        min_read_aligned_percent: 75.0,
        min_covered_fraction: 0.10,
        exclude_supplementary: true,
        proper_pairs_only: true,
        ..Default::default()
    };

    let (names, profiles) = profile_multi_bam(&[bam_path], None, &cfg).expect("coverm-contig");
    assert_eq!(names, vec!["c1", "c2"]);
    let c1 = &profiles[0].entities[0];
    let c2 = &profiles[0].entities[1];

    // Only the single valid read should survive on c1 (100/500 = 0.20 covered, 0.20 mean).
    assert_eq!(c1.count, 1);
    assert!((c1.covered_fraction - 0.20).abs() < 1e-9);
    assert!((c1.mean - 0.20).abs() < 1e-9);

    // c2 has 5% covered (< 10% threshold) -> mean gated to 0.0 while covered_fraction reports 0.05.
    assert!((c2.covered_fraction - 0.05).abs() < 1e-9);
    assert_eq!(c2.mean, 0.0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_sam_vs_bam_exact_parity() {
    let dir = unique_tmp_dir("sam_bam");
    let records = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "r1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(1),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 50,
            mapq: 60,
            flag: 0,
            qname: "r2",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
    ];
    let bam_path = dir.join("p.bam");
    fs::write(&bam_path, build_synthetic_bam(&[("c1", 200)], &records, true)).unwrap();

    let sam_path = dir.join("p.sam");
    let seq100 = "A".repeat(100);
    let qual100 = "I".repeat(100);
    let sam_txt = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:200\nr1\t0\tc1\t1\t60\t100M\t*\t0\t0\t{s}\t{q}\tNM:i:1\nr2\t0\tc1\t51\t60\t100M\t*\t0\t0\t{s}\t{q}\tNM:i:0\n",
        s = seq100,
        q = qual100
    );
    fs::write(&sam_path, sam_txt).unwrap();

    let cfg = CovermConfig {
        methods: vec![
            CovermMethod::TrimmedMean,
            CovermMethod::Mean,
            CovermMethod::CoveredFraction,
            CovermMethod::Rpkm,
            CovermMethod::Tpm,
        ],
        min_read_percent_identity: MinIdentityPolicy::Fixed(95.0),
        min_covered_fraction: 0.10,
        ..Default::default()
    };

    let (_, p_bam) = profile_multi_bam(&[bam_path], None, &cfg).expect("bam");
    let (_, p_sam) = profile_multi_bam(&[sam_path], None, &cfg).expect("sam");
    assert!((p_bam[0].entities[0].mean - p_sam[0].entities[0].mean).abs() < 1e-12);
    assert!((p_bam[0].entities[0].trimmed_mean - p_sam[0].entities[0].trimmed_mean).abs() < 1e-12);
    assert!(
        (p_bam[0].entities[0].covered_fraction - p_sam[0].entities[0].covered_fraction).abs()
            < 1e-12
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn threads_1_vs_2_determinism_ani_and_coverm() {
    let dir = unique_tmp_dir("det");

    // 1. ANI triangle determinism (1 thread vs 2 threads).
    let g0 = random_dna(250_000, 101);
    let g1 = mutate_dna(&g0, 0.015, 102);
    let g2 = mutate_dna(&g0, 0.040, 103);
    let g3 = random_dna(250_000, 104);

    let mut cfg1 = AniConfig::default();
    cfg1.threads = 1;
    let mut cfg2 = AniConfig::default();
    cfg2.threads = 2;

    let sks: Vec<_> = [("g0", &g0), ("g1", &g1), ("g2", &g2), ("g3", &g3)]
        .iter()
        .map(|(n, s)| sketch_contigs(format!("{}.fa", n), &[(n, s.as_slice())], &cfg1))
        .collect();

    let res1 = compute_triangle_parallel(&sks, &cfg1, false);
    let res2 = compute_triangle_parallel(&sks, &cfg2, false);
    let mut tsv1 = Vec::new();
    let mut tsv2 = Vec::new();
    format_skani_tsv(&mut tsv1, &sks, &sks, &res1).unwrap();
    format_skani_tsv(&mut tsv2, &sks, &sks, &res2).unwrap();
    assert_eq!(tsv1, tsv2, "ani-triangle output must be identical for -t 1 vs -t 2");

    // 2. Multi-BAM coverm-genome determinism (1 thread vs 2 threads).
    let recs_a = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "a1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 1,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "a2",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
    ];
    let recs_b = vec![SyntheticBamRecord {
        ref_id: 1,
        pos: 50,
        mapq: 60,
        flag: 0,
        qname: "b1",
        cigar_ops: vec![(0, 100)],
        seq_len: 100,
        nm: Some(0),
    }];
    let bam_a = dir.join("a.bam");
    let bam_b = dir.join("b.bam");
    fs::write(
        &bam_a,
        build_synthetic_bam(&[("c1", 200), ("c2", 200)], &recs_a, true),
    )
    .unwrap();
    fs::write(
        &bam_b,
        build_synthetic_bam(&[("c1", 200), ("c2", 200)], &recs_b, true),
    )
    .unwrap();

    let bins = vec![
        GenomeBin {
            name: "bin1".to_string(),
            contigs: vec![("c1".to_string(), 200)],
        },
        GenomeBin {
            name: "bin2".to_string(),
            contigs: vec![("c2".to_string(), 200)],
        },
    ];

    let mut ccfg1 = CovermConfig {
        methods: vec![
            CovermMethod::RelativeAbundance,
            CovermMethod::TrimmedMean,
            CovermMethod::Mean,
            CovermMethod::Rpkm,
            CovermMethod::Tpm,
        ],
        min_covered_fraction: 0.10,
        threads: 1,
        ..Default::default()
    };
    let mut ccfg2 = ccfg1.clone();
    ccfg2.threads = 2;

    let (en1, pr1) = profile_multi_bam(&[bam_a.clone(), bam_b.clone()], Some(&bins), &ccfg1).unwrap();
    let (en2, pr2) = profile_multi_bam(&[bam_a, bam_b], Some(&bins), &ccfg2).unwrap();
    let mut out1 = Vec::new();
    let mut out2 = Vec::new();
    format_coverm_tsv(&mut out1, &en1, &pr1, &ccfg1.methods, true).unwrap();
    format_coverm_tsv(&mut out2, &en2, &pr2, &ccfg2.methods, true).unwrap();
    assert_eq!(out1, out2, "coverm-genome output must be identical for -t 1 vs -t 2");

    ccfg1.threads = 1;
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn phylip_lower_triangle_distance_matrix() {
    let g0 = random_dna(200_000, 601);
    let g1 = mutate_dna(&g0, 0.02, 602);
    let cfg = AniConfig::default();
    let sks = vec![
        sketch_contigs("a.fa".to_string(), &[("c1", &g0)], &cfg),
        sketch_contigs("b.fa".to_string(), &[("c1", &g1)], &cfg),
    ];
    let pairs = compute_triangle_parallel(&sks, &cfg, false);
    let mut buf = Vec::new();
    format_phylip_triangle(&mut buf, &sks, &pairs, true).unwrap();
    let s = String::from_utf8(buf).unwrap();
    let lines: Vec<&str> = s.lines().collect();
    assert_eq!(lines.len(), 3);
    assert_eq!(lines[0], "2");
    assert_eq!(lines[1], "a.fa");
    let cols: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(cols.len(), 2);
    assert_eq!(cols[0], "b.fa");
    let dist: f64 = cols[1].parse().unwrap();
    assert!((dist - 2.0).abs() < 0.5, "expected ~2.0 distance, got {}", dist);
}

#[test]
fn coverm_contig_cli_default_min_covered_fraction_is_zero() {
    let dir = unique_tmp_dir("contig_default_mcf");
    // 2000 bp contig with one 100 bp read => 5% covered (< 10% genome default, >= 0% contig default).
    let records = vec![SyntheticBamRecord {
        ref_id: 0,
        pos: 0,
        mapq: 60,
        flag: 0,
        qname: "r1",
        cigar_ops: vec![(0, 100)],
        seq_len: 100,
        nm: Some(0),
    }];
    let bam_path = dir.join("sparse.bam");
    fs::write(&bam_path, build_synthetic_bam(&[("c1", 2000)], &records, true)).unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");
    let out = std::process::Command::new(bin)
        .args(["coverm-contig", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-contig");
    assert!(
        out.status.success(),
        "coverm-contig failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 2, "unexpected output:\n{stdout}");
    let cols: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(cols[0], "c1");
    let mean: f64 = cols[1].parse().unwrap();
    assert!(
        (mean - 0.05).abs() < 1e-6,
        "expected non-zero mean 0.05 under coverm-contig default min_covered_fraction=0.0, got {mean}"
    );

    // Explicit --min-covered-fraction 10 zeroes the 5%-covered contig.
    let out_gated = std::process::Command::new(bin)
        .args(["coverm-contig", "--min-covered-fraction", "10", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-contig --min-covered-fraction 10");
    assert!(out_gated.status.success());
    let stdout_gated = String::from_utf8(out_gated.stdout).unwrap();
    let cols_gated: Vec<&str> = stdout_gated.lines().nth(1).unwrap().split('\t').collect();
    let mean_gated: f64 = cols_gated[1].parse().unwrap();
    assert_eq!(mean_gated, 0.0);

    // coverm-genome default still gates at 10% covered fraction.
    let bins_tsv = dir.join("bins.tsv");
    fs::write(&bins_tsv, "c1\tg1\n").unwrap();
    let out_genome = std::process::Command::new(bin)
        .args(["coverm-genome", "--bins"])
        .arg(&bins_tsv)
        .args(["-m", "mean", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-genome");
    assert!(out_genome.status.success());
    let stdout_genome = String::from_utf8(out_genome.stdout).unwrap();
    let cols_genome: Vec<&str> = stdout_genome.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(cols_genome[0], "g1");
    let mean_genome: f64 = cols_genome[1].parse().unwrap();
    assert_eq!(mean_genome, 0.0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_supplementary_and_secondary_do_not_corrupt_unmapped_pct() {
    let dir = unique_tmp_dir("supp_sec_unmapped");
    // 2 primary reads total: 1 mapped primary (+ 2 supplementary 0x800 + 1 secondary 0x100) and 1 unmapped (0x4).
    // True mapped_pct = 50%, true unmapped_pct = 50%.
    let records = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "r1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 100,
            mapq: 60,
            flag: 0x800,
            qname: "r1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 200,
            mapq: 60,
            flag: 0x800,
            qname: "r1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 300,
            mapq: 60,
            flag: 0x100,
            qname: "r1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: -1,
            pos: -1,
            mapq: 0,
            flag: 0x4,
            qname: "r2_unmapped",
            cigar_ops: vec![],
            seq_len: 100,
            nm: None,
        },
    ];
    let bam_path = dir.join("supp_sec.bam");
    fs::write(&bam_path, build_synthetic_bam(&[("c1", 500)], &records, true)).unwrap();

    let seq100 = "A".repeat(100);
    let qual100 = "I".repeat(100);
    let sam_path = dir.join("supp_sec.sam");
    let sam_txt = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:500\n\
         r1\t0\tc1\t1\t60\t100M\t*\t0\t0\t{s}\t{q}\tNM:i:0\n\
         r1\t2048\tc1\t101\t60\t100M\t*\t0\t0\t{s}\t{q}\tNM:i:0\n\
         r1\t2048\tc1\t201\t60\t100M\t*\t0\t0\t{s}\t{q}\tNM:i:0\n\
         r1\t256\tc1\t301\t60\t100M\t*\t0\t0\t{s}\t{q}\tNM:i:0\n\
         r2_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\t{s}\t{q}\n",
        s = seq100,
        q = qual100
    );
    fs::write(&sam_path, sam_txt).unwrap();

    let bins = vec![GenomeBin {
        name: "g1".to_string(),
        contigs: vec![("c1".to_string(), 500)],
    }];
    let cfg = CovermConfig {
        methods: vec![CovermMethod::RelativeAbundance, CovermMethod::Count],
        min_covered_fraction: 0.10,
        include_secondary: true,
        exclude_supplementary: false,
        ..Default::default()
    };

    for path in [&bam_path, &sam_path] {
        let (_, profs) = profile_multi_bam(&[path.clone()], Some(&bins), &cfg).unwrap();
        let p = &profs[0];
        assert_eq!(p.total_primary_reads, 2);
        assert_eq!(p.mapped_passing_reads, 1);
        assert_eq!(p.entities[0].count, 4, "all 4 passing alignments counted in Read Count");
        assert!(
            (p.unmapped_pct - 50.0).abs() < 1e-9,
            "expected unmapped_pct=50.0 for {:?}, got {}",
            path,
            p.unmapped_pct
        );
        assert!(
            (p.entities[0].relative_abundance - 50.0).abs() < 1e-9,
            "expected g1 relative_abundance=50.0 for {:?}, got {}",
            path,
            p.entities[0].relative_abundance
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_multi_bam_unifies_permuted_and_differing_sq_headers() {
    let dir = unique_tmp_dir("multi_bam_sq");

    // BAM 1: @SQ order [c1 (200), c2 (400)]. c1 gets 100 bp read (mean 0.5), c2 gets 100 bp read (mean 0.25).
    let recs1 = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "s1_c1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 1,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "s1_c2",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
    ];
    let bam1 = dir.join("s1.bam");
    fs::write(&bam1, build_synthetic_bam(&[("c1", 200), ("c2", 400)], &recs1, true)).unwrap();

    // BAM 2: @SQ order [c2 (400), c3 (500)] — c1 absent, c2 at index 0, new c3 at index 1.
    // c2 gets three 100 bp reads (mean 0.75), c3 gets one 100 bp read (mean 0.20).
    let recs2 = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "s2_c2_1",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 100,
            mapq: 60,
            flag: 0,
            qname: "s2_c2_2",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 200,
            mapq: 60,
            flag: 0,
            qname: "s2_c2_3",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 1,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "s2_c3",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
    ];
    let bam2 = dir.join("s2.bam");
    fs::write(&bam2, build_synthetic_bam(&[("c2", 400), ("c3", 500)], &recs2, true)).unwrap();

    for threads in [1usize, 2] {
        let cfg = CovermConfig {
            methods: vec![CovermMethod::Mean, CovermMethod::Count],
            min_covered_fraction: 0.0,
            threads,
            ..Default::default()
        };
        let (names, profs) = profile_multi_bam(&[bam1.clone(), bam2.clone()], None, &cfg).unwrap();
        assert_eq!(names, vec!["c1", "c2", "c3"]);
        assert_eq!(profs[0].entities.len(), 3);
        assert_eq!(profs[1].entities.len(), 3);

        // Sample 1: c1=0.50, c2=0.25, c3=0.00 (absent)
        assert!((profs[0].entities[0].mean - 0.50).abs() < 1e-9);
        assert!((profs[0].entities[1].mean - 0.25).abs() < 1e-9);
        assert_eq!(profs[0].entities[2].mean, 0.0);
        assert_eq!(profs[0].entities[2].count, 0);

        // Sample 2: c1=0.00 (absent), c2=0.75, c3=0.20
        assert_eq!(profs[1].entities[0].mean, 0.0);
        assert_eq!(profs[1].entities[0].count, 0);
        assert!((profs[1].entities[1].mean - 0.75).abs() < 1e-9);
        assert!((profs[1].entities[2].mean - 0.20).abs() < 1e-9);

        // Formatting TSV must not panic with index-out-of-bounds and must emit all 3 contig rows.
        let mut tsv = Vec::new();
        format_coverm_tsv(&mut tsv, &names, &profs, &cfg.methods, false).unwrap();
        let tsv_s = String::from_utf8(tsv).unwrap();
        assert_eq!(tsv_s.lines().count(), 4, "header + 3 contigs:\n{tsv_s}");
    }

    let _ = fs::remove_dir_all(&dir);
}
