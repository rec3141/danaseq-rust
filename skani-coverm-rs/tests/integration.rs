use std::collections::HashMap;
use std::fs;
use std::io::{Cursor, Read};
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use skani_coverm_rs::ani::{
    compare_sketches, compute_dist_parallel, compute_triangle_parallel, format_phylip_triangle,
    format_skani_tsv, sketch_contigs, sketch_fasta_file, AniConfig, AniPairResult, GenomeSketch,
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
        contig_end_exclusion: 0,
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
        contig_end_exclusion: 0,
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
    format_phylip_triangle(&mut buf, &sks, &pairs, true, false).unwrap();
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
    // Default contig_end_exclusion=75 excludes [0,75) and [1925,2000), leaving 25 covered bases / 1850 eff bp.
    let expected_default_mean = 25.0 / 1850.0;
    assert!(
        (mean - expected_default_mean).abs() < 1e-6,
        "expected non-zero mean {:.6} under coverm-contig defaults (min_covered_fraction=0.0, contig_end_exclusion=75), got {mean}",
        expected_default_mean
    );

    // With --contig-end-exclusion 0, mean is exact 100/2000 = 0.05.
    let out_no_excl = std::process::Command::new(bin)
        .args(["coverm-contig", "--contig-end-exclusion", "0", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-contig --contig-end-exclusion 0");
    assert!(out_no_excl.status.success());
    let stdout_no_excl = String::from_utf8(out_no_excl.stdout).unwrap();
    let cols_no_excl: Vec<&str> = stdout_no_excl.lines().nth(1).unwrap().split('\t').collect();
    let mean_no_excl: f64 = cols_no_excl[1].parse().unwrap();
    assert!(
        (mean_no_excl - 0.05).abs() < 1e-6,
        "expected 0.05 with --contig-end-exclusion 0, got {mean_no_excl}"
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
            contig_end_exclusion: 0,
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

#[test]
fn coverm_missorted_so_coordinate_bam_recovers_exact_metrics() {
    let dir = unique_tmp_dir("missorted_so_coord");

    // Interleaved contig records: c1 [0,200), c2 [0,100), c1 [0,200) (overlapping), c1 [200,400), c2 [100,200).
    let records = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "r1",
            cigar_ops: vec![(0, 200)],
            seq_len: 200,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 1,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "r2",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "r3",
            cigar_ops: vec![(0, 200)],
            seq_len: 200,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 200,
            mapq: 60,
            flag: 0,
            qname: "r4",
            cigar_ops: vec![(0, 200)],
            seq_len: 200,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 1,
            pos: 100,
            mapq: 60,
            flag: 0,
            qname: "r5",
            cigar_ops: vec![(0, 100)],
            seq_len: 100,
            nm: Some(0),
        },
    ];

    let contigs = [("c1", 1000u32), ("c2", 1000u32)];
    let mislabeled_bam = dir.join("mislabeled_coord.bam");
    let unsorted_bam = dir.join("honest_unsorted.bam");
    fs::write(&mislabeled_bam, build_synthetic_bam(&contigs, &records, true)).unwrap();
    fs::write(&unsorted_bam, build_synthetic_bam(&contigs, &records, false)).unwrap();

    let cfg = CovermConfig {
        methods: vec![
            CovermMethod::Mean,
            CovermMethod::TrimmedMean,
            CovermMethod::Variance,
            CovermMethod::CoveredBases,
            CovermMethod::CoveredFraction,
            CovermMethod::Count,
            CovermMethod::RelativeAbundance,
        ],
        min_covered_fraction: 0.0,
        contig_end_exclusion: 0,
        ..Default::default()
    };

    // Contig mode: mislabeled SO:coordinate must match SO:unsorted identically.
    let (_, p_mis) = profile_multi_bam(&[mislabeled_bam.clone()], None, &cfg).unwrap();
    let (_, p_uns) = profile_multi_bam(&[unsorted_bam.clone()], None, &cfg).unwrap();
    for idx in 0..2 {
        let a = &p_mis[0].entities[idx];
        let b = &p_uns[0].entities[idx];
        assert!((a.mean - b.mean).abs() < 1e-12, "contig {idx} mean: {} vs {}", a.mean, b.mean);
        assert!(
            (a.trimmed_mean - b.trimmed_mean).abs() < 1e-12,
            "contig {idx} trimmed_mean: {} vs {}",
            a.trimmed_mean,
            b.trimmed_mean
        );
        assert!(
            (a.variance - b.variance).abs() < 1e-12,
            "contig {idx} variance: {} vs {}",
            a.variance,
            b.variance
        );
        assert_eq!(a.covered_bases, b.covered_bases);
        assert!((a.covered_fraction - b.covered_fraction).abs() < 1e-12);
        assert_eq!(a.count, b.count);
    }

    // Exact analytical check on c1: depth 2 on [0,200), depth 1 on [200,400), depth 0 on [400,1000).
    let c1 = &p_mis[0].entities[0];
    assert_eq!(c1.covered_bases, 400);
    assert!((c1.covered_fraction - 0.40).abs() < 1e-12);
    assert!((c1.mean - 0.60).abs() < 1e-12);
    assert_eq!(c1.count, 3);

    // Genome mode: also exact parity with SO:unsorted.
    let bins = vec![GenomeBin {
        name: "g1".to_string(),
        contigs: vec![("c1".to_string(), 1000), ("c2".to_string(), 1000)],
    }];
    let (_, g_mis) = profile_multi_bam(&[mislabeled_bam], Some(&bins), &cfg).unwrap();
    let (_, g_uns) = profile_multi_bam(&[unsorted_bam], Some(&bins), &cfg).unwrap();
    assert!((g_mis[0].entities[0].mean - g_uns[0].entities[0].mean).abs() < 1e-12);
    assert_eq!(
        g_mis[0].entities[0].covered_bases,
        g_uns[0].entities[0].covered_bases
    );
    assert_eq!(g_mis[0].entities[0].covered_bases, 600);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_default_contig_end_exclusion_is_75_bp() {
    assert_eq!(CovermConfig::default().contig_end_exclusion, 75);

    let dir = unique_tmp_dir("end_excl_75");
    let mut records = Vec::new();
    // c1 (1000 bp): 10x spike on first 75 bp [0,75), 2x on interior [75,925), 0x on last 75 bp [925,1000).
    for _ in 0..10 {
        records.push(SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "edge",
            cigar_ops: vec![(0, 75)],
            seq_len: 75,
            nm: Some(0),
        });
    }
    for _ in 0..2 {
        records.push(SyntheticBamRecord {
            ref_id: 0,
            pos: 75,
            mapq: 60,
            flag: 0,
            qname: "mid",
            cigar_ops: vec![(0, 850)],
            seq_len: 850,
            nm: Some(0),
        });
    }
    // c2 (100 bp, shorter than 2*75=150): falls back to full contig, 1x over [0,100) => mean 1.0.
    records.push(SyntheticBamRecord {
        ref_id: 1,
        pos: 0,
        mapq: 60,
        flag: 0,
        qname: "short",
        cigar_ops: vec![(0, 100)],
        seq_len: 100,
        nm: Some(0),
    });

    let bam_path = dir.join("ends.bam");
    fs::write(
        &bam_path,
        build_synthetic_bam(&[("c1", 1000), ("c2", 100)], &records, true),
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");
    // Default coverm-contig excludes 75 bp at each end of c1 => mean is exactly 2.0; c2 falls back to 1.0.
    let out = std::process::Command::new(bin)
        .args(["coverm-contig", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-contig");
    assert!(out.status.success());
    let stdout = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 3, "unexpected output:\n{stdout}");
    let c1_mean: f64 = lines[1].split('\t').nth(1).unwrap().parse().unwrap();
    let c2_mean: f64 = lines[2].split('\t').nth(1).unwrap().parse().unwrap();
    assert!((c1_mean - 2.0).abs() < 1e-6, "expected 2.0 with default 75bp exclusion, got {c1_mean}");
    assert!((c2_mean - 1.0).abs() < 1e-6, "short contig fallback should be 1.0, got {c2_mean}");

    // Explicit --contig-end-exclusion 0 includes the 10x edge spike => (75*10 + 850*2)/1000 = 2.45.
    let out0 = std::process::Command::new(bin)
        .args(["coverm-contig", "--contig-end-exclusion", "0", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-contig --contig-end-exclusion 0");
    assert!(out0.status.success());
    let stdout0 = String::from_utf8(out0.stdout).unwrap();
    let c1_mean0: f64 = stdout0
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!((c1_mean0 - 2.45).abs() < 1e-6, "expected 2.45 with 0bp exclusion, got {c1_mean0}");

    // Default coverm-genome also uses 75 bp end exclusion.
    let bins_tsv = dir.join("bins.tsv");
    fs::write(&bins_tsv, "c1\tg1\n").unwrap();
    let out_g = std::process::Command::new(bin)
        .args(["coverm-genome", "--bins"])
        .arg(&bins_tsv)
        .args(["-m", "mean", "-b"])
        .arg(&bam_path)
        .output()
        .expect("run coverm-genome");
    assert!(out_g.status.success());
    let stdout_g = String::from_utf8(out_g.stdout).unwrap();
    let g1_mean: f64 = stdout_g
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!((g1_mean - 2.0).abs() < 1e-6, "expected genome mean 2.0 with default 75bp exclusion, got {g1_mean}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn ani_screen_s_prefilters_distant_pairs_lib_and_cli() {
    let dir = unique_tmp_dir("screen_s");
    let ref_seq = random_dna(300_000, 7101);
    let close_seq = mutate_dna(&ref_seq, 0.02, 7102); // ~98% ANI
    let mid_seq = mutate_dna(&ref_seq, 0.10, 7103); // ~90% ANI

    let ref_fa = dir.join("ref.fa");
    let close_fa = dir.join("close.fa");
    let mid_fa = dir.join("mid.fa");
    fs::write(&ref_fa, format!(">c1\n{}\n", String::from_utf8(ref_seq.clone()).unwrap())).unwrap();
    fs::write(&close_fa, format!(">c1\n{}\n", String::from_utf8(close_seq.clone()).unwrap())).unwrap();
    fs::write(&mid_fa, format!(">c1\n{}\n", String::from_utf8(mid_seq.clone()).unwrap())).unwrap();

    // Library API check: screen_s = 95 rejects ~90% pair while keeping ~98% pair.
    let mut cfg80 = AniConfig::default();
    cfg80.screen_s = 80.0;
    let sk_ref = sketch_contigs("ref.fa".to_string(), &[("c1", &ref_seq)], &cfg80);
    let sk_close = sketch_contigs("close.fa".to_string(), &[("c1", &close_seq)], &cfg80);
    let sk_mid = sketch_contigs("mid.fa".to_string(), &[("c1", &mid_seq)], &cfg80);

    assert!(compare_sketches(&sk_ref, &sk_close, 0, 1, &cfg80).is_some());
    assert!(compare_sketches(&sk_ref, &sk_mid, 0, 2, &cfg80).is_some());

    let mut cfg95 = cfg80.clone();
    cfg95.screen_s = 95.0;
    assert!(compare_sketches(&sk_ref, &sk_close, 0, 1, &cfg95).is_some());
    assert!(
        compare_sketches(&sk_ref, &sk_mid, 0, 2, &cfg95).is_none(),
        "90% ANI pair must be screened out when screen_s=95"
    );

    // CLI ani-dist check with -s 95 vs -s 80.
    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");
    let out95 = std::process::Command::new(bin)
        .args(["ani-dist", "-s", "95", "-r"])
        .arg(&ref_fa)
        .arg("-q")
        .arg(&close_fa)
        .arg(&mid_fa)
        .output()
        .expect("run ani-dist -s 95");
    assert!(out95.status.success());
    let s95 = String::from_utf8(out95.stdout).unwrap();
    let lines95: Vec<&str> = s95.lines().collect();
    assert_eq!(lines95.len(), 2, "expected header + only close.fa under -s 95:\n{s95}");
    assert!(lines95[1].contains("close.fa"), "unexpected line: {}", lines95[1]);

    let out80 = std::process::Command::new(bin)
        .args(["ani-dist", "-s", "80", "-r"])
        .arg(&ref_fa)
        .arg("-q")
        .arg(&close_fa)
        .arg(&mid_fa)
        .output()
        .expect("run ani-dist -s 80");
    assert!(out80.status.success());
    let s80 = String::from_utf8(out80.stdout).unwrap();
    assert_eq!(s80.lines().count(), 3, "expected header + both queries under -s 80:\n{s80}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn ani_cluster_default_average_linkage_prevents_chaining_and_partitions_components() {
    let def = ClusterConfig::default();
    assert_eq!(def.method, LinkageMethod::Average);
    assert!((def.af_threshold - 10.0).abs() < 1e-12);

    let make_stub_sketch = |name: &str| GenomeSketch {
        file_path: name.to_string(),
        first_contig_name: "c1".to_string(),
        total_len: 1_000_000,
        n50: 100_000,
        contig_lengths: vec![1_000_000],
        k: 15,
        c: 125,
        m: 1000,
        markers: Vec::new(),
        kmer_table: Vec::new(),
        flanks: Vec::new(),
        contig_kmer_offsets: Vec::new(),
        contig_kmer_positions: Vec::new(),
    };
    let make_pair = |a: usize, b: usize, ani: f64| AniPairResult {
        ref_idx: a,
        query_idx: b,
        ani,
        af_ref: 80.0,
        af_query: 80.0,
        ani_kmer: ani,
        ani_base: None,
        num_chains: 1,
        verified_flanks: 0,
    };

    // Chain trap: 0-1 = 96%, 1-2 = 96%, 0-2 = 92%.
    // Average linkage merges {0,1} (96%), then mean({0,1},{2}) = (96+92)/2 = 94% < 95% => 2 clusters.
    let sketches = vec![
        make_stub_sketch("g0.fa"),
        make_stub_sketch("g1.fa"),
        make_stub_sketch("g2.fa"),
    ];
    let pairs = vec![
        make_pair(0, 1, 96.0),
        make_pair(1, 2, 96.0),
        make_pair(0, 2, 92.0),
    ];

    let avg_assign = cluster_genomes(&sketches, &pairs, &def, None);
    let avg_clusters: std::collections::HashSet<usize> =
        avg_assign.iter().map(|a| a.cluster_id).collect();
    assert_eq!(
        avg_clusters.len(),
        2,
        "default average linkage must not chain 92%-apart genomes at 95% threshold"
    );

    let single_cfg = ClusterConfig {
        method: LinkageMethod::Single,
        ..def.clone()
    };
    let single_assign = cluster_genomes(&sketches, &pairs, &single_cfg, None);
    let single_clusters: std::collections::HashSet<usize> =
        single_assign.iter().map(|a| a.cluster_id).collect();
    assert_eq!(single_clusters.len(), 1, "single linkage chains into 1 cluster");

    // Large multi-component graph: 400 genomes forming 200 disjoint pairs at 97% ANI.
    // Connected-component pre-partitioning keeps this sub-millisecond instead of O(N^3).
    let many_sketches: Vec<GenomeSketch> = (0..400)
        .map(|i| make_stub_sketch(&format!("m_{:04}.fa", i)))
        .collect();
    let many_pairs: Vec<AniPairResult> = (0..200).map(|p| make_pair(2 * p, 2 * p + 1, 97.0)).collect();
    let many_assign = cluster_genomes(&many_sketches, &many_pairs, &def, None);
    let many_clusters: std::collections::HashSet<usize> =
        many_assign.iter().map(|a| a.cluster_id).collect();
    assert_eq!(many_clusters.len(), 200);
    assert!(many_assign.iter().all(|a| a.cluster_size == 2));
}

#[test]
fn ani_cluster_cli_normalizes_fractional_ani_and_af() {
    let dir = unique_tmp_dir("cluster_frac");
    let g1 = random_dna(200_000, 8101);
    let g2 = mutate_dna(&g1, 0.02, 8102); // ~98% ANI to g1
    let g3 = mutate_dna(&g1, 0.10, 8103); // ~90% ANI to g1

    let f1 = dir.join("g1.fa");
    let f2 = dir.join("g2.fa");
    let f3 = dir.join("g3.fa");
    fs::write(&f1, format!(">c1\n{}\n", String::from_utf8(g1).unwrap())).unwrap();
    fs::write(&f2, format!(">c1\n{}\n", String::from_utf8(g2).unwrap())).unwrap();
    fs::write(&f3, format!(">c1\n{}\n", String::from_utf8(g3).unwrap())).unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");
    let out_frac = std::process::Command::new(bin)
        .args(["ani-cluster", "--ani", "0.95", "--af", "0.10"])
        .arg(&f1)
        .arg(&f2)
        .arg(&f3)
        .output()
        .expect("run ani-cluster fractional");
    assert!(
        out_frac.status.success(),
        "ani-cluster failed: {}",
        String::from_utf8_lossy(&out_frac.stderr)
    );
    let out_pct = std::process::Command::new(bin)
        .args(["ani-cluster", "--ani", "95", "--af", "10"])
        .arg(&f1)
        .arg(&f2)
        .arg(&f3)
        .output()
        .expect("run ani-cluster percent");
    assert!(out_pct.status.success());

    let s_frac = String::from_utf8(out_frac.stdout).unwrap();
    let s_pct = String::from_utf8(out_pct.stdout).unwrap();
    assert_eq!(
        s_frac, s_pct,
        "fractional --ani 0.95 --af 0.10 must match --ani 95 --af 10"
    );

    let cluster_ids: std::collections::HashSet<&str> = s_frac
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(cluster_ids.len(), 2, "expected 2 clusters ({{g1,g2}} and {{g3}}):\n{s_frac}");

    // Out-of-range --ani values must be rejected.
    for bad in ["0", "-5", "105"] {
        let out_bad = std::process::Command::new(bin)
            .args(["ani-cluster", "--ani", bad])
            .arg(&f1)
            .output()
            .expect("run ani-cluster invalid");
        assert!(!out_bad.status.success(), "expected --ani {bad} to fail");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn skani_triangle_cli_defaults_to_phylip_ani_and_supports_sparse_and_distance() {
    let dir = unique_tmp_dir("triangle_phylip");
    let g0 = random_dna(200_000, 9101);
    let g1 = mutate_dna(&g0, 0.02, 9102); // ~98% ANI

    let fa0 = dir.join("a.fa");
    let fa1 = dir.join("b.fa");
    fs::write(&fa0, format!(">c1\n{}\n", String::from_utf8(g0).unwrap())).unwrap();
    fs::write(&fa1, format!(">c1\n{}\n", String::from_utf8(g1).unwrap())).unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");

    // Default output is PHYLIP lower-triangular ANI similarity matrix (~98.00).
    let out_def = std::process::Command::new(bin)
        .arg("triangle")
        .arg(&fa0)
        .arg(&fa1)
        .output()
        .expect("run triangle default");
    assert!(out_def.status.success());
    let s_def = String::from_utf8(out_def.stdout).unwrap();
    let lines: Vec<&str> = s_def.lines().collect();
    assert_eq!(lines.len(), 3, "expected 3-line PHYLIP triangle:\n{s_def}");
    assert_eq!(lines[0], "2");
    assert!(lines[1].ends_with("a.fa"));
    let row2: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(row2.len(), 2);
    assert!(row2[0].ends_with("b.fa"));
    let ani_val: f64 = row2[1].parse().unwrap();
    assert!(
        (ani_val - 98.0).abs() < 0.6,
        "default triangle must report ANI (~98.0), got {ani_val}"
    );

    // --distance switches PHYLIP values to distance (100 - ANI ~= 2.00).
    let out_dist = std::process::Command::new(bin)
        .args(["triangle", "--distance"])
        .arg(&fa0)
        .arg(&fa1)
        .output()
        .expect("run triangle --distance");
    assert!(out_dist.status.success());
    let s_dist = String::from_utf8(out_dist.stdout).unwrap();
    let dist_val: f64 = s_dist
        .lines()
        .nth(2)
        .unwrap()
        .split('\t')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!(
        (dist_val - 2.0).abs() < 0.6,
        "--distance must report ~2.0, got {dist_val}"
    );

    // --sparse / -E selects the 7-column skani TSV.
    for flag in ["--sparse", "-E"] {
        let out_sp = std::process::Command::new(bin)
            .args(["triangle", flag])
            .arg(&fa0)
            .arg(&fa1)
            .output()
            .expect("run triangle sparse");
        assert!(out_sp.status.success());
        let s_sp = String::from_utf8(out_sp.stdout).unwrap();
        let sp_lines: Vec<&str> = s_sp.lines().collect();
        assert_eq!(sp_lines.len(), 2, "expected 7-col TSV for {flag}:\n{s_sp}");
        assert!(sp_lines[0].starts_with("Ref_file\tQuery_file\tANI\t"));
    }

    // --phylip <FILE> respects as_distance (ANI by default, distance with --distance).
    let ani_phy = dir.join("ani.phy");
    let out_phy = std::process::Command::new(bin)
        .args(["triangle", "--phylip"])
        .arg(&ani_phy)
        .arg(&fa0)
        .arg(&fa1)
        .output()
        .expect("run triangle --phylip");
    assert!(out_phy.status.success());
    let ani_phy_txt = fs::read_to_string(&ani_phy).unwrap();
    let phy_val: f64 = ani_phy_txt
        .lines()
        .nth(2)
        .unwrap()
        .split('\t')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!(
        (phy_val - 98.0).abs() < 0.6,
        "--phylip without --distance must write ANI (~98.0), got {phy_val}"
    );

    let dist_phy = dir.join("dist.phy");
    let out_dphy = std::process::Command::new(bin)
        .args(["triangle", "--phylip"])
        .arg(&dist_phy)
        .arg("--distance")
        .arg(&fa0)
        .arg(&fa1)
        .output()
        .expect("run triangle --phylip --distance");
    assert!(out_dphy.status.success());
    let dist_phy_txt = fs::read_to_string(&dist_phy).unwrap();
    let dphy_val: f64 = dist_phy_txt
        .lines()
        .nth(2)
        .unwrap()
        .split('\t')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!(
        (dphy_val - 2.0).abs() < 0.6,
        "--phylip with --distance must write distance (~2.0), got {dphy_val}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_exact_one_flag_value_means_one_percent_not_hundred_percent() {
    let dir = unique_tmp_dir("coverm_exact_one_pct");
    // 2000 bp contig with one 100 bp read: 50M50S (50% aligned), NM:i:5 (90% identity over 50 bp),
    // covering 50/2000 = 2.5% of the contig.
    // All three thresholds set to exact `1` (meaning 1%) must keep the read and the contig.
    let seq100 = "A".repeat(100);
    let qual100 = "I".repeat(100);
    let sam_path = dir.join("exact_one.sam");
    let sam_txt = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:2000\n\
         r1\t0\tc1\t1\t60\t50M50S\t*\t0\t0\t{seq100}\t{qual100}\tNM:i:5\n"
    );
    fs::write(&sam_path, sam_txt).unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");
    let out = std::process::Command::new(bin)
        .args([
            "coverm-contig",
            "--contig-end-exclusion",
            "0",
            "--min-covered-fraction",
            "1",
            "--min-read-percent-identity",
            "1",
            "--min-read-aligned-percent",
            "1",
            "-b",
        ])
        .arg(&sam_path)
        .output()
        .expect("run coverm-contig with exact 1 flags");
    assert!(
        out.status.success(),
        "coverm-contig failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let cols: Vec<&str> = stdout.lines().nth(1).unwrap().split('\t').collect();
    let mean: f64 = cols[1].parse().unwrap();
    // 50 covered bases / 2000 bp = 0.025
    assert!(
        (mean - 0.025).abs() < 1e-6,
        "exact `1` must mean 1% (not 100%), expected mean 0.025, got {mean}"
    );

    // Passing `100` for --min-covered-fraction still requires 100% coverage and zeroes the contig.
    let out_100 = std::process::Command::new(bin)
        .args([
            "coverm-contig",
            "--contig-end-exclusion",
            "0",
            "--min-covered-fraction",
            "100",
            "-b",
        ])
        .arg(&sam_path)
        .output()
        .expect("run coverm-contig with --min-covered-fraction 100");
    assert!(out_100.status.success());
    let stdout_100 = String::from_utf8(out_100.stdout).unwrap();
    let cols_100: Vec<&str> = stdout_100.lines().nth(1).unwrap().split('\t').collect();
    let mean_100: f64 = cols_100[1].parse().unwrap();
    assert_eq!(mean_100, 0.0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_rejects_duplicate_bin_display_names_across_directories() {
    let dir = unique_tmp_dir("dup_bin_names");
    let da = dir.join("a");
    let db = dir.join("b");
    fs::create_dir_all(&da).unwrap();
    fs::create_dir_all(&db).unwrap();

    let fa_a = da.join("x.fa");
    let fa_b = db.join("x.fa");
    let fa_y = db.join("y.fa");
    fs::write(&fa_a, ">c1\nACGT\n").unwrap();
    fs::write(&fa_b, ">c2\nTGCA\n").unwrap();
    fs::write(&fa_y, ">c2\nTGCA\n").unwrap();

    let sam1 = dir.join("s1.sam");
    let sam2 = dir.join("s2.sam");
    let sam_txt = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:4\n@SQ\tSN:c2\tLN:4\nr1\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    fs::write(&sam1, sam_txt).unwrap();
    fs::write(&sam2, sam_txt).unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");

    // Duplicate display name `x` across a/x.fa and b/x.fa must fail for 1 sample and 2 samples.
    for bams in [&[&sam1][..], &[&sam1, &sam2][..]] {
        let mut cmd = std::process::Command::new(bin);
        cmd.args(["coverm-genome", "-f"])
            .arg(&fa_a)
            .arg(&fa_b)
            .arg("-b");
        for b in bams {
            cmd.arg(b);
        }
        let out = cmd.output().unwrap();
        assert!(
            !out.status.success(),
            "duplicate bin display names must be rejected (samples={})",
            bams.len()
        );
    }

    // Distinct names x.fa and y.fa retain both rows with x at 100%.
    let out_ok = std::process::Command::new(bin)
        .args(["coverm-genome", "-f"])
        .arg(&fa_a)
        .arg(&fa_y)
        .args(["-m", "relative_abundance", "count", "-b"])
        .arg(&sam1)
        .output()
        .unwrap();
    assert!(
        out_ok.status.success(),
        "distinct bin names failed: {}",
        String::from_utf8_lossy(&out_ok.stderr)
    );
    let stdout = String::from_utf8(out_ok.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 4, "header + unmapped + x + y:\n{stdout}");
    assert!(lines[2].starts_with("x\t100.000000\t1"));
    assert!(lines[3].starts_with("y\t0.000000\t0"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_zero_interior_mean_preserves_100_percent_total_relative_abundance() {
    let dir = unique_tmp_dir("zero_denom_rel");
    let seq30 = "A".repeat(30);
    let qual30 = "I".repeat(30);

    // Case 1: len 200, default end exclusion 75, one primary 30M read at pos 1 (all in excluded end).
    let sam_one = dir.join("one.sam");
    fs::write(
        &sam_one,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:200\n\
             r1\t0\tc1\t1\t60\t30M\t*\t0\t0\t{seq30}\t{qual30}\n"
        ),
    )
    .unwrap();

    // Case 2: same plus one unmapped primary read -> 50% bin + 50% unmapped = 100%.
    let sam_two = dir.join("two.sam");
    fs::write(
        &sam_two,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:200\n\
             r1\t0\tc1\t1\t60\t30M\t*\t0\t0\t{seq30}\t{qual30}\n\
             r2\t4\t*\t0\t0\t*\t*\t0\t0\t{seq30}\t{qual30}\n"
        ),
    )
    .unwrap();

    let bins = vec![GenomeBin {
        name: "g1".to_string(),
        contigs: vec![("c1".to_string(), 200)],
    }];
    let cfg = CovermConfig::default(); // contig_end_exclusion = 75, min_covered_fraction = 0.10

    let (_, profs1) = profile_multi_bam(&[sam_one], Some(&bins), &cfg).unwrap();
    let p1 = &profs1[0];
    assert_eq!(p1.entities[0].count, 1);
    assert!((p1.entities[0].covered_fraction - 0.15).abs() < 1e-9);
    assert_eq!(p1.entities[0].mean, 0.0);
    assert!((p1.entities[0].relative_abundance - 100.0).abs() < 1e-9);
    assert!((p1.unmapped_pct - 0.0).abs() < 1e-9);
    assert!((p1.entities[0].relative_abundance + p1.unmapped_pct - 100.0).abs() < 1e-9);

    let (_, profs2) = profile_multi_bam(&[sam_two], Some(&bins), &cfg).unwrap();
    let p2 = &profs2[0];
    assert!((p2.entities[0].relative_abundance - 50.0).abs() < 1e-9);
    assert!((p2.unmapped_pct - 50.0).abs() < 1e-9);
    assert!((p2.entities[0].relative_abundance + p2.unmapped_pct - 100.0).abs() < 1e-9);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn coverm_proper_pairs_only_excludes_unpaired_and_improper_in_bam_and_sam() {
    let dir = unique_tmp_dir("proper_pairs");
    let seq50 = "A".repeat(50);
    let qual50 = "I".repeat(50);

    // 3 reads: unpaired (flag 0), improper pair (flag 1), proper pair (flag 3).
    let sam_path = dir.join("mix.sam");
    fs::write(
        &sam_path,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:200\n\
             r_unpaired\t0\tc1\t1\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\n\
             r_improper\t1\tc1\t51\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\n\
             r_proper\t3\tc1\t101\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\n"
        ),
    )
    .unwrap();

    let records = vec![
        SyntheticBamRecord {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            qname: "r_unpaired",
            cigar_ops: vec![(0, 50)],
            seq_len: 50,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 50,
            mapq: 60,
            flag: 1,
            qname: "r_improper",
            cigar_ops: vec![(0, 50)],
            seq_len: 50,
            nm: Some(0),
        },
        SyntheticBamRecord {
            ref_id: 0,
            pos: 100,
            mapq: 60,
            flag: 3,
            qname: "r_proper",
            cigar_ops: vec![(0, 50)],
            seq_len: 50,
            nm: Some(0),
        },
    ];
    let bam_path = dir.join("mix.bam");
    fs::write(&bam_path, build_synthetic_bam(&[("c1", 200)], &records, true)).unwrap();

    let cfg = CovermConfig {
        methods: vec![CovermMethod::Count],
        min_covered_fraction: 0.0,
        contig_end_exclusion: 0,
        proper_pairs_only: true,
        ..Default::default()
    };
    for p in [&sam_path, &bam_path] {
        let (_, profs) = profile_multi_bam(&[p.clone()], None, &cfg).unwrap();
        assert_eq!(
            profs[0].entities[0].count, 1,
            "proper_pairs_only must count only flag 0x3 record for {:?}",
            p
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn ani_triangle_diagonal_and_float_arg_validation() {
    let dir = unique_tmp_dir("tri_diag_args");
    let g1 = dir.join("g1.fa");
    let g2 = dir.join("g2.fa");
    fs::write(&g1, ">c1\nACGTACGTACGTACGT\n").unwrap();
    fs::write(&g2, ">c2\nTGCATGCATGCATGCA\n").unwrap();

    let bin = env!("CARGO_BIN_EXE_skani-coverm-rs");

    // Default without --diagonal: row 1 has 0 values, row 2 has 1 value.
    let out_def = std::process::Command::new(bin)
        .args(["ani-triangle"])
        .arg(&g1)
        .arg(&g2)
        .output()
        .unwrap();
    assert!(out_def.status.success());
    let s_def = String::from_utf8(out_def.stdout).unwrap();
    let lines_def: Vec<&str> = s_def.lines().collect();
    assert_eq!(lines_def[1].split('\t').count(), 1);
    assert_eq!(lines_def[2].split('\t').count(), 2);

    // With --diagonal (similarity): row 1 ends with 100.00, row 2 has 2 values ending with 100.00.
    let out_sim = std::process::Command::new(bin)
        .args(["ani-triangle", "--diagonal"])
        .arg(&g1)
        .arg(&g2)
        .output()
        .unwrap();
    assert!(out_sim.status.success());
    let s_sim = String::from_utf8(out_sim.stdout).unwrap();
    let lines_sim: Vec<&str> = s_sim.lines().collect();
    assert_eq!(lines_sim[1].split('\t').collect::<Vec<_>>().last(), Some(&"100.00"));
    let r2_sim: Vec<&str> = lines_sim[2].split('\t').collect();
    assert_eq!(r2_sim.len(), 3);
    assert_eq!(r2_sim[2], "100.00");

    // With --diagonal --distance: diagonal values are 0.00.
    let out_dist = std::process::Command::new(bin)
        .args(["ani-triangle", "--diagonal", "--distance"])
        .arg(&g1)
        .arg(&g2)
        .output()
        .unwrap();
    assert!(out_dist.status.success());
    let s_dist = String::from_utf8(out_dist.stdout).unwrap();
    let lines_dist: Vec<&str> = s_dist.lines().collect();
    assert_eq!(lines_dist[1].split('\t').collect::<Vec<_>>().last(), Some(&"0.00"));
    let r2_dist: Vec<&str> = lines_dist[2].split('\t').collect();
    assert_eq!(r2_dist.len(), 3);
    assert_eq!(r2_dist[2], "0.00");

    // Reject nonfinite and out-of-range floats before reading files across dist, triangle, and search.
    let missing = dir.join("does_not_exist.fa");
    for (sub, bad_args) in [
        ("ani-dist", vec!["-r", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "-s", "NaN"]),
        ("ani-dist", vec!["-r", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "-s", "101"]),
        ("ani-dist", vec!["-r", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "--min-af", "NaN"]),
        ("ani-dist", vec!["-r", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "--both-min-af", "-1"]),
        ("ani-triangle", vec!["-s", "NaN", missing.to_str().unwrap()]),
        ("ani-triangle", vec!["-s", "101", missing.to_str().unwrap()]),
        ("ani-triangle", vec!["--min-af", "NaN", missing.to_str().unwrap()]),
        ("ani-triangle", vec!["--both-min-af", "inf", missing.to_str().unwrap()]),
        ("ani-search", vec!["-d", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "-s", "NaN"]),
        ("ani-search", vec!["-d", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "--min-af", "101"]),
        ("ani-search", vec!["-d", missing.to_str().unwrap(), "-q", missing.to_str().unwrap(), "--both-min-af", "NaN"]),
    ] {
        let out = std::process::Command::new(bin)
            .arg(sub)
            .args(&bad_args)
            .output()
            .unwrap();
        assert!(
            !out.status.success(),
            "{sub} {:?} must fail with invalid float error",
            bad_args
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("finite") || stderr.contains("invalid"),
            "expected argument error before file I/O for {sub} {:?}, got: {stderr}",
            bad_args
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn zlib_gzip_reader_rejects_truncation_and_accepts_multi_member() {
    use skani_coverm_rs::zlib::{compress_bgzf, open_maybe_gz};
    use std::io::Read;

    let dir = unique_tmp_dir("gz_strict");
    let mut payload = Vec::with_capacity(65536);
    for i in 0..65536usize {
        payload.push(b'A' + (i % 4) as u8);
    }
    let full = compress_bgzf(&payload).unwrap();
    let single = &full[..full.len() - 28];

    // Valid single member.
    let p_ok = dir.join("ok.gz");
    fs::write(&p_ok, single).unwrap();
    let mut out = Vec::new();
    open_maybe_gz(&p_ok).unwrap().read_to_end(&mut out).unwrap();
    assert_eq!(out, payload);

    // Missing 8-byte trailer must error.
    let p_notrail = dir.join("notrail.gz");
    fs::write(&p_notrail, &single[..single.len() - 8]).unwrap();
    let mut out2 = Vec::new();
    assert!(open_maybe_gz(&p_notrail).unwrap().read_to_end(&mut out2).is_err());

    // Half stream must error.
    let p_half = dir.join("half.gz");
    fs::write(&p_half, &single[..single.len() / 2]).unwrap();
    let mut out3 = Vec::new();
    assert!(open_maybe_gz(&p_half).unwrap().read_to_end(&mut out3).is_err());

    // Valid 2-member concatenation.
    let mut pair = single.to_vec();
    pair.extend_from_slice(single);
    let p_pair = dir.join("pair.gz");
    fs::write(&p_pair, &pair).unwrap();
    let mut out4 = Vec::new();
    open_maybe_gz(&p_pair).unwrap().read_to_end(&mut out4).unwrap();
    assert_eq!(out4.len(), payload.len() * 2);

    // Truncated second member must error.
    let mut pair_trunc = single.to_vec();
    pair_trunc.extend_from_slice(&single[..single.len() / 2]);
    let p_pair_trunc = dir.join("pair_trunc.gz");
    fs::write(&p_pair_trunc, &pair_trunc).unwrap();
    let mut out5 = Vec::new();
    assert!(open_maybe_gz(&p_pair_trunc).unwrap().read_to_end(&mut out5).is_err());

    let _ = fs::remove_dir_all(&dir);
}
