use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::bbcountunique::{run_bbcountunique, CountUniqueConfig};
use crate::fastx::{FastxReader, FastxRecord};
use crate::gzip::{open_auto_reader, AutoWriter};
use crate::kmer::{for_each_kmer, DEC_BASE, Rng};
use crate::kmercountexact::{run_kmercountexact, KmerCountExactConfig};
use crate::loglog::{run_loglog, HyperLogLog, LogLogConfig};
use crate::mutate::{run_mutate, MutateConfig};
use crate::randomreads::{run_randomreads, RandomReadsConfig};
use crate::resolve_subcommand;
use crate::shred::{run_shred, ShredConfig};

static TEST_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "bbkmer_rs_test_{}_{}_{}",
        tag,
        std::process::id(),
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn random_dna(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng::from_seed(seed);
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        seq.push(DEC_BASE[(rng.next_u64() & 3) as usize]);
    }
    seq
}

fn write_fasta_file(path: &PathBuf, records: &[(&str, &[u8])]) {
    let mut w = AutoWriter::create(path.to_str().unwrap(), true, 2).unwrap();
    for (name, seq) in records {
        writeln!(w, ">{}", name).unwrap();
        w.write_all(seq).unwrap();
        writeln!(w).unwrap();
    }
    w.finish().unwrap();
}

#[test]
fn test_kmercountexact_vs_naive_bruteforce() {
    let dir = temp_dir("exact_naive");
    let fa = dir.join("seqs.fa");
    let khist = dir.join("khist.txt");
    let dump = dir.join("kmers.fa");

    let base_seq = random_dna(1200, 101);
    let mut with_n = random_dna(400, 202);
    with_n[150] = b'N';
    with_n[151] = b'N';
    // Include repeated motifs so counts span 1, 2, 3, and >=4 (exercising overflow map).
    let repeat = &base_seq[100..250];
    let mut rep_seq = Vec::new();
    for _ in 0..5 {
        rep_seq.extend_from_slice(repeat);
    }

    write_fasta_file(
        &fa,
        &[("c1", &base_seq), ("c2", &with_n), ("c3", &rep_seq)],
    );

    let k = 21usize;
    let mut naive: HashMap<u64, u32> = HashMap::new();
    for seq in [&base_seq[..], &with_n[..], &rep_seq[..]] {
        for_each_kmer(seq, k, true, |km| {
            *naive.entry(km).or_insert(0) += 1;
        });
    }
    let mut naive_hist: BTreeMap<u64, u64> = BTreeMap::new();
    for &c in naive.values() {
        *naive_hist.entry(c as u64).or_insert(0) += 1;
    }

    let cfg = KmerCountExactConfig {
        inputs: vec![fa.to_str().unwrap().to_string()],
        k,
        khist: Some(khist.to_str().unwrap().to_string()),
        out: Some(dump.to_str().unwrap().to_string()),
        min_count: 2,
        max_count: 6,
        threads: 2,
        ..Default::default()
    };
    let summary = run_kmercountexact(&cfg).unwrap();

    assert_eq!(summary.unique_kmers, naive.len() as u64);
    assert_eq!(summary.histogram, naive_hist);

    // Verify khist file header and content (default histcolumns=2).
    let khist_txt = fs::read_to_string(&khist).unwrap();
    assert!(khist_txt.starts_with("#Depth\tCount\n"));
    let expected_dumped = naive.values().filter(|&&c| (2..=6).contains(&c)).count();
    let dump_txt = fs::read_to_string(&dump).unwrap();
    let dumped_records = dump_txt.lines().filter(|l| l.starts_with('>')).count();
    assert_eq!(dumped_records, expected_dumped);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kmercountexact_genome_size_peak_recovery_50kb_30x() {
    let dir = temp_dir("peak_50kb");
    let genome_fa = dir.join("genome.fa");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let peaks = dir.join("peaks.txt");

    let genome = random_dna(50_000, 777);
    write_fasta_file(&genome_fa, &[("chr1", &genome)]);

    // Simulate 30x paired-end 150 bp reads with realistic sequencing errors (Q30).
    let rr_cfg = RandomReadsConfig {
        reference: genome_fa.to_str().unwrap().to_string(),
        out1: r1.to_str().unwrap().to_string(),
        out2: Some(r2.to_str().unwrap().to_string()),
        coverage: Some(30.0),
        paired: true,
        paired_explicit: true,
        length: 150,
        min_insert: 250,
        max_insert: 450,
        add_errors: true,
        quality: 30,
        quality_explicit: true,
        seed: 42,
        threads: 2,
        ..Default::default()
    };
    run_randomreads(&rr_cfg).unwrap();

    let kc_cfg = KmerCountExactConfig {
        inputs: vec![
            r1.to_str().unwrap().to_string(),
            r2.to_str().unwrap().to_string(),
        ],
        k: 31,
        peaks: Some(peaks.to_str().unwrap().to_string()),
        threads: 2,
        ..Default::default()
    };
    let summary = run_kmercountexact(&kc_cfg).unwrap();
    let est = &summary.estimate;

    // For 30x coverage, L=150, k=31 -> expected k-mer coverage = 30 * 120 / 150 = 24x.
    assert!(
        (20..=28).contains(&est.main_peak),
        "expected main_peak near 24, got {}",
        est.main_peak
    );
    let size_err = ((est.genome_size as f64) - 50_000.0).abs() / 50_000.0;
    assert!(
        size_err < 0.08,
        "expected genome_size within 8% of 50000, got {} (err={:.3})",
        est.genome_size,
        size_err
    );
    assert!(est.error_kmers > 0, "expected error k-mers from Q30 reads");

    let peaks_txt = fs::read_to_string(&peaks).unwrap();
    for key in [
        "#k\t31",
        "#unique_kmers",
        "#error_kmers",
        "#genomic_kmers",
        "#main_peak",
        "#genome_size",
        "#haploid_genome_size",
        "#haploid_fold_coverage",
        "#ploidy",
        "#percent_repeat",
    ] {
        assert!(peaks_txt.contains(key), "peaks.txt missing {}", key);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kmercountexact_heterozygous_shoulder_detection() {
    let dir = temp_dir("het_peak");
    let hap1_fa = dir.join("hap1.fa");
    let hap2_fa = dir.join("hap2.fa");
    let diploid_fa = dir.join("diploid.fa");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");

    let hap1 = random_dna(40_000, 999);
    write_fasta_file(&hap1_fa, &[("hap1", &hap1)]);

    // Mutate hap1 by 1.5% substitutions to create a realistic diploid heterozygote.
    let mut_cfg = MutateConfig {
        in1: hap1_fa.to_str().unwrap().to_string(),
        out: hap2_fa.to_str().unwrap().to_string(),
        sub_rate: 0.015,
        indel_rate: 0.0,
        seed: 55,
        ..Default::default()
    };
    run_mutate(&mut_cfg).unwrap();

    // Combine hap1 and hap2 into a diploid reference and simulate 40x total (20x per haplotype).
    let mut combined = fs::read_to_string(&hap1_fa).unwrap();
    let hap2_txt = fs::read_to_string(&hap2_fa).unwrap().replace(">hap1", ">hap2");
    combined.push_str(&hap2_txt);
    fs::write(&diploid_fa, combined).unwrap();

    let rr_cfg = RandomReadsConfig {
        reference: diploid_fa.to_str().unwrap().to_string(),
        out1: r1.to_str().unwrap().to_string(),
        out2: Some(r2.to_str().unwrap().to_string()),
        coverage: Some(25.0),
        paired: true,
        paired_explicit: true,
        length: 150,
        add_errors: false,
        seed: 42,
        threads: 2,
        ..Default::default()
    };
    run_randomreads(&rr_cfg).unwrap();

    let kc_cfg = KmerCountExactConfig {
        inputs: vec![
            r1.to_str().unwrap().to_string(),
            r2.to_str().unwrap().to_string(),
        ],
        k: 31,
        threads: 2,
        ..Default::default()
    };
    let summary = run_kmercountexact(&kc_cfg).unwrap();
    assert!(
        summary.estimate.heterozygosity_est > 0.003 && summary.estimate.heterozygosity_est < 0.05,
        "expected detected heterozygosity near 0.015, got {:.6} (main_peak={}, peaks={:?})",
        summary.estimate.heterozygosity_est,
        summary.estimate.main_peak,
        summary.estimate.peaks
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcountunique_saturation_unique_vs_duplicates() {
    let dir = temp_dir("countunique");
    let uniq_r1 = dir.join("uniq_r1.fq");
    let uniq_r2 = dir.join("uniq_r2.fq");
    let dup_r1 = dir.join("dup_r1.fq");
    let dup_r2 = dir.join("dup_r2.fq");
    let out_uniq = dir.join("uniq.txt");
    let out_dup = dir.join("dup.txt");

    // Generate 3000 completely unique paired reads.
    let mut w1 = AutoWriter::create(uniq_r1.to_str().unwrap(), true, 2).unwrap();
    let mut w2 = AutoWriter::create(uniq_r2.to_str().unwrap(), true, 2).unwrap();
    let qual = vec![b'I'; 100];
    for i in 0..3000u64 {
        let s1 = random_dna(100, 10_000 + i * 2);
        let s2 = random_dna(100, 10_000 + i * 2 + 1);
        writeln!(w1, "@u{}/1\n{}\n+\n{}", i, String::from_utf8_lossy(&s1), String::from_utf8_lossy(&qual)).unwrap();
        writeln!(w2, "@u{}/2\n{}\n+\n{}", i, String::from_utf8_lossy(&s2), String::from_utf8_lossy(&qual)).unwrap();
    }
    w1.finish().unwrap();
    w2.finish().unwrap();

    // Generate 3000 paired reads from a pool of only 400 unique templates (heavy PCR duplication).
    let pool: Vec<(Vec<u8>, Vec<u8>)> = (0..400u64)
        .map(|i| (random_dna(100, 50_000 + i * 2), random_dna(100, 50_000 + i * 2 + 1)))
        .collect();
    let mut d1 = AutoWriter::create(dup_r1.to_str().unwrap(), true, 2).unwrap();
    let mut d2 = AutoWriter::create(dup_r2.to_str().unwrap(), true, 2).unwrap();
    for i in 0..3000usize {
        let (ref s1, ref s2) = pool[i % pool.len()];
        writeln!(d1, "@d{}/1\n{}\n+\n{}", i, String::from_utf8_lossy(s1), String::from_utf8_lossy(&qual)).unwrap();
        writeln!(d2, "@d{}/2\n{}\n+\n{}", i, String::from_utf8_lossy(s2), String::from_utf8_lossy(&qual)).unwrap();
    }
    d1.finish().unwrap();
    d2.finish().unwrap();

    let s_uniq = run_bbcountunique(&CountUniqueConfig {
        in1: uniq_r1.to_str().unwrap().to_string(),
        in2: Some(uniq_r2.to_str().unwrap().to_string()),
        out: out_uniq.to_str().unwrap().to_string(),
        k: 31,
        interval: 500,
        ..Default::default()
    })
    .unwrap();

    let s_dup = run_bbcountunique(&CountUniqueConfig {
        in1: dup_r1.to_str().unwrap().to_string(),
        in2: Some(dup_r2.to_str().unwrap().to_string()),
        out: out_dup.to_str().unwrap().to_string(),
        k: 31,
        interval: 500,
        ..Default::default()
    })
    .unwrap();

    assert_eq!(s_uniq.rows.len(), 6);
    assert_eq!(s_dup.rows.len(), 6);

    // Unique library stays ~100% novel in every interval.
    for row in &s_uniq.rows {
        assert!(row.first_pct > 99.0 && row.pair_pct > 99.0);
    }
    // Duplicate library saturates: interval 1 has 400/500 = 80%, interval 2..6 drop to 0%.
    assert!(s_dup.rows[0].pair_pct > 75.0 && s_dup.rows[0].pair_pct < 85.0);
    assert!(s_dup.rows[1].pair_pct < 1.0);
    assert!(s_dup.rows[5].first_pct < 1.0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_loglog_hll_accuracy_100k_distinct() {
    let dir = temp_dir("loglog_100k");
    let fa = dir.join("seq100k.fa");
    let out = dir.join("ll.txt");

    let seq = random_dna(100_030, 12345);
    write_fasta_file(&fa, &[("ctg1", &seq)]);

    let exact = run_kmercountexact(&KmerCountExactConfig {
        inputs: vec![fa.to_str().unwrap().to_string()],
        k: 31,
        threads: 2,
        ..Default::default()
    })
    .unwrap();

    let ll = run_loglog(&LogLogConfig {
        inputs: vec![fa.to_str().unwrap().to_string()],
        k: 31,
        buckets: 4096,
        seed: 7,
        out: Some(out.to_str().unwrap().to_string()),
        threads: 2,
        ..Default::default()
    })
    .unwrap();

    let rel_err = ((ll.cardinality as f64) - (exact.unique_kmers as f64)).abs()
        / (exact.unique_kmers as f64);
    assert!(
        rel_err < 0.025,
        "expected HLL error < 2.5%, got {:.4}% (est={}, exact={})",
        rel_err * 100.0,
        ll.cardinality,
        exact.unique_kmers
    );

    // Verify small-cardinality linear regime accuracy as well.
    let mut small = HyperLogLog::new(2048, 0).unwrap();
    for i in 0..500u64 {
        small.add_kmer(i);
    }
    let small_est = small.estimate();
    let small_err = (small_est - 500.0).abs() / 500.0;
    assert!(
        small_err < 0.05,
        "small cardinality HLL error too large: est={:.1}",
        small_est
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_mutate_exact_target_ani_95_and_vcf() {
    let dir = temp_dir("mutate_95");
    let ref_fa = dir.join("ref.fa");
    let mut_fa = dir.join("mut.fa");
    let vcf = dir.join("truth.vcf");

    let seq = random_dna(200_000, 31415);
    write_fasta_file(&ref_fa, &[("genome1", &seq)]);

    let summary = run_mutate(&MutateConfig {
        in1: ref_fa.to_str().unwrap().to_string(),
        out: mut_fa.to_str().unwrap().to_string(),
        vcf: Some(vcf.to_str().unwrap().to_string()),
        target_id: Some(0.95),
        max_indel: 5,
        seed: 42,
        ..Default::default()
    })
    .unwrap();

    let ani_pct = summary.empirical_identity * 100.0;
    assert!(
        (ani_pct - 95.0).abs() <= 0.2,
        "expected ANI 95.0% +/- 0.2%, got {:.3}%",
        ani_pct
    );

    let vcf_txt = fs::read_to_string(&vcf).unwrap();
    assert!(vcf_txt.contains("##fileformat=VCFv4.2"));
    let vcf_lines: Vec<&str> = vcf_txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        vcf_lines.len() as u64,
        summary.subs_added + summary.ins_events + summary.del_events
    );
    // Spot-check that VCF REF alleles match the original reference coordinates.
    for line in vcf_lines.iter().take(50) {
        let cols: Vec<&str> = line.split('\t').collect();
        let pos1: usize = cols[1].parse().unwrap();
        let ref_al = cols[3].as_bytes();
        assert_eq!(&seq[pos1 - 1..pos1 - 1 + ref_al.len()], ref_al);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_randomreads_pe_inserts_reproducibility_and_long_reads() {
    let dir = temp_dir("rr_pe");
    let ref_fa = dir.join("ref.fa");
    let c1 = random_dna(30_000, 111);
    let c2 = random_dna(20_000, 222);
    write_fasta_file(&ref_fa, &[("ctgA", &c1), ("ctgB", &c2)]);

    let a1 = dir.join("a1.fq");
    let a2 = dir.join("a2.fq");
    let b1 = dir.join("b1.fq");
    let b2 = dir.join("b2.fq");

    let cfg_t1 = RandomReadsConfig {
        reference: ref_fa.to_str().unwrap().to_string(),
        out1: a1.to_str().unwrap().to_string(),
        out2: Some(a2.to_str().unwrap().to_string()),
        reads: Some(2000),
        paired: true,
        paired_explicit: true,
        length: 150,
        min_insert: 250,
        max_insert: 450,
        add_errors: true,
        quality: 35,
        seed: 42,
        threads: 1,
        ..Default::default()
    };
    let mut cfg_t2 = cfg_t1.clone();
    cfg_t2.out1 = b1.to_str().unwrap().to_string();
    cfg_t2.out2 = Some(b2.to_str().unwrap().to_string());
    cfg_t2.threads = 2;

    run_randomreads(&cfg_t1).unwrap();
    run_randomreads(&cfg_t2).unwrap();

    // Byte-for-byte reproducibility between seed=42 threads=1 and threads=2.
    assert_eq!(fs::read(&a1).unwrap(), fs::read(&b1).unwrap());
    assert_eq!(fs::read(&a2).unwrap(), fs::read(&b2).unwrap());

    // Parse insert sizes from read headers (`SYN_{id}_{contig}_{start}_{ins}_{strand} 1:`).
    let mut fx = FastxReader::new(open_auto_reader(a1.to_str().unwrap()).unwrap());
    let mut rec = FastxRecord::default();
    let mut inserts = Vec::new();
    while fx.next_record(&mut rec).unwrap() {
        assert_eq!(rec.seq.len(), 150);
        let hdr = String::from_utf8_lossy(rec.id()).into_owned();
        let parts: Vec<&str> = hdr.split('_').collect();
        let ins: usize = parts[parts.len() - 2].parse().unwrap();
        assert!((250..=450).contains(&ins), "insert {} out of [250,450]", ins);
        inserts.push(ins as f64);
    }
    assert_eq!(inserts.len(), 2000);
    let mean_ins: f64 = inserts.iter().sum::<f64>() / (inserts.len() as f64);
    assert!(
        (mean_ins - 350.0).abs() < 10.0,
        "expected mean insert near 350, got {:.2}",
        mean_ins
    );

    // Test ONT long-read + metagenome mode.
    let ont_out = dir.join("ont.fq");
    let ont_summary = run_randomreads(&RandomReadsConfig {
        reference: ref_fa.to_str().unwrap().to_string(),
        out1: ont_out.to_str().unwrap().to_string(),
        reads: Some(50),
        ont: true,
        metagenome: true,
        seed: 99,
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(ont_summary.reads_generated, 50);
    assert!(!ont_summary.paired);
    assert!(ont_summary.bases_generated > 50 * 2_000);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_shred_coordinate_tiling_and_variance() {
    let dir = temp_dir("shred");
    let in_fa = dir.join("in.fa");
    let out_fixed = dir.join("fixed.fa");
    let out_var = dir.join("var.fa");

    let seq = random_dna(12_300, 888);
    let short = random_dna(400, 889);
    write_fasta_file(&in_fa, &[("ctg1", &seq), ("short", &short)]);

    // Fixed 5000 bp windows with 1000 bp overlap and minlength=500 -> step=4000:
    // [0,5000), [4000,9000), [8000,12300) (len 4300 >= 500). `short` (400 < 500) skipped.
    let sum = run_shred(&ShredConfig {
        in1: in_fa.to_str().unwrap().to_string(),
        out: out_fixed.to_str().unwrap().to_string(),
        length: 5000,
        min_length: 500,
        overlap: 1000,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(sum.shreds_out, 3);

    let mut fx = FastxReader::new(open_auto_reader(out_fixed.to_str().unwrap()).unwrap());
    let mut rec = FastxRecord::default();
    let expected = [
        ("ctg1_0_5000", 0usize, 5000usize),
        ("ctg1_4000_9000", 4000, 9000),
        ("ctg1_8000_12300", 8000, 12300),
    ];
    for (hdr, s, e) in expected {
        assert!(fx.next_record(&mut rec).unwrap());
        assert_eq!(String::from_utf8_lossy(rec.id()), hdr);
        assert_eq!(&rec.seq[..], &seq[s..e]);
    }
    assert!(!fx.next_record(&mut rec).unwrap());

    // Variable-length shreds via median + variance.
    let var_sum = run_shred(&ShredConfig {
        in1: in_fa.to_str().unwrap().to_string(),
        out: out_var.to_str().unwrap().to_string(),
        median: Some(2000),
        variance: 500,
        min_length: 500,
        seed: 12,
        ..Default::default()
    })
    .unwrap();
    assert!(var_sum.shreds_out >= 5);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_io_roundtrip_and_truncated_rejection() {
    let dir = temp_dir("gz_io");
    let ref_gz = dir.join("ref.fa.gz");
    let mut_gz = dir.join("mut.fa.gz");
    let shred_gz = dir.join("shred.fa.gz");

    let seq = random_dna(15_000, 555);
    write_fasta_file(&ref_gz, &[("gzctg", &seq)]);

    let mut_sum = run_mutate(&MutateConfig {
        in1: ref_gz.to_str().unwrap().to_string(),
        out: mut_gz.to_str().unwrap().to_string(),
        target_id: Some(0.98),
        seed: 7,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(mut_sum.contigs_processed, 1);

    let sh_sum = run_shred(&ShredConfig {
        in1: mut_gz.to_str().unwrap().to_string(),
        out: shred_gz.to_str().unwrap().to_string(),
        length: 3000,
        min_length: 500,
        ..Default::default()
    })
    .unwrap();
    assert!(sh_sum.shreds_out >= 4);

    let kc = run_kmercountexact(&KmerCountExactConfig {
        inputs: vec![shred_gz.to_str().unwrap().to_string()],
        k: 31,
        threads: 2,
        ..Default::default()
    })
    .unwrap();
    assert!(kc.unique_kmers > 10_000);

    // Truncated gzip must fail cleanly rather than silently returning partial data.
    let raw = fs::read(&ref_gz).unwrap();
    let trunc_path = dir.join("trunc.fa.gz");
    fs::write(&trunc_path, &raw[..raw.len() / 2]).unwrap();
    let err = run_loglog(&LogLogConfig {
        inputs: vec![trunc_path.to_str().unwrap().to_string()],
        ..Default::default()
    });
    assert!(err.is_err(), "truncated gzip must return an error");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_argv0_multicall_dispatch() {
    let cases = [
        ("/usr/local/bin/kmercountexact.sh", "kmercountexact"),
        ("khist.sh", "kmercountexact"),
        ("bbcountunique.sh", "bbcountunique"),
        ("/opt/bbmap/loglog.sh", "loglog"),
        ("randomreads.sh", "randomreads"),
        ("mutate.sh", "mutate"),
        ("shred.sh", "shred"),
    ];
    for (argv0, expected) in cases {
        let args = vec![argv0.to_string(), "in=foo.fa".to_string()];
        let (sub, rest) = resolve_subcommand(&args).unwrap();
        assert_eq!(sub, expected);
        assert_eq!(rest, &["in=foo.fa".to_string()]);
    }

    // Direct binary invocation with subcommand.
    let args = vec![
        "bbkmer-rs".to_string(),
        "loglog".to_string(),
        "in=foo.fa".to_string(),
    ];
    let (sub, rest) = resolve_subcommand(&args).unwrap();
    assert_eq!(sub, "loglog");
    assert_eq!(rest, &["in=foo.fa".to_string()]);
}

#[test]
fn test_threads_1_vs_2_determinism() {
    let dir = temp_dir("det_t1_t2");
    let r1 = dir.join("r1.fa");
    let r2 = dir.join("r2.fa");
    let seq1 = random_dna(25_000, 1001);
    let seq2 = random_dna(25_000, 1002);
    write_fasta_file(&r1, &[("s1", &seq1)]);
    write_fasta_file(&r2, &[("s2", &seq2)]);

    let kh1 = dir.join("khist1.txt");
    let kh2 = dir.join("khist2.txt");
    let out1 = dir.join("kmers1.fa");
    let out2 = dir.join("kmers2.fa");

    let s1 = run_kmercountexact(&KmerCountExactConfig {
        inputs: vec![r1.to_str().unwrap().to_string(), r2.to_str().unwrap().to_string()],
        k: 31,
        khist: Some(kh1.to_str().unwrap().to_string()),
        out: Some(out1.to_str().unwrap().to_string()),
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    let s2 = run_kmercountexact(&KmerCountExactConfig {
        inputs: vec![r1.to_str().unwrap().to_string(), r2.to_str().unwrap().to_string()],
        k: 31,
        khist: Some(kh2.to_str().unwrap().to_string()),
        out: Some(out2.to_str().unwrap().to_string()),
        threads: 2,
        ..Default::default()
    })
    .unwrap();

    assert_eq!(s1.unique_kmers, s2.unique_kmers);
    assert_eq!(s1.total_kmers, s2.total_kmers);
    assert_eq!(fs::read(&kh1).unwrap(), fs::read(&kh2).unwrap());
    assert_eq!(fs::read(&out1).unwrap(), fs::read(&out2).unwrap());

    // LogLog determinism between threads=1 and threads=2.
    let ll1 = run_loglog(&LogLogConfig {
        inputs: vec![r1.to_str().unwrap().to_string()],
        k: 31,
        buckets: 2048,
        seed: 42,
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    let ll2 = run_loglog(&LogLogConfig {
        inputs: vec![r1.to_str().unwrap().to_string()],
        k: 31,
        buckets: 2048,
        seed: 42,
        threads: 2,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(ll1.cardinality, ll2.cardinality);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kmercountexact_canonical_max_strand_and_hist_columns() {
    let dir = temp_dir("canon_max");
    let fa = dir.join("one.fa");
    let dump = dir.join("dump.fa");
    let khist2 = dir.join("k2.txt");
    let khist3 = dir.join("k3.txt");

    // 21-mer "AAAAAAAAAAAAAAAAAAAAC" vs its revcomp "GTTTTTTTTTTTTTTTTTTTT":
    // In 2-bit encoding (A=0, C=1, G=2, T=3), revcomp > fwd, so BBTools canonical is max(fwd, rc).
    let seq = b"AAAAAAAAAAAAAAAAAAAAC";
    write_fasta_file(&fa, &[("s1", seq)]);

    run_kmercountexact(&KmerCountExactConfig {
        inputs: vec![fa.to_str().unwrap().to_string()],
        k: 21,
        khist: Some(khist2.to_str().unwrap().to_string()),
        out: Some(dump.to_str().unwrap().to_string()),
        threads: 1,
        ..Default::default()
    })
    .unwrap();

    let dump_txt = fs::read_to_string(&dump).unwrap();
    assert_eq!(dump_txt, ">1\nGTTTTTTTTTTTTTTTTTTTT\n");
    let k2_txt = fs::read_to_string(&khist2).unwrap();
    assert_eq!(k2_txt, "#Depth\tCount\n1\t1\n");

    run_kmercountexact(&KmerCountExactConfig {
        inputs: vec![fa.to_str().unwrap().to_string()],
        k: 21,
        hist_columns: 3,
        khist: Some(khist3.to_str().unwrap().to_string()),
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    let k3_txt = fs::read_to_string(&khist3).unwrap();
    assert_eq!(k3_txt, "#Depth\tRawCount\tCount\n1\t1\t1\n");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcountunique_paired_r1_r2_isolation_defaults_and_interleaved_auto() {
    let dir = temp_dir("cu_paired_iso");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let il = dir.join("il.fq");
    let out_se = dir.join("se.txt");
    let out_pe = dir.join("pe.txt");
    let out_il = dir.join("il.txt");

    // Default config must match BBTools: k=25, interleaved=auto (None), rcomp=false.
    let def = CountUniqueConfig::default();
    assert_eq!(def.k, 25);
    assert_eq!(def.interleaved, None);
    assert!(!def.rcomp);

    // Construct 100 read pairs where R2 shares sequences with earlier R1 reads
    // (including reverse-complemented fragments). r1_first must NOT depend on R2!
    let mut w1 = AutoWriter::create(r1.to_str().unwrap(), true, 2).unwrap();
    let mut w2 = AutoWriter::create(r2.to_str().unwrap(), true, 2).unwrap();
    let mut wil = AutoWriter::create(il.to_str().unwrap(), true, 2).unwrap();
    let qual = "I".repeat(60);
    let seqs: Vec<Vec<u8>> = (0..100u64).map(|i| random_dna(60, 42_000 + i)).collect();
    for i in 0..100usize {
        // R1 uses seqs[i] (100% unique within R1).
        // R2 reuses seqs[(i + 50) % 100] (100% unique within R2, 100% colliding with R1!).
        let s1 = String::from_utf8_lossy(&seqs[i]);
        let s2 = String::from_utf8_lossy(&seqs[(i + 50) % 100]);
        writeln!(w1, "@p{i}/1\n{s1}\n+\n{qual}").unwrap();
        writeln!(w2, "@p{i}/2\n{s2}\n+\n{qual}").unwrap();
        writeln!(wil, "@p{i}/1\n{s1}\n+\n{qual}").unwrap();
        writeln!(wil, "@p{i}/2\n{s2}\n+\n{qual}").unwrap();
    }
    w1.finish().unwrap();
    w2.finish().unwrap();
    wil.finish().unwrap();

    let se = run_bbcountunique(&CountUniqueConfig {
        in1: r1.to_str().unwrap().to_string(),
        out: out_se.to_str().unwrap().to_string(),
        interval: 100,
        ..Default::default()
    })
    .unwrap();
    let pe = run_bbcountunique(&CountUniqueConfig {
        in1: r1.to_str().unwrap().to_string(),
        in2: Some(r2.to_str().unwrap().to_string()),
        out: out_pe.to_str().unwrap().to_string(),
        interval: 100,
        ..Default::default()
    })
    .unwrap();
    let il_res = run_bbcountunique(&CountUniqueConfig {
        in1: il.to_str().unwrap().to_string(),
        out: out_il.to_str().unwrap().to_string(),
        interval: 100,
        ..Default::default()
    })
    .unwrap();

    // R1 uniqueness must be 100% both alone and when paired with colliding R2;
    // R2 uniqueness must also be 100% (each R2 is unique within R2);
    // combined `first` uniqueness must be 50% (100 unique out of 200 total reads).
    assert!((se.rows[0].r1_first_pct - 100.0).abs() < 1e-6);
    assert!((pe.rows[0].r1_first_pct - 100.0).abs() < 1e-6);
    assert!((pe.rows[0].r2_first_pct - 100.0).abs() < 1e-6);
    assert!((pe.rows[0].first_pct - 50.0).abs() < 1e-6);

    // Interleaved auto-detection must detect pairing and match twin-file PE output exactly.
    assert_eq!(il_res.pairs_processed, 100);
    assert_eq!(fs::read(&out_pe).unwrap(), fs::read(&out_il).unwrap());

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn test_bbcountunique_pipe_auto_detects_interleaved_without_reopen() {
    let dir = temp_dir("cu_fifo_interleaved");
    let fifo = dir.join("reads.fa");
    let out = dir.join("out.txt");

    let status = std::process::Command::new("mkfifo")
        .arg(&fifo)
        .status()
        .expect("mkfifo failed");
    assert!(status.success());

    let payload = b">x/1\nACGTAC\n>x/2\nTGCATG\n".to_vec();
    let fifo_writer = fifo.clone();
    let writer_handle = std::thread::spawn(move || {
        let mut f = fs::File::create(&fifo_writer).expect("open fifo for write");
        f.write_all(&payload).expect("write fifo payload");
    });

    let summary = run_bbcountunique(&CountUniqueConfig {
        in1: fifo.to_str().unwrap().to_string(),
        out: out.to_str().unwrap().to_string(),
        k: 3,
        interval: 1,
        interleaved: None,
        ..Default::default()
    })
    .expect("bbcountunique should read interleaved FIFO in a single pass");

    writer_handle.join().expect("fifo writer thread panicked");
    assert_eq!(summary.reads_processed, 2);
    assert_eq!(summary.pairs_processed, 1);
    assert_eq!(summary.rows.len(), 1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcountunique_rejects_unequal_paired_inputs_both_directions() {
    let dir = temp_dir("cu_unequal_pairs");
    let one = dir.join("one.fa");
    let two = dir.join("two.fa");
    let out1 = dir.join("out1.txt");
    let out2 = dir.join("out2.txt");

    write_fasta_file(&one, &[("r1", b"ACGTAC")]);
    write_fasta_file(&two, &[("r1", b"TGCATG"), ("r2", b"GGGCCC")]);

    // in1 shorter than in2 must fail.
    let err_short_r1 = run_bbcountunique(&CountUniqueConfig {
        in1: one.to_str().unwrap().to_string(),
        in2: Some(two.to_str().unwrap().to_string()),
        out: out1.to_str().unwrap().to_string(),
        k: 3,
        interval: 1,
        ..Default::default()
    })
    .expect_err("must reject in1 shorter than in2");
    assert_eq!(err_short_r1.kind(), std::io::ErrorKind::UnexpectedEof);

    // in1 longer than in2 must also fail.
    let err_short_r2 = run_bbcountunique(&CountUniqueConfig {
        in1: two.to_str().unwrap().to_string(),
        in2: Some(one.to_str().unwrap().to_string()),
        out: out2.to_str().unwrap().to_string(),
        k: 3,
        interval: 1,
        ..Default::default()
    })
    .expect_err("must reject in1 longer than in2");
    assert_eq!(err_short_r2.kind(), std::io::ErrorKind::UnexpectedEof);

    let _ = fs::remove_dir_all(&dir);
}
