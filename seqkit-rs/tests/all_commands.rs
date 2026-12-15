//! Comprehensive unit and integration tests for all 10 `seqkit-rs` subcommands.

use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{ErrorKind, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use seqkit_rs::cmd_concat::{run_concat, ConcatArgs};
use seqkit_rs::cmd_fx2tab::{run_fx2tab, Fx2TabArgs};
use seqkit_rs::cmd_grep::{run_grep, GrepArgs};
use seqkit_rs::cmd_normalize_asm::{
    parse_header, run_normalize_asm, HeaderFormat, NormalizeAsmArgs,
};
use seqkit_rs::cmd_rmdup::{run_rmdup, RmdupArgs};
use seqkit_rs::cmd_sample::{run_sample, SampleArgs};
use seqkit_rs::cmd_seq::{run_seq, SeqArgs};
use seqkit_rs::cmd_sliding::{run_sliding, SlidingArgs};
use seqkit_rs::cmd_split2::{parse_length_spec, run_split2, Split2Args};
use seqkit_rs::cmd_stats::{
    compute_file_stats, nx_from_sorted, quartiles_sorted, run_stats, StatsArgs,
};
use seqkit_rs::fastx::{FastxReader, Record};
use seqkit_rs::io_util::{AutoReader, GzReader, GzWriter};
use seqkit_rs::seq_ops::{hash128_bytes, hash128_canonical, reverse_complement_vec, sha256_hex};

static TMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn make_tmp_dir(tag: &str) -> PathBuf {
    let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "seqkit_rs_test_{}_{}_{}",
        std::process::id(),
        tag,
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn read_all_records(path: &Path) -> Vec<Record> {
    let mut fx = FastxReader::new(AutoReader::open(path).unwrap());
    let mut rec = Record::default();
    let mut out = Vec::new();
    while fx.next_record(&mut rec).unwrap() {
        out.push(rec.clone());
    }
    out
}

#[test]
fn test_sha256_and_hash128_rc_symmetry() {
    // FIPS 180-4 test vectors.
    assert_eq!(
        std::str::from_utf8(&sha256_hex(b"")).unwrap(),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        std::str::from_utf8(&sha256_hex(b"abc")).unwrap(),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );

    // Canonical 128-bit hash must agree for sequence and its reverse complement across all lengths.
    for len in [1usize, 7, 8, 15, 16, 17, 31, 32, 33, 100, 257] {
        let bases = b"ACGTNacgtnRYSW";
        let seq: Vec<u8> = (0..len).map(|i| bases[(i * 7 + 3) % bases.len()]).collect();
        let rc = reverse_complement_vec(&seq);
        assert_eq!(
            hash128_canonical(&seq, false),
            hash128_canonical(&rc, false),
            "canonical hash mismatch at len={len}"
        );
        assert_eq!(
            hash128_canonical(&seq, true),
            hash128_canonical(&rc, true),
            "case-insensitive canonical hash mismatch at len={len}"
        );
        // Hash of explicit RC must equal streaming RC hash.
        assert_eq!(
            hash128_bytes(&rc, false),
            seqkit_rs::seq_ops::hash128_rc_bytes(&seq, false),
            "streaming RC hash mismatch at len={len}"
        );
    }
}

#[test]
fn test_stats_exactness_n50_n90_quartiles_and_fastq() {
    assert_eq!(quartiles_sorted(&[1, 2, 3, 4]), (1.5, 2.5, 3.5));
    assert_eq!(quartiles_sorted(&[1, 2, 3, 4, 5]), (2.0, 3.0, 4.0));
    assert_eq!(quartiles_sorted(&[1, 2, 3, 4, 5, 6]), (2.0, 3.5, 5.0));
    assert_eq!(quartiles_sorted(&[1, 2, 3, 4, 5, 6, 7]), (2.5, 4.0, 5.5));
    assert_eq!(quartiles_sorted(&[1, 2, 3, 4, 5, 6, 7, 8]), (2.5, 4.5, 6.5));

    // Lengths: [10, 20, 30, 40], sum = 100. Descending: 40 (40), 30 (70>=50 -> N50=30), 20 (90>=90 -> N90=20).
    let lens = [10u64, 20, 30, 40];
    assert_eq!(nx_from_sorted(&lens, 100, 50), 30);
    assert_eq!(nx_from_sorted(&lens, 100, 90), 20);

    let dir = make_tmp_dir("stats");
    let fa = dir.join("test.fa");
    fs::write(
        &fa,
        ">s1\nGGGGGGGGGG\n>s2\nAAAAAAAAAAAAAAAAAAAA\n>s3\nCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC\n>s4\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n",
    )
    .unwrap();
    let fq = dir.join("test.fq");
    // Q scores: 'I' = Phred 40 (>=30), '5' = Phred 20 (>=20, <30), '#' = Phred 2 (<20).
    fs::write(
        &fq,
        "@r1\nACGT\n+\nII5#\n@r2\nGGCC\n+\nIIII\n",
    )
    .unwrap();

    let out_tsv = dir.join("stats.tsv");
    let args = StatsArgs {
        files: vec![fa.to_string_lossy().into(), fq.to_string_lossy().into()],
        out_file: out_tsv.to_string_lossy().into(),
        threads: 2,
        ..StatsArgs::default()
    };
    run_stats(&args).unwrap();
    let text = fs::read_to_string(&out_tsv).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 3);
    let c1: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(c1[1], "FASTA");
    assert_eq!(c1[3], "4");
    assert_eq!(c1[4], "100");
    assert_eq!(c1[8], "15.0"); // Q1
    assert_eq!(c1[9], "25.0"); // Q2
    assert_eq!(c1[10], "35.0"); // Q3
    assert_eq!(c1[12], "30"); // N50
    assert_eq!(c1[13], "20"); // N90
    assert_eq!(c1[14], "40.00"); // GC%

    let c2: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(c2[1], "FASTQ");
    assert_eq!(c2[3], "2");
    assert_eq!(c2[4], "8");
    assert_eq!(c2[14], "75.00"); // 6/8 GC
    assert_eq!(c2[15], "87.50"); // 7/8 >= Q20
    assert_eq!(c2[16], "75.00"); // 6/8 >= Q30

    // Verify chunk-parallel FASTA stats (>2MB) matches single-thread exactly.
    let big_fa = dir.join("big.fa");
    {
        let mut f = File::create(&big_fa).unwrap();
        let unit = "ACGTACGTGCGCATATTACG";
        for i in 0..4500 {
            writeln!(f, ">c_{i}").unwrap();
            let reps = 20 + (i % 15);
            for _ in 0..reps {
                f.write_all(unit.as_bytes()).unwrap();
            }
            f.write_all(b"\n").unwrap();
        }
    }
    let st1 = compute_file_stats(big_fa.to_str().unwrap(), &args, 1).unwrap();
    let st2 = compute_file_stats(big_fa.to_str().unwrap(), &args, 2).unwrap();
    assert_eq!(st1.num_seqs, st2.num_seqs);
    assert_eq!(st1.sum_len, st2.sum_len);
    assert_eq!(st1.n50, st2.n50);
    assert_eq!(st1.n90, st2.n90);
    assert_eq!(st1.q1, st2.q1);
    assert_eq!(st1.q2, st2.q2);
    assert_eq!(st1.q3, st2.q3);
    assert!((st1.gc_pct - st2.gc_pct).abs() < 1e-12);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multimember_gzip_io_and_grep() {
    let dir = make_tmp_dir("multigz_grep");
    let gz1 = dir.join("part1.fa.gz");
    let gz2 = dir.join("part2.fa.gz");
    {
        let mut w1 = GzWriter::create(&gz1, 6).unwrap();
        w1.write_all(b">seq1 desc1\nAAACGTTTTT\n>seq2 desc2\nGGGGCCCCAA\n")
            .unwrap();
        w1.finish().unwrap();
        let mut w2 = GzWriter::create(&gz2, 6).unwrap();
        w2.write_all(b">seq3 desc3\nTTTTACGTAA\n>seq4 desc4\nCCCCCCCCCC\n")
            .unwrap();
        w2.finish().unwrap();
    }
    // Concatenate two independent gzip members into one file.
    let multi_gz = dir.join("multi.fa.gz");
    let mut combined = fs::read(&gz1).unwrap();
    combined.extend_from_slice(&fs::read(&gz2).unwrap());
    fs::write(&multi_gz, &combined).unwrap();

    let recs = read_all_records(&multi_gz);
    assert_eq!(recs.len(), 4);

    // 1. Exact ID list (-f) from multi-member .gz -> .gz output.
    let ids = dir.join("ids.txt");
    fs::write(&ids, "seq1\nseq3\n").unwrap();
    let out_id = dir.join("by_id.fa.gz");
    run_grep(&GrepArgs {
        files: vec![multi_gz.to_string_lossy().into()],
        out_file: out_id.to_string_lossy().into(),
        pattern_file: Some(ids.to_string_lossy().into()),
        ..GrepArgs::default()
    })
    .unwrap();
    let id_recs = read_all_records(&out_id);
    assert_eq!(
        id_recs.iter().map(|r| r.id()).collect::<Vec<_>>(),
        vec![b"seq1".as_slice(), b"seq3".as_slice()]
    );

    // 2. Inverted (-v) pattern match (-p).
    let out_inv = dir.join("inv.fa");
    run_grep(&GrepArgs {
        files: vec![multi_gz.to_string_lossy().into()],
        out_file: out_inv.to_string_lossy().into(),
        patterns: vec!["seq2".to_string(), "seq4".to_string()],
        invert_match: true,
        ..GrepArgs::default()
    })
    .unwrap();
    let inv_recs = read_all_records(&out_inv);
    assert_eq!(
        inv_recs.iter().map(|r| r.id()).collect::<Vec<_>>(),
        vec![b"seq1".as_slice(), b"seq3".as_slice()]
    );

    // 3. Canonical sequence search (-s): pattern "TTGG" matches seq2 ("...CCAA", RC is "TTGG...")!
    let out_seq = dir.join("by_seq.fa");
    run_grep(&GrepArgs {
        files: vec![multi_gz.to_string_lossy().into()],
        out_file: out_seq.to_string_lossy().into(),
        patterns: vec!["TTGGGG".to_string()],
        by_seq: true,
        ..GrepArgs::default()
    })
    .unwrap();
    let seq_recs = read_all_records(&out_seq);
    assert_eq!(
        seq_recs.iter().map(|r| r.id()).collect::<Vec<_>>(),
        vec![b"seq2".as_slice()]
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seq_transforms_and_filters() {
    let dir = make_tmp_dir("seq");
    let fq = dir.join("in.fq");
    fs::write(&fq, "@r1 meta\na-c-g-u\n+\nA#B#C#D\n@r2\naa\n+\nII\n").unwrap();
    let out = dir.join("out.fq");
    run_seq(&SeqArgs {
        files: vec![fq.to_string_lossy().into()],
        out_file: out.to_string_lossy().into(),
        min_len: Some(4),
        max_len: Some(10),
        remove_gaps: true,
        rna2dna: true,
        reverse: true,
        complement: true,
        upper_case: true,
        ..SeqArgs::default()
    })
    .unwrap();
    let recs = read_all_records(&out);
    assert_eq!(recs.len(), 1);
    assert_eq!(recs[0].id(), b"r1");
    // "a-c-g-u" -> gapless "acgu" -> rna2dna "acgt" -> RC "acgt" -> upper "ACGT".
    assert_eq!(recs[0].seq, b"ACGT");
    // Qual "A#B#C#D" -> gapless "ABCD" -> reversed "DCBA".
    assert_eq!(recs[0].qual, b"DCBA");

    // Test name-only extraction (-n).
    let names = dir.join("names.txt");
    run_seq(&SeqArgs {
        files: vec![fq.to_string_lossy().into()],
        out_file: names.to_string_lossy().into(),
        name_only: true,
        ..SeqArgs::default()
    })
    .unwrap();
    assert_eq!(fs::read_to_string(&names).unwrap(), "r1 meta\nr2\n");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_rmdup_canonical_rc_and_name() {
    let dir = make_tmp_dir("rmdup");
    let fa = dir.join("dups.fa");
    // s1 ("ACGTAA") and s2 ("TTACGT") are exact reverse complements!
    // s3 ("ACGTAA") is an exact forward duplicate of s1.
    // s4 ("GGGGCC") is unique.
    fs::write(
        &fa,
        ">s1\nACGTAA\n>s2\nTTACGT\n>s3\nACGTAA\n>s4\nGGGGCC\n",
    )
    .unwrap();

    let out = dir.join("dedup.fa");
    let dup_list = dir.join("dups.txt");
    let dup_seqs = dir.join("removed.fa");
    run_rmdup(&RmdupArgs {
        files: vec![fa.to_string_lossy().into()],
        out_file: out.to_string_lossy().into(),
        by_seq: true,
        dup_num_file: Some(dup_list.to_string_lossy().into()),
        dup_seqs_file: Some(dup_seqs.to_string_lossy().into()),
        quiet: true,
        ..RmdupArgs::default()
    })
    .unwrap();

    let kept = read_all_records(&out);
    assert_eq!(
        kept.iter().map(|r| r.id()).collect::<Vec<_>>(),
        vec![b"s1".as_slice(), b"s4".as_slice()]
    );
    let removed = read_all_records(&dup_seqs);
    assert_eq!(
        removed.iter().map(|r| r.id()).collect::<Vec<_>>(),
        vec![b"s2".as_slice(), b"s3".as_slice()]
    );
    assert_eq!(fs::read_to_string(&dup_list).unwrap(), "3\ts1, s2, s3\n");

    // Name-based deduplication (-n).
    let fa_n = dir.join("dup_names.fa");
    fs::write(&fa_n, ">a\nAAAA\n>a\nTTTT\n>b\nCCCC\n").unwrap();
    let out_n = dir.join("dedup_names.fa");
    run_rmdup(&RmdupArgs {
        files: vec![fa_n.to_string_lossy().into()],
        out_file: out_n.to_string_lossy().into(),
        by_name: true,
        quiet: true,
        ..RmdupArgs::default()
    })
    .unwrap();
    let kept_n = read_all_records(&out_n);
    assert_eq!(kept_n.len(), 2);
    assert_eq!(kept_n[0].seq, b"AAAA");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_split2_parts_size_and_length() {
    assert_eq!(parse_length_spec("10K").unwrap(), 10_000);
    assert_eq!(parse_length_spec("2.5M").unwrap(), 2_500_000);

    let dir = make_tmp_dir("split2");
    let fa = dir.join("in.fa");
    {
        let mut f = File::create(&fa).unwrap();
        for i in 1..=10 {
            writeln!(f, ">c{i}\nACGTACGTAC").unwrap();
        }
    }

    // Split into 3 parts (-p 3).
    let d_parts = dir.join("by_part");
    run_split2(&Split2Args {
        file: Some(fa.to_string_lossy().into()),
        out_dir: Some(d_parts.to_string_lossy().into()),
        by_part: Some(3),
        ..Split2Args::default()
    })
    .unwrap();
    let p1 = read_all_records(&d_parts.join("in.part_001.fa"));
    let p2 = read_all_records(&d_parts.join("in.part_002.fa"));
    let p3 = read_all_records(&d_parts.join("in.part_003.fa"));
    assert_eq!(p1.len() + p2.len() + p3.len(), 10);
    assert_eq!(p1.len(), 4);
    assert_eq!(p2.len(), 3);
    assert_eq!(p3.len(), 3);

    // Split by record count (-s 4) with .gz output.
    let d_size = dir.join("by_size");
    run_split2(&Split2Args {
        file: Some(fa.to_string_lossy().into()),
        out_dir: Some(d_size.to_string_lossy().into()),
        by_size: Some(4),
        extension: Some(".gz".to_string()),
        ..Split2Args::default()
    })
    .unwrap();
    assert_eq!(read_all_records(&d_size.join("in.part_001.fa.gz")).len(), 4);
    assert_eq!(read_all_records(&d_size.join("in.part_002.fa.gz")).len(), 4);
    assert_eq!(read_all_records(&d_size.join("in.part_003.fa.gz")).len(), 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_sample_deterministic_and_paired_lockstep() {
    let dir = make_tmp_dir("sample");
    let r1 = dir.join("R1.fq");
    let r2 = dir.join("R2.fq");
    {
        let mut f1 = File::create(&r1).unwrap();
        let mut f2 = File::create(&r2).unwrap();
        for i in 0..200 {
            writeln!(f1, "@read_{i:04}/1\nACGTACGT\n+\nIIIIIIII").unwrap();
            writeln!(f2, "@read_{i:04}/2\nTGCATGCA\n+\nIIIIIIII").unwrap();
        }
    }

    let o1a = dir.join("out1_a.fq");
    let o2a = dir.join("out2_a.fq");
    let o1b = dir.join("out1_b.fq");
    let o2b = dir.join("out2_b.fq");

    for (o1, o2) in [(&o1a, &o2a), (&o1b, &o2b)] {
        run_sample(&SampleArgs {
            read1: Some(r1.to_string_lossy().into()),
            read2: Some(r2.to_string_lossy().into()),
            out1: Some(o1.to_string_lossy().into()),
            out2: Some(o2.to_string_lossy().into()),
            number: Some(37),
            seed: 42,
            ..SampleArgs::default()
        })
        .unwrap();
    }

    // Identical seed produces byte-for-byte identical outputs.
    assert_eq!(fs::read(&o1a).unwrap(), fs::read(&o1b).unwrap());
    assert_eq!(fs::read(&o2a).unwrap(), fs::read(&o2b).unwrap());

    // Exact count = 37 and strict 1-to-1 pair lockstep with no duplicates.
    let s1 = read_all_records(&o1a);
    let s2 = read_all_records(&o2a);
    assert_eq!(s1.len(), 37);
    assert_eq!(s2.len(), 37);
    let mut uniq = HashSet::new();
    for (a, b) in s1.iter().zip(s2.iter()) {
        let base_a = &a.id()[..a.id().len() - 2];
        let base_b = &b.id()[..b.id().len() - 2];
        assert_eq!(base_a, base_b, "paired-end lockstep broken!");
        assert!(uniq.insert(base_a.to_vec()));
    }

    // Mismatched pair count must error cleanly.
    let r2_short = dir.join("R2_short.fq");
    fs::write(&r2_short, "@read_0000/2\nTGCATGCA\n+\nIIIIIIII\n").unwrap();
    let err = run_sample(&SampleArgs {
        read1: Some(r1.to_string_lossy().into()),
        read2: Some(r2_short.to_string_lossy().into()),
        out1: Some(dir.join("bad1.fq").to_string_lossy().into()),
        out2: Some(dir.join("bad2.fq").to_string_lossy().into()),
        number: Some(5),
        seed: 42,
        ..SampleArgs::default()
    });
    assert!(err.is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_fx2tab_sliding_and_concat() {
    let dir = make_tmp_dir("fx2tab_sliding_concat");
    let fa = dir.join("a.fa");
    fs::write(&fa, ">c1 descA\nGGGGCCNN\n>c2 descB\nACGTACGTAC\n").unwrap();

    // fx2tab
    let tab = dir.join("a.tsv");
    run_fx2tab(&Fx2TabArgs {
        files: vec![fa.to_string_lossy().into()],
        out_file: tab.to_string_lossy().into(),
        threads: 2,
        ..Fx2TabArgs::default()
    })
    .unwrap();
    let rows: Vec<String> = fs::read_to_string(&tab)
        .unwrap()
        .lines()
        .map(|s| s.to_string())
        .collect();
    assert_eq!(
        rows[0],
        "id\tlength\tgc\tgc_skew\tn_count\tmean_q\tsha256_seq"
    );
    let f1: Vec<&str> = rows[1].split('\t').collect();
    assert_eq!(f1[0], "c1");
    assert_eq!(f1[1], "8");
    assert_eq!(f1[2], "75.00");
    assert_eq!(f1[3], "33.33");
    assert_eq!(f1[4], "2");
    assert_eq!(f1[5], "0.00");
    assert_eq!(
        f1[6],
        std::str::from_utf8(&sha256_hex(b"GGGGCCNN")).unwrap()
    );

    // sliding (-W 4 -s 4 -g)
    let sl = dir.join("slide.fa");
    run_sliding(&SlidingArgs {
        files: vec![fa.to_string_lossy().into()],
        out_file: sl.to_string_lossy().into(),
        window: 4,
        step: 4,
        greedy: true,
        ..SlidingArgs::default()
    })
    .unwrap();
    let sl_recs = read_all_records(&sl);
    assert_eq!(sl_recs.len(), 5); // c1: 1-4, 5-8; c2: 1-4, 5-8, 9-10
    assert_eq!(sl_recs[0].id(), b"c1_sliding:1-4");
    assert_eq!(sl_recs[0].seq, b"GGGG");
    assert_eq!(sl_recs[4].id(), b"c2_sliding:9-10");
    assert_eq!(sl_recs[4].seq, b"AC");

    // concat (inner join & full outer join)
    let fa2 = dir.join("b.fa");
    fs::write(&fa2, ">c1 desc2\nTTTT\n>c3 desc3\nAAAA\n").unwrap();
    let cat_inner = dir.join("cat_inner.fa");
    run_concat(&ConcatArgs {
        files: vec![fa.to_string_lossy().into(), fa2.to_string_lossy().into()],
        out_file: cat_inner.to_string_lossy().into(),
        full: false,
        ..ConcatArgs::default()
    })
    .unwrap();
    let ci = read_all_records(&cat_inner);
    assert_eq!(ci.len(), 1);
    assert_eq!(ci[0].header, b"c1 descA|desc2");
    assert_eq!(ci[0].seq, b"GGGGCCNNTTTT");

    let cat_full = dir.join("cat_full.fa");
    run_concat(&ConcatArgs {
        files: vec![fa.to_string_lossy().into(), fa2.to_string_lossy().into()],
        out_file: cat_full.to_string_lossy().into(),
        full: true,
        ..ConcatArgs::default()
    })
    .unwrap();
    assert_eq!(read_all_records(&cat_full).len(), 3);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_normalize_asm_all_headers_and_exact_python_parity() {
    // Verify all 5 header parsers + auto detection.
    let p_mdbg = parse_header("ctg7 length=12000 circular=yes coverage=42.5", HeaderFormat::MetaMdbg);
    assert_eq!(p_mdbg.old_name, "ctg7");
    assert_eq!(p_mdbg.len, Some(12000));
    assert_eq!(p_mdbg.cov, Some(42.5));
    assert_eq!(p_mdbg.circ, Some("Y"));

    let p_mylo = parse_header(
        "u123_len-25000_circular-possibly_depth-18.4-12.1-9.0_duplicated-no mult=18.4",
        HeaderFormat::Myloasm,
    );
    assert_eq!(p_mylo.len, Some(25000));
    assert_eq!(p_mylo.cov, Some(18.4));
    assert_eq!(p_mylo.circ, Some("Y"));

    let p_spades = parse_header("NODE_1_length_181057_cov_3.367707", HeaderFormat::Auto);
    assert_eq!(p_spades.len, Some(181057));
    assert!((p_spades.cov.unwrap() - 3.367707).abs() < 1e-6);
    assert_eq!(p_spades.circ, Some("N"));

    let p_megahit = parse_header("k225_6009 flag=0 multi=3.1400 len=1500", HeaderFormat::Auto);
    assert_eq!(p_megahit.old_name, "k225_6009");
    assert_eq!(p_megahit.len, Some(1500));
    assert!((p_megahit.cov.unwrap() - 3.14).abs() < 1e-6);

    let Ok(py_env) = std::env::var("DANASEQ_NORMALIZE_PY") else {
        return;
    };
    let py_script = Path::new(&py_env);
    if !py_script.exists() {
        return;
    }

    let dir = make_tmp_dir("norm_parity");

    // 1. metaMDBG parity + GFA remapping parity against normalize_assembly.py.
    let mdbg_in = dir.join("mdbg.fa");
    let s_long = "ACGT".repeat(600); // 2400 bp
    let s_mid1 = "TGCA".repeat(300); // 1200 bp (tie on length!)
    let s_mid2 = "GGCC".repeat(300); // 1200 bp
    let s_short = "AAAA".repeat(100); // 400 bp (dropped by min_len=1000)
    fs::write(
        &mdbg_in,
        format!(
            ">ctg_z length=1200 circular=no coverage=11.25\n{s_mid1}\n\
             >ctg_short length=400 circular=no coverage=5.0\n{s_short}\n\
             >ctg_a length=1200 circular=yes coverage=23.456\n{s_mid2}\n\
             >ctg_big length=2400 circular=yes coverage=99.1\n{s_long}\n"
        ),
    )
    .unwrap();
    let gfa_in = dir.join("in.gfa");
    fs::write(
        &gfa_in,
        "H\tVN:Z:1.0\n\
         S\tctg_big\tACGT\n\
         S\tctg_a\tGGCC\n\
         S\tctg_z\tTGCA\n\
         L\tctg_big\t+\tctg_a\t-\t0M\n\
         P\tp1\tctg_big+,ctg_z-\t*\n",
    )
    .unwrap();

    let py_fa = dir.join("py.fa");
    let py_info = dir.join("py.info");
    let py_map = dir.join("py.map");
    let py_gfa = dir.join("py.gfa");
    let st = Command::new("python3")
        .args([
            py_script.to_str().unwrap(),
            "--input",
            mdbg_in.to_str().unwrap(),
            "--output",
            py_fa.to_str().unwrap(),
            "--output-info",
            py_info.to_str().unwrap(),
            "--output-map",
            py_map.to_str().unwrap(),
            "--header-format",
            "metamdbg",
            "--gfa-in",
            gfa_in.to_str().unwrap(),
            "--gfa-out",
            py_gfa.to_str().unwrap(),
            "--min-len",
            "1000",
            "--wrap",
            "80",
        ])
        .status()
        .unwrap();
    assert!(st.success());

    let rs_fa = dir.join("rs.fa");
    let rs_info = dir.join("rs.info");
    let rs_map = dir.join("rs.map");
    let rs_gfa = dir.join("rs.gfa");
    run_normalize_asm(&NormalizeAsmArgs {
        input: mdbg_in.to_string_lossy().into(),
        output: rs_fa.to_string_lossy().into(),
        output_info: rs_info.to_string_lossy().into(),
        output_map: rs_map.to_string_lossy().into(),
        header_format: HeaderFormat::MetaMdbg,
        gfa_in: Some(gfa_in.to_string_lossy().into()),
        gfa_out: Some(rs_gfa.to_string_lossy().into()),
        min_len: 1000,
        wrap: 80,
        quiet: true,
        ..NormalizeAsmArgs::default()
    })
    .unwrap();

    assert_eq!(fs::read(&py_fa).unwrap(), fs::read(&rs_fa).unwrap());
    assert_eq!(fs::read(&py_info).unwrap(), fs::read(&rs_info).unwrap());
    assert_eq!(fs::read(&py_map).unwrap(), fs::read(&rs_map).unwrap());
    assert_eq!(fs::read(&py_gfa).unwrap(), fs::read(&rs_gfa).unwrap());

    // 2. Flye + --source-info parity against normalize_assembly.py.
    let flye_in = dir.join("flye.fa");
    fs::write(
        &flye_in,
        format!(">contig_9\n{s_mid1}\n>contig_2\n{s_long}\n"),
    )
    .unwrap();
    let src_info = dir.join("flye_info.txt");
    fs::write(
        &src_info,
        "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n\
         contig_2\t2400\t55\tY\tN\t1\t*\t2\n\
         contig_9\t1200\t12\tN\tN\t1\t*\t9\n",
    )
    .unwrap();
    let py_f_fa = dir.join("py_f.fa");
    let py_f_info = dir.join("py_f.info");
    let py_f_map = dir.join("py_f.map");
    let st2 = Command::new("python3")
        .args([
            py_script.to_str().unwrap(),
            "--input",
            flye_in.to_str().unwrap(),
            "--output",
            py_f_fa.to_str().unwrap(),
            "--output-info",
            py_f_info.to_str().unwrap(),
            "--output-map",
            py_f_map.to_str().unwrap(),
            "--header-format",
            "flye",
            "--source-info",
            src_info.to_str().unwrap(),
            "--min-len",
            "1000",
            "--wrap",
            "80",
        ])
        .status()
        .unwrap();
    assert!(st2.success());

    let rs_f_fa = dir.join("rs_f.fa");
    let rs_f_info = dir.join("rs_f.info");
    let rs_f_map = dir.join("rs_f.map");
    run_normalize_asm(&NormalizeAsmArgs {
        input: flye_in.to_string_lossy().into(),
        output: rs_f_fa.to_string_lossy().into(),
        output_info: rs_f_info.to_string_lossy().into(),
        output_map: rs_f_map.to_string_lossy().into(),
        header_format: HeaderFormat::Flye,
        source_info: Some(src_info.to_string_lossy().into()),
        min_len: 1000,
        wrap: 80,
        quiet: true,
        ..NormalizeAsmArgs::default()
    })
    .unwrap();

    assert_eq!(fs::read(&py_f_fa).unwrap(), fs::read(&rs_f_fa).unwrap());
    assert_eq!(fs::read(&py_f_info).unwrap(), fs::read(&rs_f_info).unwrap());
    assert_eq!(fs::read(&py_f_map).unwrap(), fs::read(&rs_f_map).unwrap());

    // 3. myloasm parity against normalize_assembly.py.
    let mylo_in = dir.join("mylo.fa");
    fs::write(
        &mylo_in,
        format!(
            ">u1_len-2400_circular-yes_depth-30.5-20.0_duplicated-no\n{s_long}\n\
             >u2_len-1200_circular-possibly_duplicated-no mult=7.25\n{s_mid1}\n"
        ),
    )
    .unwrap();
    let py_m_fa = dir.join("py_m.fa");
    let py_m_info = dir.join("py_m.info");
    let py_m_map = dir.join("py_m.map");
    let st3 = Command::new("python3")
        .args([
            py_script.to_str().unwrap(),
            "--input",
            mylo_in.to_str().unwrap(),
            "--output",
            py_m_fa.to_str().unwrap(),
            "--output-info",
            py_m_info.to_str().unwrap(),
            "--output-map",
            py_m_map.to_str().unwrap(),
            "--header-format",
            "myloasm",
            "--min-len",
            "1000",
            "--wrap",
            "80",
        ])
        .status()
        .unwrap();
    assert!(st3.success());

    let rs_m_fa = dir.join("rs_m.fa");
    let rs_m_info = dir.join("rs_m.info");
    let rs_m_map = dir.join("rs_m.map");
    run_normalize_asm(&NormalizeAsmArgs {
        input: mylo_in.to_string_lossy().into(),
        output: rs_m_fa.to_string_lossy().into(),
        output_info: rs_m_info.to_string_lossy().into(),
        output_map: rs_m_map.to_string_lossy().into(),
        header_format: HeaderFormat::Myloasm,
        min_len: 1000,
        wrap: 80,
        quiet: true,
        ..NormalizeAsmArgs::default()
    })
    .unwrap();

    assert_eq!(fs::read(&py_m_fa).unwrap(), fs::read(&rs_m_fa).unwrap());
    assert_eq!(fs::read(&py_m_info).unwrap(), fs::read(&rs_m_info).unwrap());
    assert_eq!(fs::read(&py_m_map).unwrap(), fs::read(&rs_m_map).unwrap());

    // 4. Missing GFA stub + gzipped metaSPAdes/MEGAHIT normalization.
    let mix_gz = dir.join("mix.fa.gz");
    {
        let mut w = GzWriter::create(&mix_gz, 6).unwrap();
        writeln!(w, ">NODE_1_length_2400_cov_12.345\n{s_long}").unwrap();
        writeln!(w, ">k225_99 flag=1 multi=5.6789 len=1200\n{s_mid1}").unwrap();
        w.finish().unwrap();
    }
    let stub_gfa = dir.join("stub.gfa");
    let mix_fa = dir.join("mix_out.fa");
    let mix_info = dir.join("mix_info.tsv");
    let mix_map = dir.join("mix_map.tsv");
    run_normalize_asm(&NormalizeAsmArgs {
        input: mix_gz.to_string_lossy().into(),
        output: mix_fa.to_string_lossy().into(),
        output_info: mix_info.to_string_lossy().into(),
        output_map: mix_map.to_string_lossy().into(),
        header_format: HeaderFormat::Auto,
        gfa_in: Some(dir.join("does_not_exist.gfa").to_string_lossy().into()),
        gfa_out: Some(stub_gfa.to_string_lossy().into()),
        min_len: 1000,
        wrap: 80,
        quiet: true,
        ..NormalizeAsmArgs::default()
    })
    .unwrap();
    assert_eq!(fs::read_to_string(&stub_gfa).unwrap(), "H\tVN:Z:1.0\n");
    let mix_info_txt = fs::read_to_string(&mix_info).unwrap();
    assert!(mix_info_txt.contains("contig_1\t2400\t12.35\tN"));
    assert!(mix_info_txt.contains("contig_2\t1200\t5.68\tN"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_circular_sliding_and_paired_split2() {
    let dir = make_tmp_dir("circ_paired_split");
    let fa = dir.join("circ.fa");
    fs::write(&fa, ">ring\nABCDEF\n").unwrap();
    let sl = dir.join("circ_out.fa");
    run_sliding(&SlidingArgs {
        files: vec![fa.to_string_lossy().into()],
        out_file: sl.to_string_lossy().into(),
        window: 4,
        step: 3,
        circular: true,
        ..SlidingArgs::default()
    })
    .unwrap();
    let recs = read_all_records(&sl);
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].seq, b"ABCD");
    assert_eq!(recs[1].seq, b"DEFA");

    // Paired split2 (-1 -2 -p 2).
    let r1 = dir.join("s_R1.fq");
    let r2 = dir.join("s_R2.fq");
    {
        let mut f1 = File::create(&r1).unwrap();
        let mut f2 = File::create(&r2).unwrap();
        for i in 0..7 {
            writeln!(f1, "@p{i}/1\nACGT\n+\nIIII").unwrap();
            writeln!(f2, "@p{i}/2\nTGCA\n+\nIIII").unwrap();
        }
    }
    let split_dir = dir.join("pe_split");
    run_split2(&Split2Args {
        read1: Some(r1.to_string_lossy().into()),
        read2: Some(r2.to_string_lossy().into()),
        out_dir: Some(split_dir.to_string_lossy().into()),
        by_part: Some(2),
        ..Split2Args::default()
    })
    .unwrap();
    let a1 = read_all_records(&split_dir.join("s_R1.part_001.fq"));
    let a2 = read_all_records(&split_dir.join("s_R2.part_001.fq"));
    let b1 = read_all_records(&split_dir.join("s_R1.part_002.fq"));
    let b2 = read_all_records(&split_dir.join("s_R2.part_002.fq"));
    assert_eq!(a1.len(), 4);
    assert_eq!(a2.len(), 4);
    assert_eq!(b1.len(), 3);
    assert_eq!(b2.len(), 3);
    for (x, y) in a1.iter().zip(a2.iter()).chain(b1.iter().zip(b2.iter())) {
        assert_eq!(&x.id()[..x.id().len() - 2], &y.id()[..y.id().len() - 2]);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_binary_dispatch_and_stdin() {
    let bin = env!("CARGO_BIN_EXE_seqkit-rs");
    let out = Command::new(bin).arg("--version").output().unwrap();
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("seqkit-rs 0.1.0"));

    // Pipe FASTA through `seq -r -p -w 0` via stdin.
    let mut child = Command::new(bin)
        .args(["seq", "-rp", "-w", "0"])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(b">x\nAACGTT\n")
        .unwrap();
    let res = child.wait_with_output().unwrap();
    assert!(res.status.success());
    assert_eq!(String::from_utf8_lossy(&res.stdout), ">x\nAACGTT\n");
}

#[test]
fn test_truncated_gzip_returns_error() {
    let dir = make_tmp_dir("trunc_gz");
    let valid_gz = dir.join("valid.fa.gz");
    {
        let mut w = GzWriter::create(&valid_gz, 6).unwrap();
        for i in 0..50 {
            writeln!(w, ">contig_{i}\n{}", "ACGTACGTAC".repeat(40)).unwrap();
        }
        w.finish().unwrap();
    }

    let bytes = fs::read(&valid_gz).unwrap();
    let trunc_trailer = dir.join("trunc_trailer.fa.gz");
    fs::write(&trunc_trailer, &bytes[..bytes.len() - 4]).unwrap();

    let trunc_mid = dir.join("trunc_mid.fa.gz");
    fs::write(&trunc_mid, &bytes[..(bytes.len() * 7 / 10)]).unwrap();

    for path in [&trunc_trailer, &trunc_mid] {
        let mut gr = GzReader::open(path).unwrap();
        let mut buf = Vec::new();
        let err = gr
            .read_to_end(&mut buf)
            .expect_err("truncated .gz must fail with UnexpectedEof");
        assert_eq!(err.kind(), ErrorKind::UnexpectedEof);

        let bin = env!("CARGO_BIN_EXE_seqkit-rs");
        let out = Command::new(bin)
            .args(["stats", path.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(
            !out.status.success(),
            "seqkit-rs stats must exit non-zero on truncated gzip {}",
            path.display()
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_auto_detect_on_stdin() {
    let dir = make_tmp_dir("stdin_gz");
    let bin = env!("CARGO_BIN_EXE_seqkit-rs");

    // 1. Single-member gzipped FASTA piped to `stats -` and `seq -rp -w 0`.
    let gz1_path = dir.join("part1.fa.gz");
    {
        let mut w = GzWriter::create(&gz1_path, 6).unwrap();
        writeln!(w, ">c1\nAACGTT\n>c2\nGGGGCCCC\n>c3\nACGTACGTAC").unwrap();
        w.finish().unwrap();
    }
    let gz1_bytes = fs::read(&gz1_path).unwrap();
    assert_eq!(&gz1_bytes[..2], &[0x1f, 0x8b]);

    let mut child = Command::new(bin)
        .args(["stats", "-T", "-"])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.as_mut().unwrap().write_all(&gz1_bytes).unwrap();
    let res = child.wait_with_output().unwrap();
    assert!(
        res.status.success(),
        "stats on gzipped stdin failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let stdout = String::from_utf8_lossy(&res.stdout);
    let data_line = stdout.lines().nth(1).expect("stats data row");
    let cols: Vec<&str> = data_line.split('\t').collect();
    assert_eq!(cols[1], "FASTA");
    assert_eq!(cols[3], "3"); // num_seqs
    assert_eq!(cols[4], "24"); // sum_len = 6 + 8 + 10

    let mut child_seq = Command::new(bin)
        .args(["seq", "-rp", "-w", "0"])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child_seq
        .stdin
        .as_mut()
        .unwrap()
        .write_all(&gz1_bytes)
        .unwrap();
    let res_seq = child_seq.wait_with_output().unwrap();
    assert!(
        res_seq.status.success(),
        "seq on gzipped stdin failed: {}",
        String::from_utf8_lossy(&res_seq.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&res_seq.stdout),
        ">c1\nAACGTT\n>c2\nGGGGCCCC\n>c3\nGTACGTACGT\n"
    );

    // 2. Multi-member concatenated gzipped FASTQ piped to `stats -T -`.
    let gz_fq1 = dir.join("m1.fq.gz");
    let gz_fq2 = dir.join("m2.fq.gz");
    {
        let mut w = GzWriter::create(&gz_fq1, 4).unwrap();
        writeln!(w, "@r1\nACGTACGT\n+\nIIIIIIII").unwrap();
        w.finish().unwrap();
    }
    {
        let mut w = GzWriter::create(&gz_fq2, 4).unwrap();
        writeln!(w, "@r2\nTGCATGCA\n+\nIIIIIIII").unwrap();
        w.finish().unwrap();
    }
    let mut multi_gz = fs::read(&gz_fq1).unwrap();
    multi_gz.extend_from_slice(&fs::read(&gz_fq2).unwrap());

    let mut child_multi = Command::new(bin)
        .args(["stats", "-T", "-"])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child_multi
        .stdin
        .as_mut()
        .unwrap()
        .write_all(&multi_gz)
        .unwrap();
    let res_multi = child_multi.wait_with_output().unwrap();
    assert!(
        res_multi.status.success(),
        "stats on multi-member gzip stdin failed: {}",
        String::from_utf8_lossy(&res_multi.stderr)
    );
    let multi_out = String::from_utf8_lossy(&res_multi.stdout);
    let multi_cols: Vec<&str> = multi_out.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(multi_cols[1], "FASTQ");
    assert_eq!(multi_cols[3], "2");
    assert_eq!(multi_cols[4], "16");

    // 3. Truncated gzip piped to stdin must exit non-zero.
    let trunc_bytes = &gz1_bytes[..gz1_bytes.len() - 4];
    let mut child_trunc = Command::new(bin)
        .args(["stats", "-T", "-"])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child_trunc
        .stdin
        .as_mut()
        .unwrap()
        .write_all(trunc_bytes)
        .unwrap();
    let res_trunc = child_trunc.wait_with_output().unwrap();
    assert!(
        !res_trunc.status.success(),
        "truncated gzipped stdin must exit non-zero"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_split2_paired_matching_basenames_distinct_outputs() {
    let dir = make_tmp_dir("split2_matching_basenames");
    let left_dir = dir.join("left");
    let right_dir = dir.join("right");
    fs::create_dir_all(&left_dir).unwrap();
    fs::create_dir_all(&right_dir).unwrap();

    // Unequal-length mates with identical basenames: plain, gzip, and mixed + -e .gz.
    let left_plain = left_dir.join("reads.fq");
    let right_plain = right_dir.join("reads.fq");
    fs::write(&left_plain, "@r1/1\nACG\n+\n!!!\n").unwrap();
    fs::write(&right_plain, "@r1/2\nT\n+\nI\n").unwrap();

    let left_gz = left_dir.join("reads.fq.gz");
    let right_gz = right_dir.join("reads.fq.gz");
    {
        let mut w = GzWriter::create(&left_gz, 4).unwrap();
        w.write_all(b"@r1/1\nACG\n+\n!!!\n").unwrap();
        w.finish().unwrap();
    }
    {
        let mut w = GzWriter::create(&right_gz, 4).unwrap();
        w.write_all(b"@r1/2\nT\n+\nI\n").unwrap();
        w.finish().unwrap();
    }

    let cases: Vec<(&str, &std::path::Path, &std::path::Path, Option<&str>, &str, &str)> = vec![
        (
            "plain",
            &left_plain,
            &right_plain,
            None,
            "reads_1.part_001.fq",
            "reads_2.part_001.fq",
        ),
        (
            "gz",
            &left_gz,
            &right_gz,
            None,
            "reads_1.part_001.fq.gz",
            "reads_2.part_001.fq.gz",
        ),
        (
            "mixed_ext_gz",
            &left_plain,
            &right_gz,
            Some(".gz"),
            "reads_1.part_001.fq.gz",
            "reads_2.part_001.fq.gz",
        ),
    ];

    let modes: [(&str, Option<usize>, Option<usize>, Option<u64>); 3] = [
        ("s", None, Some(1), None),
        ("p", Some(1), None, None),
        ("l", None, None, Some(1)),
    ];

    for (label, r1, r2, ext, exp1, exp2) in cases {
        for (m_label, by_part, by_size, by_length) in modes {
            let out_dir = dir.join(format!("out_{label}_{m_label}"));
            run_split2(&Split2Args {
                read1: Some(r1.to_string_lossy().into()),
                read2: Some(r2.to_string_lossy().into()),
                out_dir: Some(out_dir.to_string_lossy().into()),
                by_part,
                by_size,
                by_length,
                extension: ext.map(str::to_string),
                ..Split2Args::default()
            })
            .unwrap_or_else(|e| panic!("split2 failed for {label}/{m_label}: {e}"));

            let p1 = out_dir.join(exp1);
            let p2 = out_dir.join(exp2);
            assert!(p1.exists(), "missing mate 1 output {}", p1.display());
            assert!(p2.exists(), "missing mate 2 output {}", p2.display());

            let recs1 = read_all_records(&p1);
            let recs2 = read_all_records(&p2);
            assert_eq!(recs1.len(), 1);
            assert_eq!(recs2.len(), 1);
            assert_eq!(recs1[0].header, b"r1/1");
            assert_eq!(recs1[0].seq, b"ACG");
            assert_eq!(recs1[0].qual, b"!!!");
            assert_eq!(recs2[0].header, b"r1/2");
            assert_eq!(recs2[0].seq, b"T");
            assert_eq!(recs2[0].qual, b"I");
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_fastq_excess_and_wrapped_qualities() {
    // Excess quality on a single line (1 bp seq, 2 qual bytes).
    let single_over = b"@r1\nA\n+\nII\n";
    let mut fx = FastxReader::new(&single_over[..]);
    let mut rec = Record::default();
    let err = fx
        .next_record(&mut rec)
        .expect_err("oversized single-line FASTQ quality must fail");
    assert_eq!(err.kind(), ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("length"),
        "expected length diagnostic, got: {err}"
    );

    // Excess quality across wrapped lines (2 bp seq, quality lines of lengths 1 and 2).
    let wrapped_over = b"@r2\nAC\n+\nI\nII\n";
    let mut fx = FastxReader::new(&wrapped_over[..]);
    let err = fx
        .next_record(&mut rec)
        .expect_err("oversized wrapped FASTQ quality must fail");
    assert_eq!(err.kind(), ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("length"),
        "expected length diagnostic, got: {err}"
    );

    // Positive test: wrapped quality lines whose combined length matches sequence length.
    let wrapped_ok = b"@r3\nAC\nGT\n+\nI\nJKL\n";
    let mut fx = FastxReader::new(&wrapped_ok[..]);
    assert!(fx.next_record(&mut rec).unwrap());
    assert_eq!(rec.header, b"r3");
    assert_eq!(rec.seq, b"ACGT");
    assert_eq!(rec.qual, b"IJKL");
    assert!(!fx.next_record(&mut rec).unwrap());

    // CLI exits non-zero on excess quality.
    let dir = make_tmp_dir("fq_excess_cli");
    let bad_fq = dir.join("bad.fq");
    fs::write(&bad_fq, single_over).unwrap();
    let bin = env!("CARGO_BIN_EXE_seqkit-rs");
    let out = Command::new(bin)
        .args(["seq", bad_fq.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!out.status.success(), "seqkit-rs seq must fail on excess FASTQ quality");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seqkit_path_collision_preserves_inputs() {
    let dir = make_tmp_dir("seqkit_collision");
    let orig = b"@r1\nACGT\n+\nIIII\n";
    let in1 = dir.join("r1.fq");
    let in2 = dir.join("r2.fq");
    fs::write(&in1, orig).unwrap();
    fs::write(&in2, b"@r2\nTGCA\n+\nJJJJ\n").unwrap();

    // Same-path collision in seq.
    let err = run_seq(&SeqArgs {
        files: vec![in1.to_string_lossy().into()],
        out_file: in1.to_string_lossy().into(),
        ..SeqArgs::default()
    })
    .expect_err("same-path input/output must fail");
    assert_eq!(err.kind(), ErrorKind::InvalidInput);
    assert_eq!(fs::read(&in1).unwrap(), orig);

    // Crossed-pair and duplicate-output collisions in paired sample.
    let err = run_sample(&SampleArgs {
        read1: Some(in1.to_string_lossy().into()),
        read2: Some(in2.to_string_lossy().into()),
        out1: Some(in2.to_string_lossy().into()),
        out2: Some(dir.join("o2.fq").to_string_lossy().into()),
        proportion: Some(1.0),
        ..SampleArgs::default()
    })
    .expect_err("crossed-mate collision must fail");
    assert_eq!(err.kind(), ErrorKind::InvalidInput);
    assert_eq!(fs::read(&in1).unwrap(), orig);
    assert_eq!(fs::read(&in2).unwrap(), b"@r2\nTGCA\n+\nJJJJ\n");

    #[cfg(unix)]
    {
        let hard = dir.join("hard.fq");
        fs::hard_link(&in1, &hard).unwrap();
        let err = run_seq(&SeqArgs {
            files: vec![in1.to_string_lossy().into()],
            out_file: hard.to_string_lossy().into(),
            ..SeqArgs::default()
        })
        .expect_err("hard-link collision must fail");
        assert_eq!(err.kind(), ErrorKind::InvalidInput);
        assert_eq!(fs::read(&in1).unwrap(), orig);

        let sym = dir.join("sym.fq");
        std::os::unix::fs::symlink(&in1, &sym).unwrap();
        let err = run_seq(&SeqArgs {
            files: vec![in1.to_string_lossy().into()],
            out_file: sym.to_string_lossy().into(),
            ..SeqArgs::default()
        })
        .expect_err("symlink collision must fail");
        assert_eq!(err.kind(), ErrorKind::InvalidInput);
        assert_eq!(fs::read(&in1).unwrap(), orig);
    }

    let _ = fs::remove_dir_all(&dir);
}
