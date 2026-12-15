//! Unit and integration tests for `bbsplit-rs` (`bbsplit`, `seal`, and `bloomfilter`).

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::bbsplit::run_bbsplit;
use crate::bloomfilter::{run_bloomfilter, KmerBloomFilter};
use crate::cli::ParsedArgs;
use crate::io::{open_writer, SeqReader};
use crate::seal::run_seal;
use crate::seq::{revcomp_into, splitmix64};
use crate::{detect_tool_from_argv0, parse_subcommand, Tool};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(label: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = std::env::temp_dir().join(format!("bbsplit_rs_test_{pid}_{id}_{label}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create temp test dir");
    dir
}

fn gen_dna(seed: u64, len: usize) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut out = Vec::with_capacity(len);
    let mut state = seed;
    for _ in 0..len {
        state = splitmix64(state);
        out.push(BASES[(state & 3) as usize]);
    }
    out
}

fn mutate_dna(seq: &[u8], positions: &[usize]) -> Vec<u8> {
    let mut out = seq.to_vec();
    for &p in positions {
        if p < out.len() {
            out[p] = match out[p] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
    }
    out
}

fn write_fasta(path: &Path, records: &[(&str, &[u8])]) {
    let mut w = open_writer(path.to_str().unwrap(), 3).expect("open fasta writer");
    for (name, seq) in records {
        writeln!(w, ">{name}").unwrap();
        w.write_all(seq).unwrap();
        w.write_all(b"\n").unwrap();
    }
    w.flush().unwrap();
}

fn write_fastq(path: &Path, records: &[(String, Vec<u8>)]) {
    let mut w = open_writer(path.to_str().unwrap(), 3).expect("open fastq writer");
    for (name, seq) in records {
        let qual = vec![b'I'; seq.len()];
        writeln!(w, "@{name}").unwrap();
        w.write_all(seq).unwrap();
        w.write_all(b"\n+\n").unwrap();
        w.write_all(&qual).unwrap();
        w.write_all(b"\n").unwrap();
    }
    w.flush().unwrap();
}

fn read_all_headers(path: &Path) -> Vec<String> {
    let mut r = SeqReader::open(path.to_str().unwrap()).expect("open seq reader");
    let mut headers = Vec::new();
    while let Some(rec) = r.next_record().expect("read rec") {
        headers.push(rec.short_name());
    }
    headers
}

fn parse_str_args(args: &[String]) -> ParsedArgs {
    ParsedArgs::parse(args).expect("parse args")
}

#[test]
fn test_argv0_and_subcommand_dispatch() {
    assert_eq!(detect_tool_from_argv0("bbsplit"), Some(Tool::Bbsplit));
    assert_eq!(detect_tool_from_argv0("/usr/bin/bbsplit.sh"), Some(Tool::Bbsplit));
    assert_eq!(detect_tool_from_argv0("seal"), Some(Tool::Seal));
    assert_eq!(detect_tool_from_argv0("/opt/bin/seal.sh"), Some(Tool::Seal));
    assert_eq!(detect_tool_from_argv0("bloomfilter"), Some(Tool::BloomFilter));
    assert_eq!(
        detect_tool_from_argv0("/opt/bin/bloomfilter.sh"),
        Some(Tool::BloomFilter)
    );
    assert_eq!(detect_tool_from_argv0("bbsplit-rs"), None);

    assert_eq!(parse_subcommand("bbsplit"), Some(Tool::Bbsplit));
    assert_eq!(parse_subcommand("bbsplit.sh"), Some(Tool::Bbsplit));
    assert_eq!(parse_subcommand("seal"), Some(Tool::Seal));
    assert_eq!(parse_subcommand("seal.sh"), Some(Tool::Seal));
    assert_eq!(parse_subcommand("bloomfilter"), Some(Tool::BloomFilter));
    assert_eq!(parse_subcommand("bloomfilter.sh"), Some(Tool::BloomFilter));
    assert_eq!(parse_subcommand("in=reads.fq"), None);
}

#[test]
fn test_bbsplit_competitive_multiref_and_refstats_schema() {
    let dir = temp_dir("bbsplit_multiref");
    let g1 = gen_dna(101, 4000);
    let g2 = gen_dna(202, 4000);
    let g3 = gen_dna(303, 4000);
    let unmapped_src = gen_dna(999, 2000);

    let r1_fa = dir.join("refA.fa");
    let r2_fa = dir.join("refB.fa");
    let r3_fa = dir.join("refC.fa");
    write_fasta(&r1_fa, &[("scafA", &g1)]);
    write_fasta(&r2_fa, &[("scafB", &g2)]);
    write_fasta(&r3_fa, &[("scafC", &g3)]);

    let mut reads = Vec::new();
    // 10 reads from refA (including SNPs and reverse complement)
    for i in 0..10 {
        let mut s = g1[i * 200..i * 200 + 120].to_vec();
        if i % 2 == 1 {
            s = mutate_dna(&s, &[15, 60]);
        }
        if i % 3 == 0 {
            let mut rc = Vec::new();
            revcomp_into(&s, &mut rc);
            s = rc;
        }
        reads.push((format!("rA_{i}"), s));
    }
    // 6 reads from refB (including 2 bp deletion on one read)
    for i in 0..6 {
        let mut s = g2[i * 250..i * 250 + 120].to_vec();
        if i == 2 {
            s.drain(50..52);
        }
        reads.push((format!("rB_{i}"), s));
    }
    // 4 reads from refC
    for i in 0..4 {
        reads.push((format!("rC_{i}"), g3[i * 300..i * 300 + 120].to_vec()));
    }
    // 5 unmapped reads
    for i in 0..5 {
        reads.push((
            format!("unmap_{i}"),
            unmapped_src[i * 200..i * 200 + 120].to_vec(),
        ));
    }

    let in_fq = dir.join("reads.fq");
    write_fastq(&in_fq, &reads);

    let refstats = dir.join("refstats.txt");
    let scafstats = dir.join("scafstats.txt");
    let outu = dir.join("unmapped.fq");
    let basename = dir.join("split_%.fq");

    let args = parse_str_args(&[
        format!("ref={},{},{}", r1_fa.display(), r2_fa.display(), r3_fa.display()),
        format!("in={}", in_fq.display()),
        format!("basename={}", basename.display()),
        format!("outu={}", outu.display()),
        format!("refstats={}", refstats.display()),
        format!("scafstats={}", scafstats.display()),
        "t=2".to_string(),
    ]);
    run_bbsplit(&args).expect("run bbsplit");

    assert_eq!(read_all_headers(&dir.join("split_refA.fq")).len(), 10);
    assert_eq!(read_all_headers(&dir.join("split_refB.fq")).len(), 6);
    assert_eq!(read_all_headers(&dir.join("split_refC.fq")).len(), 4);
    assert_eq!(read_all_headers(&outu).len(), 5);

    let rs_text = fs::read_to_string(&refstats).unwrap();
    let lines: Vec<&str> = rs_text.lines().collect();
    assert_eq!(
        lines[0],
        "#name\t%unambiguousReads\tunambiguousMB\t%ambiguousReads\tambiguousMB\tunambiguousReads\tambiguousReads\tassignedReads\tassignedBases"
    );
    assert_eq!(lines.len(), 4);
    assert!(lines[1].starts_with("refA\t40.00000\t"));
    assert!(lines[2].starts_with("refB\t24.00000\t"));
    assert!(lines[3].starts_with("refC\t16.00000\t"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbsplit_ambiguous2_modes() {
    let dir = temp_dir("bbsplit_ambig2");
    let shared = gen_dna(555, 1000);
    let uniq_a = gen_dna(556, 1000);
    let uniq_b = gen_dna(557, 1000);

    let mut seq_a = shared.clone();
    seq_a.extend_from_slice(&uniq_a);
    let mut seq_b = shared.clone();
    seq_b.extend_from_slice(&uniq_b);

    let ref_a = dir.join("A.fa");
    let ref_b = dir.join("B.fa");
    write_fasta(&ref_a, &[("contigA", &seq_a)]);
    write_fasta(&ref_b, &[("contigB", &seq_b)]);

    // 4 shared reads + 2 unique A + 2 unique B
    let mut reads = Vec::new();
    for i in 0..4 {
        reads.push((format!("shared_{i}"), shared[i * 150..i * 150 + 100].to_vec()));
    }
    for i in 0..2 {
        reads.push((format!("onlyA_{i}"), uniq_a[i * 150..i * 150 + 100].to_vec()));
        reads.push((format!("onlyB_{i}"), uniq_b[i * 150..i * 150 + 100].to_vec()));
    }
    let in_fq = dir.join("in.fq");
    write_fastq(&in_fq, &reads);

    // Mode 1: ambiguous2=toss -> shared go to outu
    let args_toss = parse_str_args(&[
        format!("ref={},{}", ref_a.display(), ref_b.display()),
        format!("in={}", in_fq.display()),
        format!("basename={}", dir.join("toss_%.fq").display()),
        format!("outu={}", dir.join("toss_u.fq").display()),
        "ambiguous2=toss".to_string(),
        "t=1".to_string(),
    ]);
    run_bbsplit(&args_toss).unwrap();
    assert_eq!(read_all_headers(&dir.join("toss_A.fq")).len(), 2);
    assert_eq!(read_all_headers(&dir.join("toss_B.fq")).len(), 2);
    assert_eq!(read_all_headers(&dir.join("toss_u.fq")).len(), 4);

    // Mode 2: ambiguous2=best -> shared go to first ref (A)
    let args_best = parse_str_args(&[
        format!("ref={},{}", ref_a.display(), ref_b.display()),
        format!("in={}", in_fq.display()),
        format!("basename={}", dir.join("best_%.fq").display()),
        format!("outu={}", dir.join("best_u.fq").display()),
        "ambiguous2=best".to_string(),
        "t=1".to_string(),
    ]);
    run_bbsplit(&args_best).unwrap();
    assert_eq!(read_all_headers(&dir.join("best_A.fq")).len(), 6);
    assert_eq!(read_all_headers(&dir.join("best_B.fq")).len(), 2);
    assert_eq!(read_all_headers(&dir.join("best_u.fq")).len(), 0);

    // Mode 3: ambiguous2=all -> shared go to BOTH A and B
    let args_all = parse_str_args(&[
        format!("ref={},{}", ref_a.display(), ref_b.display()),
        format!("in={}", in_fq.display()),
        format!("basename={}", dir.join("all_%.fq").display()),
        "ambiguous2=all".to_string(),
        "t=1".to_string(),
    ]);
    run_bbsplit(&args_all).unwrap();
    assert_eq!(read_all_headers(&dir.join("all_A.fq")).len(), 6);
    assert_eq!(read_all_headers(&dir.join("all_B.fq")).len(), 6);

    // Mode 4: ambiguous2=split -> shared go to AMBIGUOUS_A and AMBIGUOUS_B
    let args_split = parse_str_args(&[
        format!("ref={},{}", ref_a.display(), ref_b.display()),
        format!("in={}", in_fq.display()),
        format!("basename={}", dir.join("split_%.fq").display()),
        "ambiguous2=split".to_string(),
        "t=1".to_string(),
    ]);
    run_bbsplit(&args_split).unwrap();
    assert_eq!(read_all_headers(&dir.join("split_A.fq")).len(), 2);
    assert_eq!(read_all_headers(&dir.join("split_B.fq")).len(), 2);
    assert_eq!(read_all_headers(&dir.join("split_AMBIGUOUS_A.fq")).len(), 4);
    assert_eq!(read_all_headers(&dir.join("split_AMBIGUOUS_B.fq")).len(), 4);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbsplit_paired_end_sync_and_gz() {
    let dir = temp_dir("bbsplit_pe_gz");
    let g1 = gen_dna(701, 3000);
    let g2 = gen_dna(702, 3000);
    let noise = gen_dna(703, 3000);

    let ref1 = dir.join("org1.fa.gz");
    let ref2 = dir.join("org2.fa.gz");
    write_fasta(&ref1, &[("c1", &g1)]);
    write_fasta(&ref2, &[("c2", &g2)]);

    let mut r1s = Vec::new();
    let mut r2s = Vec::new();
    // 8 concordant pairs from org1
    for i in 0..8 {
        let s1 = g1[i * 250..i * 250 + 100].to_vec();
        let mut s2 = Vec::new();
        revcomp_into(&g1[i * 250 + 140..i * 250 + 240], &mut s2);
        r1s.push((format!("pair1_{i}"), s1));
        r2s.push((format!("pair1_{i}"), s2));
    }
    // 4 one-mate-mapped pairs (R1 maps to org2, R2 is random noise -> must stay paired in org2!)
    for i in 0..4 {
        let s1 = g2[i * 300..i * 300 + 100].to_vec();
        let s2 = noise[i * 200..i * 200 + 100].to_vec();
        r1s.push((format!("rescue2_{i}"), s1));
        r2s.push((format!("rescue2_{i}"), s2));
    }
    // 3 fully unmapped pairs
    for i in 0..3 {
        let s1 = noise[1000 + i * 200..1000 + i * 200 + 100].to_vec();
        let s2 = noise[1100 + i * 200..1100 + i * 200 + 100].to_vec();
        r1s.push((format!("unmap_{i}"), s1));
        r2s.push((format!("unmap_{i}"), s2));
    }

    let in1 = dir.join("reads_R1.fq.gz");
    let in2 = dir.join("reads_R2.fq.gz");
    write_fastq(&in1, &r1s);
    write_fastq(&in2, &r2s);

    let args = parse_str_args(&[
        format!("ref={},{}", ref1.display(), ref2.display()),
        format!("in={}", in1.display()),
        format!("in2={}", in2.display()),
        format!("basename={}", dir.join("out_%_#.fq.gz").display()),
        format!("outu={}", dir.join("unmap_1.fq.gz").display()),
        format!("outu2={}", dir.join("unmap_2.fq.gz").display()),
        "t=2".to_string(),
    ]);
    run_bbsplit(&args).unwrap();

    for (p1, p2, expected) in [
        ("out_org1_1.fq.gz", "out_org1_2.fq.gz", 8usize),
        ("out_org2_1.fq.gz", "out_org2_2.fq.gz", 4usize),
        ("unmap_1.fq.gz", "unmap_2.fq.gz", 3usize),
    ] {
        let h1 = read_all_headers(&dir.join(p1));
        let h2 = read_all_headers(&dir.join(p2));
        assert_eq!(h1.len(), expected);
        assert_eq!(h1, h2, "paired mate synchronization violated for {p1}/{p2}");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbsplit_named_refs_and_threads_determinism() {
    let dir = temp_dir("bbsplit_det");
    let g1 = gen_dna(801, 5000);
    let g2 = gen_dna(802, 5000);
    let ref1 = dir.join("f1.fa");
    let ref2 = dir.join("f2.fa");
    write_fasta(&ref1, &[("s1", &g1)]);
    write_fasta(&ref2, &[("s2", &g2)]);

    let mut reads = Vec::new();
    for i in 0..200 {
        let src = if i % 2 == 0 { &g1 } else { &g2 };
        let off = (i * 19) % 4800;
        reads.push((format!("rd_{i}"), src[off..off + 100].to_vec()));
    }
    let in_fq = dir.join("reads.fq");
    write_fastq(&in_fq, &reads);

    for t in [1usize, 2usize] {
        let args = parse_str_args(&[
            format!("ref_alpha={}", ref1.display()),
            format!("ref_beta={}", ref2.display()),
            format!("in={}", in_fq.display()),
            format!("basename={}", dir.join(format!("t{t}_%.fq")).display()),
            format!("refstats={}", dir.join(format!("t{t}_rs.txt")).display()),
            format!("t={t}"),
        ]);
        run_bbsplit(&args).unwrap();
    }

    assert_eq!(
        fs::read(dir.join("t1_alpha.fq")).unwrap(),
        fs::read(dir.join("t2_alpha.fq")).unwrap()
    );
    assert_eq!(
        fs::read(dir.join("t1_beta.fq")).unwrap(),
        fs::read(dir.join("t2_beta.fq")).unwrap()
    );
    assert_eq!(
        fs::read(dir.join("t1_rs.txt")).unwrap(),
        fs::read(dir.join("t2_rs.txt")).unwrap()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seal_exact_classification_stats_rpkm() {
    let dir = temp_dir("seal_rpkm");
    let g1 = gen_dna(1001, 2000);
    let g2 = gen_dna(1002, 4000);
    let noise = gen_dna(1003, 2000);

    let ref1 = dir.join("geneA.fa");
    let ref2 = dir.join("geneB.fa");
    write_fasta(&ref1, &[("geneA", &g1)]);
    write_fasta(&ref2, &[("geneB", &g2)]);

    let mut reads = Vec::new();
    // 12 reads (100bp) from geneA
    for i in 0..12 {
        reads.push((format!("a_{i}"), g1[i * 100..i * 100 + 100].to_vec()));
    }
    // 8 reads (100bp) from geneB
    for i in 0..8 {
        reads.push((format!("b_{i}"), g2[i * 200..i * 200 + 100].to_vec()));
    }
    // 5 unmatched reads
    for i in 0..5 {
        reads.push((format!("u_{i}"), noise[i * 150..i * 150 + 100].to_vec()));
    }

    let in_fq = dir.join("reads.fq");
    write_fastq(&in_fq, &reads);

    let stats_p = dir.join("stats.txt");
    let rpkm_p = dir.join("rpkm.txt");
    let outu_p = dir.join("unmatched.fq.gz");
    let pat = dir.join("bin_%.fq.gz");

    let args = parse_str_args(&[
        format!("ref={},{}", ref1.display(), ref2.display()),
        format!("in={}", in_fq.display()),
        format!("stats={}", stats_p.display()),
        format!("rpkm={}", rpkm_p.display()),
        format!("pattern={}", pat.display()),
        format!("outu={}", outu_p.display()),
        "k=31".to_string(),
        "t=2".to_string(),
    ]);
    run_seal(&args).unwrap();

    assert_eq!(read_all_headers(&dir.join("bin_geneA.fq.gz")).len(), 12);
    assert_eq!(read_all_headers(&dir.join("bin_geneB.fq.gz")).len(), 8);
    assert_eq!(read_all_headers(&outu_p).len(), 5);

    let stats_txt = fs::read_to_string(&stats_p).unwrap();
    assert!(stats_txt.contains("#Total\t25\t2500"));
    assert!(stats_txt.contains("#Matched\t20\t80.00000%\t2000"));
    assert!(stats_txt.contains("#Name\tReads\tReadsPct\tBases\tBasesPct"));
    assert!(stats_txt.contains("geneA\t12\t48.00000%\t1200\t48.00000%"));
    assert!(stats_txt.contains("geneB\t8\t32.00000%\t800\t32.00000%"));

    // Verify exact RPKM calculation:
    // geneA: 12 reads, len 2000, mapped 20 -> 12 * 1e9 / (2000 * 20) = 300000.0000
    // geneB: 8 reads, len 4000, mapped 20 -> 8 * 1e9 / (4000 * 20) = 100000.0000
    let rpkm_txt = fs::read_to_string(&rpkm_p).unwrap();
    assert!(rpkm_txt.contains("#Name\tLength\tBases\tCoverage\tReads\tRPKM\tFrags\tFPKM"));
    assert!(rpkm_txt.contains("geneA\t2000\t1200\t0.6000\t12\t300000.0000\t12\t300000.0000"));
    assert!(rpkm_txt.contains("geneB\t4000\t800\t0.2000\t8\t100000.0000\t8\t100000.0000"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seal_hdist1_snp_recovery() {
    let dir = temp_dir("seal_hdist1");
    let g1 = gen_dna(2001, 2000);
    let ref1 = dir.join("target.fa");
    write_fasta(&ref1, &[("target", &g1)]);

    // Place a SNP every 25 bp in a 100 bp read so NO exact 31-mer matches,
    // while every 31-mer has <= 1 SNP if spaced >= 31 bp apart (positions 20 and 65).
    let mut reads = Vec::new();
    for i in 0..10 {
        let base = &g1[i * 150..i * 150 + 90];
        let mut_read = mutate_dna(base, &[25, 60]);
        reads.push((format!("snp_{i}"), mut_read));
    }
    let in_fq = dir.join("snps.fq");
    write_fastq(&in_fq, &reads);

    let out_h0 = dir.join("m_h0.fq");
    let args_h0 = parse_str_args(&[
        format!("ref={}", ref1.display()),
        format!("in={}", in_fq.display()),
        format!("out={}", out_h0.display()),
        "k=31".to_string(),
        "hdist=0".to_string(),
        "t=1".to_string(),
    ]);
    run_seal(&args_h0).unwrap();
    // Window [26..59] is 34 bp => 4 exact 31-mers? Put SNPs at 20, 48, 76 (max gap 27 < 31).
    let mut reads_no_exact = Vec::new();
    for i in 0..10 {
        let base = &g1[i * 150..i * 150 + 95];
        // Spacing between SNPs is 29 bp (<31): zero exact 31-mers, while 31-mers starting at 21..46 have exactly 1 SNP!
        let mut_read = mutate_dna(base, &[20, 50, 80]);
        reads_no_exact.push((format!("snp2_{i}"), mut_read));
    }
    let in_fq2 = dir.join("snps2.fq");
    write_fastq(&in_fq2, &reads_no_exact);

    let out_h0_2 = dir.join("m_h0_2.fq");
    let args_h0_2 = parse_str_args(&[
        format!("ref={}", ref1.display()),
        format!("in={}", in_fq2.display()),
        format!("out={}", out_h0_2.display()),
        "k=31".to_string(),
        "hdist=0".to_string(),
        "t=1".to_string(),
    ]);
    run_seal(&args_h0_2).unwrap();
    assert_eq!(read_all_headers(&out_h0_2).len(), 0);

    let out_h1 = dir.join("m_h1.fq");
    let args_h1 = parse_str_args(&[
        format!("ref={}", ref1.display()),
        format!("in={}", in_fq2.display()),
        format!("out={}", out_h1.display()),
        "k=31".to_string(),
        "hdist=1".to_string(),
        "t=2".to_string(),
    ]);
    run_seal(&args_h1).unwrap();
    assert_eq!(read_all_headers(&out_h1).len(), 10);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seal_ambig_modes_and_threads_determinism() {
    let dir = temp_dir("seal_ambig");
    let shared = gen_dna(3001, 500);
    let ref_fa = dir.join("refs.fa");
    write_fasta(&ref_fa, &[("c1", &shared), ("c2", &shared)]);

    let mut reads = Vec::new();
    for i in 0..100 {
        let off = (i * 3) % 350;
        reads.push((format!("r_{i}"), shared[off..off + 100].to_vec()));
    }
    let in_fq = dir.join("in.fq");
    write_fastq(&in_fq, &reads);

    // toss
    let toss_u = dir.join("toss_u.fq");
    run_seal(&parse_str_args(&[
        format!("ref={}", ref_fa.display()),
        format!("in={}", in_fq.display()),
        format!("outu={}", toss_u.display()),
        "ambig=toss".to_string(),
        "t=1".to_string(),
    ]))
    .unwrap();
    assert_eq!(read_all_headers(&toss_u).len(), 100);

    // all
    let all_stats = dir.join("all_stats.txt");
    run_seal(&parse_str_args(&[
        format!("ref={}", ref_fa.display()),
        format!("in={}", in_fq.display()),
        format!("stats={}", all_stats.display()),
        "ambig=all".to_string(),
        "t=1".to_string(),
    ]))
    .unwrap();
    let all_txt = fs::read_to_string(&all_stats).unwrap();
    assert!(all_txt.contains("c1\t100\t"));
    assert!(all_txt.contains("c2\t100\t"));

    // random determinism across t=1 vs t=2
    for t in [1usize, 2usize] {
        run_seal(&parse_str_args(&[
            format!("ref={}", ref_fa.display()),
            format!("in={}", in_fq.display()),
            format!("stats={}", dir.join(format!("rand_t{t}.txt")).display()),
            "ambig=random".to_string(),
            format!("t={t}"),
        ]))
        .unwrap();
    }
    assert_eq!(
        fs::read(dir.join("rand_t1.txt")).unwrap(),
        fs::read(dir.join("rand_t2.txt")).unwrap()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bloomfilter_fpr_calibration() {
    // 50,000 positive k-mers in 2^21 = 2,097,152 bits (~42 bits/kmer, 3 hashes => theoretical FPR ~0.03%)
    let mut bf = KmerBloomFilter::new(31, 3, 1, 1, true, 42, 1 << 21).unwrap();
    let kmask = (1u64 << 62) - 1;
    let n = 50_000u64;
    for i in 0..n {
        let kmer = splitmix64(i + 1) & kmask;
        bf.insert_kmer(kmer);
    }

    // 100% recall on all inserted k-mers
    for i in 0..n {
        let kmer = splitmix64(i + 1) & kmask;
        assert_eq!(bf.query_count(kmer), 1, "false negative at i={i}");
    }

    // Empirical FPR on 50,000 disjoint negative k-mers must be < 0.2%
    let mut fps = 0u64;
    for i in 0..n {
        let kmer = splitmix64(10_000_000 + i) & kmask;
        if bf.query_count(kmer) > 0 {
            fps += 1;
        }
    }
    let fpr = fps as f64 / n as f64;
    assert!(
        fpr < 0.002,
        "Bloom filter FPR too high: {:.5} ({fps}/{n})",
        fpr
    );
}

#[test]
fn test_bloomfilter_mincount2_singleton_suppression() {
    let dir = temp_dir("bf_mincount2");
    let true_genome = gen_dna(4001, 4000);
    let error_noise = gen_dna(4002, 4000);

    // Build a raw-read reference file where true genomic reads appear 3x and singleton noise reads appear 1x.
    let mut raw_reads = Vec::new();
    for copy in 0..3 {
        for i in 0..20 {
            raw_reads.push((
                format!("true_{copy}_{i}"),
                true_genome[i * 150..i * 150 + 100].to_vec(),
            ));
        }
    }
    for i in 0..20 {
        raw_reads.push((
            format!("singleton_{i}"),
            error_noise[i * 150..i * 150 + 100].to_vec(),
        ));
    }
    let ref_fq = dir.join("raw_ref.fq");
    write_fastq(&ref_fq, &raw_reads);

    // Query with 20 true reads + 20 singleton-only reads
    let mut query_reads = Vec::new();
    for i in 0..20 {
        query_reads.push((
            format!("q_true_{i}"),
            true_genome[i * 150..i * 150 + 100].to_vec(),
        ));
    }
    for i in 0..20 {
        query_reads.push((
            format!("q_err_{i}"),
            error_noise[i * 150..i * 150 + 100].to_vec(),
        ));
    }
    let in_fq = dir.join("query.fq");
    write_fastq(&in_fq, &query_reads);

    let outm = dir.join("matched.fq");
    let outu = dir.join("unmatched.fq");
    let args = parse_str_args(&[
        format!("ref={}", ref_fq.display()),
        format!("in={}", in_fq.display()),
        format!("outm={}", outm.display()),
        format!("outu={}", outu.display()),
        "k=31".to_string(),
        "hashes=3".to_string(),
        "minhits=3".to_string(),
        "mincount=2".to_string(),
        "mem=4m".to_string(),
        "t=2".to_string(),
    ]);
    run_bloomfilter(&args).unwrap();

    let m_hdrs = read_all_headers(&outm);
    let u_hdrs = read_all_headers(&outu);
    assert_eq!(m_hdrs.len(), 20, "expected all 20 true reads to match");
    assert_eq!(u_hdrs.len(), 20, "expected all 20 singleton reads suppressed");
    assert!(m_hdrs.iter().all(|h| h.starts_with("q_true_")));
    assert!(u_hdrs.iter().all(|h| h.starts_with("q_err_")));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bloomfilter_save_load_roundtrip_and_gz_pe() {
    let dir = temp_dir("bf_saveload");
    let host = gen_dna(5001, 6000);
    let clean = gen_dna(5002, 6000);

    let host_fa = dir.join("host.fa.gz");
    write_fasta(&host_fa, &[("host_chr1", &host)]);

    let mut r1s = Vec::new();
    let mut r2s = Vec::new();
    for i in 0..15 {
        r1s.push((format!("host_{i}"), host[i * 300..i * 300 + 120].to_vec()));
        r2s.push((format!("host_{i}"), clean[i * 200..i * 200 + 120].to_vec()));
    }
    for i in 0..25 {
        r1s.push((format!("clean_{i}"), clean[i * 200..i * 200 + 120].to_vec()));
        r2s.push((
            format!("clean_{i}"),
            clean[100 + i * 200..220 + i * 200].to_vec(),
        ));
    }
    let in1 = dir.join("pe_1.fq.gz");
    let in2 = dir.join("pe_2.fq.gz");
    write_fastq(&in1, &r1s);
    write_fastq(&in2, &r2s);

    let bf_file = dir.join("host.bbbf");
    // Step 1: build & save filter
    run_bloomfilter(&parse_str_args(&[
        format!("ref={}", host_fa.display()),
        "--save-filter".to_string(),
        bf_file.to_str().unwrap().to_string(),
        "k=31".to_string(),
        "hashes=3".to_string(),
        "mem=2m".to_string(),
    ]))
    .unwrap();
    assert!(bf_file.exists());

    // Step 2: load filter and classify PE .fq.gz
    let outm1 = dir.join("hit_1.fq.gz");
    let outm2 = dir.join("hit_2.fq.gz");
    let outu1 = dir.join("clean_1.fq.gz");
    let outu2 = dir.join("clean_2.fq.gz");
    run_bloomfilter(&parse_str_args(&[
        "--load-filter".to_string(),
        bf_file.to_str().unwrap().to_string(),
        format!("in={}", in1.display()),
        format!("in2={}", in2.display()),
        format!("outm={}", outm1.display()),
        format!("outm2={}", outm2.display()),
        format!("outu={}", outu1.display()),
        format!("outu2={}", outu2.display()),
        "minhits=3".to_string(),
        "t=2".to_string(),
    ]))
    .unwrap();

    let mh1 = read_all_headers(&outm1);
    let mh2 = read_all_headers(&outm2);
    let uh1 = read_all_headers(&outu1);
    let uh2 = read_all_headers(&outu2);
    assert_eq!(mh1.len(), 15);
    assert_eq!(mh1, mh2);
    assert_eq!(uh1.len(), 25);
    assert_eq!(uh1, uh2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bloomfilter_threads_determinism() {
    let dir = temp_dir("bf_det");
    let host = gen_dna(6001, 5000);
    let clean = gen_dna(6002, 5000);
    let host_fa = dir.join("host.fa");
    write_fasta(&host_fa, &[("h", &host)]);

    let mut reads = Vec::new();
    for i in 0..300 {
        let src = if i % 3 == 0 { &host } else { &clean };
        let off = (i * 13) % 4800;
        reads.push((format!("r_{i}"), src[off..off + 100].to_vec()));
    }
    let in_fq = dir.join("reads.fq");
    write_fastq(&in_fq, &reads);

    for t in [1usize, 2usize] {
        run_bloomfilter(&parse_str_args(&[
            format!("ref={}", host_fa.display()),
            format!("in={}", in_fq.display()),
            format!("outm={}", dir.join(format!("m_t{t}.fq")).display()),
            format!("outu={}", dir.join(format!("u_t{t}.fq")).display()),
            "mem=2m".to_string(),
            format!("t={t}"),
        ]))
        .unwrap();
    }
    assert_eq!(
        fs::read(dir.join("m_t1.fq")).unwrap(),
        fs::read(dir.join("m_t2.fq")).unwrap()
    );
    assert_eq!(
        fs::read(dir.join("u_t1.fq")).unwrap(),
        fs::read(dir.join("u_t2.fq")).unwrap()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbsplit_refstats_tied_ambiguous_and_seal_ambig_reads_column() {
    let dir = temp_dir("ambig_stats");
    let shared = gen_dna(9101, 1500);
    let uniq_a = gen_dna(9102, 1500);
    let uniq_b = gen_dna(9103, 1500);

    let mut seq_a = shared.clone();
    seq_a.extend_from_slice(&uniq_a);
    let ref_a = dir.join("refA.fa");
    let ref_b = dir.join("refB.fa");
    let ref_c = dir.join("refC.fa");
    write_fasta(&ref_a, &[("A1", &seq_a)]);
    write_fasta(&ref_b, &[("B1", &uniq_b)]);
    // refC shares 1500 bp identically with refA and has no unique reads of its own.
    write_fasta(&ref_c, &[("C1", &shared)]);

    let mut reads = Vec::new();
    for i in 0..10 {
        reads.push((format!("s_{i}"), shared[i * 100..i * 100 + 100].to_vec()));
    }
    for i in 0..6 {
        reads.push((format!("a_{i}"), uniq_a[i * 150..i * 150 + 100].to_vec()));
        reads.push((format!("b_{i}"), uniq_b[i * 150..i * 150 + 100].to_vec()));
    }
    let in_fq = dir.join("reads.fq");
    write_fastq(&in_fq, &reads);

    // 1. BBSplit with ambiguous2=best: shared reads assign to refA, but BOTH refA and refC
    // must report ambiguousReads=10 in refstats (so refC appears in refstats even with nzo=t).
    let refstats_p = dir.join("refstats.txt");
    run_bbsplit(&parse_str_args(&[
        format!("ref={},{},{}", ref_a.display(), ref_b.display(), ref_c.display()),
        format!("in={}", in_fq.display()),
        format!("basename={}", dir.join("bs_%.fq").display()),
        format!("refstats={}", refstats_p.display()),
        "ambiguous2=best".to_string(),
        "t=2".to_string(),
    ]))
    .unwrap();

    let rs_txt = fs::read_to_string(&refstats_p).unwrap();
    let mut rs_map: std::collections::HashMap<String, Vec<String>> = std::collections::HashMap::new();
    for line in rs_txt.lines().filter(|l| !l.starts_with('#')) {
        let cols: Vec<String> = line.split('\t').map(str::to_string).collect();
        rs_map.insert(cols[0].clone(), cols);
    }
    let row_a = rs_map.get("refA").expect("refA row missing");
    let row_c = rs_map.get("refC").expect("refC row missing from refstats");
    // Columns: name, %unambig, unambigMB, %ambig, ambigMB, unambigReads, ambigReads, assignedReads, assignedBases
    assert_eq!(row_a[5], "6", "refA unambigReads");
    assert_eq!(row_a[6], "10", "refA ambiguousReads");
    assert_eq!(row_a[7], "16", "refA assignedReads");
    assert_eq!(row_c[5], "0", "refC unambigReads");
    assert_eq!(row_c[6], "10", "refC ambiguousReads");
    assert_eq!(row_c[7], "0", "refC assignedReads");

    // 2. Seal stats/rpkm/refstats must emit the AmbigReads column with exact counts.
    let seal_stats = dir.join("seal_stats.txt");
    let seal_rpkm = dir.join("seal_rpkm.txt");
    let seal_refstats = dir.join("seal_refstats.txt");
    run_seal(&parse_str_args(&[
        format!("ref={},{},{}", ref_a.display(), ref_b.display(), ref_c.display()),
        format!("in={}", in_fq.display()),
        format!("stats={}", seal_stats.display()),
        format!("rpkm={}", seal_rpkm.display()),
        format!("refstats={}", seal_refstats.display()),
        "ambig=first".to_string(),
        "k=31".to_string(),
        "t=2".to_string(),
    ]))
    .unwrap();

    let st_txt = fs::read_to_string(&seal_stats).unwrap();
    assert!(st_txt.contains("#Name\tReads\tReadsPct\tBases\tBasesPct\tAmbigReads\n"));
    let a1_line = st_txt
        .lines()
        .find(|l| l.starts_with("A1\t"))
        .expect("A1 row missing in seal stats");
    let a1_cols: Vec<&str> = a1_line.split('\t').collect();
    assert_eq!(a1_cols.len(), 6);
    assert_eq!(a1_cols[1], "16", "A1 total reads");
    assert_eq!(a1_cols[5], "10", "A1 AmbigReads");

    let rpkm_txt = fs::read_to_string(&seal_rpkm).unwrap();
    assert!(rpkm_txt.contains("#Name\tLength\tBases\tCoverage\tReads\tRPKM\tFrags\tFPKM\tAmbigReads\n"));
    let refst_txt = fs::read_to_string(&seal_refstats).unwrap();
    assert!(refst_txt.contains("#Name\tLength\tScaffolds\tBases\tCoverage\tReads\tRPKM\tFrags\tFPKM\tAmbigReads\n"));

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn test_seal_gzip_write_propagates_dev_full_error() {
    use std::os::unix::fs::symlink;

    if !std::path::Path::new("/dev/full").exists() {
        return;
    }

    let dir = temp_dir("seal_gz_full");
    let ref_fa = dir.join("ref.fa");
    let in_fa = dir.join("in.fa");
    let full_gz = dir.join("full.fa.gz");
    fs::write(&ref_fa, ">r1\nACGTACGTACGTACGTACGTACGTACGTACGTA\n").unwrap();
    fs::write(
        &in_fa,
        ">q1\nACGTACGTACGTACGTACGTACGTACGTACGTA\n>q2\nACGTACGTACGTACGTACGTACGTACGTACGTA\n",
    )
    .unwrap();
    symlink("/dev/full", &full_gz).unwrap();

    let err = run_seal(&parse_str_args(&[
        format!("ref={}", ref_fa.display()),
        format!("in={}", in_fa.display()),
        format!("outm={}", full_gz.display()),
        "k=15".to_string(),
        "t=1".to_string(),
    ]))
    .expect_err("seal writing compressed output to /dev/full must fail");
    assert!(
        err.contains("flush error") || err.contains("gzclose") || err.contains("write error"),
        "unexpected error: {err}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seal_rejects_colliding_pattern_destinations() {
    let dir = temp_dir("seal_pattern_collision");
    let ref_fa = dir.join("ref.fa");
    let in_fa = dir.join("in.fa");
    let pat = dir.join("x%.fa");

    let seq_a = "ACGTACGTACGTACGTACGTACGTACGTACGTA";
    let seq_b = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
    fs::write(&ref_fa, format!(">a:b\n{seq_a}\n>a_b\n{seq_b}\n")).unwrap();
    fs::write(&in_fa, format!(">q1\n{seq_a}\n>q2\n{seq_b}\n")).unwrap();

    let err = run_seal(&parse_str_args(&[
        format!("ref={}", ref_fa.display()),
        format!("in={}", in_fa.display()),
        format!("pattern={}", pat.display()),
        "k=15".to_string(),
        "t=1".to_string(),
    ]))
    .expect_err("seal must reject colliding sanitized pattern destinations");
    assert!(err.contains("collision"), "unexpected error: {err}");
    assert!(
        !dir.join("xa_b.fa").exists(),
        "colliding destination must not be created"
    );

    let _ = fs::remove_dir_all(&dir);
}
