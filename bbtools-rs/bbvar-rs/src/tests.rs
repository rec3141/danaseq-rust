//! Comprehensive unit and integration tests for `bbvar-rs`.

use std::fs;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::bam_sam::{write_synthetic_bam, CigarOp, SyntheticBamRec};
use crate::bbcms::{run_bbcms, PackedCms};
use crate::callvariants::run_callvariants;
use crate::cli::ParsedArgs;
use crate::fastq::SeqReader;
use crate::pileup::run_pileup;
use crate::zlib::{compress_bgzf, BgzfParallelReader, BgzfSeqReader, GzipReader, GzipWriter};
use crate::{detect_tool_from_argv0, parse_subcommand, Tool};

static TEST_SEQ: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(label: &str) -> PathBuf {
    let id = TEST_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = std::env::temp_dir().join(format!("bbvar_rs_test_{pid}_{label}_{id}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn parse_args(tokens: &[&str]) -> ParsedArgs {
    let owned: Vec<String> = tokens.iter().map(|s| s.to_string()).collect();
    ParsedArgs::parse(&owned).unwrap()
}

/// Deterministic pseudo-random generator (xorshift64*) for reproducible synthetic genomes and reads.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn gen_genome(&mut self, len: usize) -> Vec<u8> {
        const ACGT: [u8; 4] = *b"ACGT";
        (0..len).map(|_| ACGT[(self.next() & 3) as usize]).collect()
    }
}

#[test]
fn test_argv0_and_subcommand_dispatch() {
    assert_eq!(detect_tool_from_argv0("/opt/bin/pileup.sh"), Some(Tool::Pileup));
    assert_eq!(detect_tool_from_argv0("pileup"), Some(Tool::Pileup));
    assert_eq!(
        detect_tool_from_argv0("/usr/local/bin/callvariants.sh"),
        Some(Tool::CallVariants)
    );
    assert_eq!(
        detect_tool_from_argv0("callvariants"),
        Some(Tool::CallVariants)
    );
    assert_eq!(detect_tool_from_argv0("./bbcms.sh"), Some(Tool::Bbcms));
    assert_eq!(detect_tool_from_argv0("bbcms"), Some(Tool::Bbcms));
    assert_eq!(detect_tool_from_argv0("bbvar-rs"), None);

    assert_eq!(parse_subcommand("pileup"), Some(Tool::Pileup));
    assert_eq!(parse_subcommand("pileup.sh"), Some(Tool::Pileup));
    assert_eq!(parse_subcommand("callvariants"), Some(Tool::CallVariants));
    assert_eq!(parse_subcommand("callvariants.sh"), Some(Tool::CallVariants));
    assert_eq!(parse_subcommand("bbcms"), Some(Tool::Bbcms));
    assert_eq!(parse_subcommand("bbcms.sh"), Some(Tool::Bbcms));
    assert_eq!(parse_subcommand("unknown"), None);

    let parsed = parse_args(&["-Xmx256m", "--threads", "4", "in=a.bam", "secondary", "minmapq=12"]);
    assert_eq!(parsed.threads().unwrap(), 4);
    assert_eq!(parsed.mem_bytes(1024).unwrap(), 256 * 1024 * 1024);
    assert!(parsed.get_bool(&["secondary"], false).unwrap());
    assert_eq!(parsed.get_usize(&["minmapq"], 0).unwrap(), 12);
}

#[test]
fn test_bgzf_and_gzip_roundtrip() {
    let dir = temp_dir("zlib");
    let mut payload = Vec::with_capacity(180_000);
    for i in 0..180_000usize {
        payload.push(((i * 31 + 7) & 0xff) as u8);
    }

    // Multi-block BGZF sequential and parallel inflation.
    let bgz_bytes = compress_bgzf(&payload).unwrap();
    let mut seq_r = BgzfSeqReader::new(&bgz_bytes[..]).unwrap();
    let mut seq_out = Vec::new();
    seq_r.read_to_end(&mut seq_out).unwrap();
    assert_eq!(seq_out, payload);

    let bgz_path = dir.join("multi.bgz");
    fs::write(&bgz_path, &bgz_bytes).unwrap();
    let mut par_r = BgzfParallelReader::open(&bgz_path, 2).unwrap();
    let mut par_out = Vec::new();
    par_r.read_to_end(&mut par_out).unwrap();
    assert_eq!(par_out, payload);

    // Gzip streaming roundtrip.
    let gz_path = dir.join("stream.gz");
    {
        let f = fs::File::create(&gz_path).unwrap();
        let mut gw = GzipWriter::new(f, 4).unwrap();
        gw.write_all(&payload).unwrap();
        gw.finish().unwrap();
    }
    let mut gr = GzipReader::new(fs::File::open(&gz_path).unwrap()).unwrap();
    let mut gz_out = Vec::new();
    gr.read_to_end(&mut gz_out).unwrap();
    assert_eq!(gz_out, payload);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_pileup_exact_stats_bam_sam_and_samgz() {
    let dir = temp_dir("pileup_exact");

    // 100 bp contig with 60% GC (60 G/C, 40 A/T).
    let ref_seq = format!("{}{}", "GC".repeat(30), "AT".repeat(20));
    let ref_fa = dir.join("ref.fa");
    fs::write(&ref_fa, format!(">ctg1\n{ref_seq}\n>ctg2\n{}\n", "ACGT".repeat(10))).unwrap();

    // Reads on ctg1 (length 100):
    // - r1 (+): pos 0..50, 50M, all G/C (GC=1.0)
    // - r2 (-): pos 0..50, 50M, all A/T (GC=0.0)
    // - r3 (+): pos 25..75, 25M5D20M (covers 25..75 with delcoverage=t -> 50 bases; with delcoverage=f -> 45 bases)
    // - r4 (secondary, flag 0x100): pos 0..100, skipped when secondary=f
    let seq_gc = "G".repeat(50);
    let seq_at = "A".repeat(50);
    let seq_del = "C".repeat(45);
    let seq_sec = "T".repeat(100);
    let q50 = vec![35u8; 50];
    let q45 = vec![35u8; 45];
    let q100 = vec![35u8; 100];

    let bam_path = dir.join("test.bam");
    write_synthetic_bam(
        &bam_path,
        &[("ctg1", 100), ("ctg2", 40)],
        true,
        &[
            SyntheticBamRec {
                qname: "r1",
                tid: 0,
                pos: 0,
                mapq: 60,
                flag: 0,
                cigar: &[(CigarOp::Match, 50)],
                seq: &seq_gc,
                qual: &q50,
            },
            SyntheticBamRec {
                qname: "r2",
                tid: 0,
                pos: 0,
                mapq: 60,
                flag: 16,
                cigar: &[(CigarOp::Match, 50)],
                seq: &seq_at,
                qual: &q50,
            },
            SyntheticBamRec {
                qname: "r3",
                tid: 0,
                pos: 25,
                mapq: 60,
                flag: 0,
                cigar: &[(CigarOp::Match, 25), (CigarOp::Del, 5), (CigarOp::Match, 20)],
                seq: &seq_del,
                qual: &q45,
            },
            SyntheticBamRec {
                qname: "r4_sec",
                tid: 0,
                pos: 0,
                mapq: 60,
                flag: 256,
                cigar: &[(CigarOp::Match, 100)],
                seq: &seq_sec,
                qual: &q100,
            },
        ],
    )
    .unwrap();

    // Equivalent SAM and SAM.GZ files.
    let sam_text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:ctg1\tLN:100\n\
         @SQ\tSN:ctg2\tLN:40\n\
         r1\t0\tctg1\t1\t60\t50M\t*\t0\t0\t{seq_gc}\t{}\n\
         r2\t16\tctg1\t1\t60\t50M\t*\t0\t0\t{seq_at}\t{}\n\
         r3\t0\tctg1\t26\t60\t25M5D20M\t*\t0\t0\t{seq_del}\t{}\n\
         r4_sec\t256\tctg1\t1\t60\t100M\t*\t0\t0\t{seq_sec}\t{}\n",
        "D".repeat(50),
        "D".repeat(50),
        "D".repeat(45),
        "D".repeat(100)
    );
    let sam_path = dir.join("test.sam");
    fs::write(&sam_path, &sam_text).unwrap();

    let sam_gz_path = dir.join("test.sam.gz");
    {
        let mut gw = GzipWriter::new(fs::File::create(&sam_gz_path).unwrap(), 4).unwrap();
        gw.write_all(sam_text.as_bytes()).unwrap();
        gw.finish().unwrap();
    }

    let out_bam = dir.join("cov_bam.txt");
    let hist_bam = dir.join("hist_bam.txt");
    let rpkm_bam = dir.join("rpkm_bam.txt");
    let bin_bam = dir.join("bin_bam.txt");
    let out_sam = dir.join("cov_sam.txt");
    let out_samgz = dir.join("cov_samgz.txt");

    run_pileup(&parse_args(&[
        &format!("in={}", bam_path.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("out={}", out_bam.display()),
        &format!("hist={}", hist_bam.display()),
        &format!("rpkm={}", rpkm_bam.display()),
        &format!("bincov={}", bin_bam.display()),
        "binsize=25",
        "secondary=f",
        "delcoverage=t",
        "quiet=t",
    ]))
    .unwrap();

    run_pileup(&parse_args(&[
        &format!("in={}", sam_path.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("out={}", out_sam.display()),
        "secondary=f",
        "delcoverage=t",
        "quiet=t",
    ]))
    .unwrap();

    run_pileup(&parse_args(&[
        &format!("in={}", sam_gz_path.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("out={}", out_samgz.display()),
        "secondary=f",
        "delcoverage=t",
        "quiet=t",
    ]))
    .unwrap();

    let cov_bam_txt = fs::read_to_string(&out_bam).unwrap();
    let cov_sam_txt = fs::read_to_string(&out_sam).unwrap();
    let cov_samgz_txt = fs::read_to_string(&out_samgz).unwrap();
    assert_eq!(cov_bam_txt, cov_sam_txt);
    assert_eq!(cov_bam_txt, cov_samgz_txt);

    // Exact expected depth profile on ctg1 (delcoverage=t):
    // [0..25): depth 2 (25 bases)
    // [25..50): depth 3 (25 bases)
    // [50..75): depth 1 (25 bases)
    // [75..100): depth 0 (25 bases)
    // sum = 50 + 75 + 25 = 150 -> Avg_fold = 1.5000
    // Covered_bases = 75 -> Covered_percent = 75.0000
    // Plus_reads = 2, Minus_reads = 1
    // Read_GC = (50 + 0 + 45) / (50 + 50 + 45) = 95 / 145 = 0.6552
    // Sorted depths: 25x0, 25x1, 25x2, 25x3 -> 50th (1-based) element = 1 -> Median_fold = 1
    // Variance = (25*(2.25 + 0.25 + 0.25 + 2.25)) / 100 = 1.25 -> Std_Dev = 1.1180 -> 1.12
    let lines: Vec<&str> = cov_bam_txt.lines().collect();
    assert_eq!(
        lines[0],
        "#ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\tPlus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev"
    );
    let cols: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(cols[0], "ctg1");
    assert_eq!(cols[1], "1.5000");
    assert_eq!(cols[2], "100");
    assert_eq!(cols[3], "0.6000");
    assert_eq!(cols[4], "75.0000");
    assert_eq!(cols[5], "75");
    assert_eq!(cols[6], "2");
    assert_eq!(cols[7], "1");
    assert_eq!(cols[8], "0.6552");
    assert_eq!(cols[9], "1");
    assert_eq!(cols[10], "1.12");

    // Check ctg2 has 0 coverage and 0.5000 Ref_GC.
    let cols2: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(cols2[0], "ctg2");
    assert_eq!(cols2[1], "0.0000");
    assert_eq!(cols2[3], "0.5000");

    // Check histogram (ctg1: 25@0, 25@1, 25@2, 25@3; ctg2: 40@0 => 65@0).
    let hist_txt = fs::read_to_string(&hist_bam).unwrap();
    assert!(hist_txt.contains("0\t65\n"));
    assert!(hist_txt.contains("1\t25\n"));
    assert!(hist_txt.contains("2\t25\n"));
    assert!(hist_txt.contains("3\t25\n"));

    // Check bincov bins of 25bp on ctg1 -> 2.00, 3.00, 1.00, 0.00.
    let bin_txt = fs::read_to_string(&bin_bam).unwrap();
    assert!(bin_txt.contains("ctg1\t2.00\t25\t0\n"));
    assert!(bin_txt.contains("ctg1\t3.00\t50\t25\n"));
    assert!(bin_txt.contains("ctg1\t1.00\t75\t50\n"));
    assert!(bin_txt.contains("ctg1\t0.00\t100\t75\n"));

    // Check rpkm output exists and has exact read count.
    let rpkm_txt = fs::read_to_string(&rpkm_bam).unwrap();
    assert!(rpkm_txt.contains("#Mapped\t3\n"));

    // Check delcoverage=f drops the 5 deleted bases from Avg_fold (145 / 100 = 1.4500).
    let out_nodel = dir.join("cov_nodel.txt");
    run_pileup(&parse_args(&[
        &format!("in={}", bam_path.display()),
        &format!("out={}", out_nodel.display()),
        "delcoverage=f",
        "quiet=t",
    ]))
    .unwrap();
    let nodel_txt = fs::read_to_string(&out_nodel).unwrap();
    let nodel_cols: Vec<&str> = nodel_txt.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(nodel_cols[1], "1.4500");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_pileup_unsorted_and_threads_determinism() {
    let dir = temp_dir("pileup_det");
    let seq = "ACGT".repeat(15);
    let q = vec![35u8; 60];
    let bam_unsorted = dir.join("unsorted.bam");
    let mut recs = Vec::new();
    for i in 0..10 {
        recs.push(SyntheticBamRec {
            qname: "r",
            tid: (i % 3) as i32,
            pos: ((i * 7) % 40) as i32,
            mapq: 60,
            flag: if i % 2 == 0 { 0 } else { 16 },
            cigar: &[(CigarOp::Match, 60)],
            seq: &seq,
            qual: &q,
        });
    }
    write_synthetic_bam(
        &bam_unsorted,
        &[("c0", 120), ("c1", 120), ("c2", 120)],
        false,
        &recs,
    )
    .unwrap();

    let out1 = dir.join("out_t1.txt");
    let out2 = dir.join("out_t2.txt");
    run_pileup(&parse_args(&[
        &format!("in={}", bam_unsorted.display()),
        &format!("out={}", out1.display()),
        "threads=1",
        "quiet=t",
    ]))
    .unwrap();
    run_pileup(&parse_args(&[
        &format!("in={}", bam_unsorted.display()),
        &format!("out={}", out2.display()),
        "threads=2",
        "quiet=t",
    ]))
    .unwrap();

    assert_eq!(
        fs::read_to_string(&out1).unwrap(),
        fs::read_to_string(&out2).unwrap()
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_callvariants_planted_snps_3bp_del_2bp_ins() {
    let dir = temp_dir("cv_planted");
    let mut rng = Rng(0xDEAD_BEEF_CAFE_1234);
    let ref_seq = rng.gen_genome(1500);
    let ref_str = String::from_utf8(ref_seq.clone()).unwrap();
    let ref_fa = dir.join("ref.fa");
    fs::write(&ref_fa, format!(">ctg1\n{ref_str}\n")).unwrap();

    // Planted truth variants on ctg1 (0-based coordinates):
    // 1. SNP at 200: flip ref[200] -> alt1
    // 2. SNP at 500: flip ref[500] -> alt2
    // 3. SNP at 800: flip ref[800] -> alt3
    // 4. 3 bp deletion at 1000..1003 (ensure non-repetitive boundary so normalization keeps exact pos)
    // 5. 2 bp insertion "GA" before pos 1250
    let flip = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let snp_positions = [200usize, 500, 800];
    let snp_alts: Vec<u8> = snp_positions.iter().map(|&p| flip(ref_seq[p])).collect();

    // Ensure non-homopolymer anchor for exact coordinate verification.
    let mut ref_mut = ref_seq.clone();
    ref_mut[998..1006].copy_from_slice(b"ACGTTGCA"); // delete 1000..1003 ("GTT"), anchor 999='C'
    ref_mut[1248..1254].copy_from_slice(b"ATCGTA"); // insert "GG" at 1250 (after 'T' at 1249)
    let ref_str = String::from_utf8(ref_mut.clone()).unwrap();
    fs::write(&ref_fa, format!(">ctg1\n{ref_str}\n")).unwrap();

    // Build 16 balanced reads (+ and -) spanning each planted site plus clean background reads.
    let mut owned_seqs: Vec<String> = Vec::new();
    let mut owned_cigars: Vec<Vec<(CigarOp, u32)>> = Vec::new();
    let mut meta: Vec<(i32, u16)> = Vec::new();

    // Background + SNP reads spanning each SNP.
    for (&pos, &alt) in snp_positions.iter().zip(snp_alts.iter()) {
        for r in 0..16 {
            let start = pos - 50 + (r % 10);
            let mut s = ref_mut[start..start + 120].to_vec();
            s[pos - start] = alt;
            owned_seqs.push(String::from_utf8(s).unwrap());
            owned_cigars.push(vec![(CigarOp::Match, 120)]);
            meta.push((start as i32, if r % 2 == 0 { 0 } else { 16 }));
        }
    }

    // 3 bp deletion at 1000..1003 (16 reads, balanced strands).
    for r in 0..16 {
        let start = 950 + (r % 8);
        let left_len = 1000 - start;
        let right_len = 120 - left_len;
        let mut s = Vec::with_capacity(120);
        s.extend_from_slice(&ref_mut[start..1000]);
        s.extend_from_slice(&ref_mut[1003..1003 + right_len]);
        owned_seqs.push(String::from_utf8(s).unwrap());
        owned_cigars.push(vec![
            (CigarOp::Match, left_len as u32),
            (CigarOp::Del, 3),
            (CigarOp::Match, right_len as u32),
        ]);
        meta.push((start as i32, if r % 2 == 0 { 0 } else { 16 }));
    }

    // 2 bp insertion "GG" before 1250 (16 reads, balanced strands).
    for r in 0..16 {
        let start = 1200 + (r % 8);
        let left_len = 1250 - start;
        let right_len = 118 - left_len;
        let mut s = Vec::with_capacity(120);
        s.extend_from_slice(&ref_mut[start..1250]);
        s.extend_from_slice(b"GG");
        s.extend_from_slice(&ref_mut[1250..1250 + right_len]);
        owned_seqs.push(String::from_utf8(s).unwrap());
        owned_cigars.push(vec![
            (CigarOp::Match, left_len as u32),
            (CigarOp::Ins, 2),
            (CigarOp::Match, right_len as u32),
        ]);
        meta.push((start as i32, if r % 2 == 0 { 0 } else { 16 }));
    }

    let q120 = vec![37u8; 120];
    let recs: Vec<SyntheticBamRec<'_>> = (0..owned_seqs.len())
        .map(|i| SyntheticBamRec {
            qname: "read",
            tid: 0,
            pos: meta[i].0,
            mapq: 60,
            flag: meta[i].1,
            cigar: &owned_cigars[i],
            seq: &owned_seqs[i],
            qual: &q120,
        })
        .collect();

    let bam_path = dir.join("planted.bam");
    write_synthetic_bam(&bam_path, &[("ctg1", 1500)], false, &recs).unwrap();

    let vcf_path = dir.join("out.vcf");
    let var_path = dir.join("out.var");
    run_callvariants(&parse_args(&[
        &format!("in={}", bam_path.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("vcf={}", vcf_path.display()),
        &format!("out={}", var_path.display()),
        "minreads=2",
        "minquality=15",
        "minmapq=10",
        "minallelefraction=0.10",
        "minstrandratio=0.05",
        "quiet=t",
    ]))
    .unwrap();

    let vcf_txt = fs::read_to_string(&vcf_path).unwrap();
    assert!(vcf_txt.starts_with("##fileformat=VCFv4.2\n"));
    assert!(vcf_txt.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tplanted\n"));

    let mut pass_calls: Vec<(u32, String, String)> = Vec::new();
    for line in vcf_txt.lines() {
        if line.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        assert_eq!(c.len(), 10);
        assert_eq!(c[8], "GT:DP:AD:AF:SB:MQ:BQ");
        assert_eq!(c[6], "PASS", "expected PASS for planted call: {line}");
        pass_calls.push((c[1].parse().unwrap(), c[3].to_string(), c[4].to_string()));
    }

    assert_eq!(pass_calls.len(), 5, "exact 5 planted calls (100% precision & recall)");
    assert_eq!(
        pass_calls[0],
        (201, String::from(ref_mut[200] as char), String::from(snp_alts[0] as char))
    );
    assert_eq!(
        pass_calls[1],
        (501, String::from(ref_mut[500] as char), String::from(snp_alts[1] as char))
    );
    assert_eq!(
        pass_calls[2],
        (801, String::from(ref_mut[800] as char), String::from(snp_alts[2] as char))
    );
    // 3bp DEL at 0-based 1000..1003 anchored at 0-based 999 (1-based 1000): REF="CGTT", ALT="C".
    assert_eq!(pass_calls[3], (1000, "CGTT".to_string(), "C".to_string()));
    // 2bp INS "GG" before 0-based 1250 anchored at 0-based 1249 (1-based 1250): REF="T", ALT="TGG".
    assert_eq!(pass_calls[4], (1250, "T".to_string(), "TGG".to_string()));

    let var_txt = fs::read_to_string(&var_path).unwrap();
    assert!(var_txt.contains("#fileformat\tVar_1.3\n"));
    let var_data_lines = var_txt.lines().filter(|l| !l.starts_with('#')).count();
    assert_eq!(var_data_lines, 5);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_callvariants_artifact_filtering() {
    let dir = temp_dir("cv_artifacts");
    let mut rng = Rng(0x1122_3344_5566_7788);
    let ref_seq = rng.gen_genome(600);
    let ref_fa = dir.join("ref.fa");
    fs::write(&ref_fa, format!(">ctg1\n{}\n", String::from_utf8(ref_seq.clone()).unwrap())).unwrap();

    let flip = |b: u8| if b == b'A' { b'T' } else { b'A' };

    let mut seqs: Vec<String> = Vec::new();
    let mut quals: Vec<Vec<u8>> = Vec::new();
    let mut flags: Vec<u16> = Vec::new();
    let mut positions: Vec<i32> = Vec::new();

    // 1. True SNP at 100: 10+ and 10- reads, Q35 -> PASS.
    for r in 0..20 {
        let mut s = ref_seq[50..170].to_vec();
        s[50] = flip(ref_seq[100]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(50);
    }

    // 2. Strand-bias artifact at 250: 10+ alt reads (0- alt reads), 10- ref reads -> StrandBias.
    for _ in 0..10 {
        let mut s = ref_seq[200..320].to_vec();
        s[50] = flip(ref_seq[250]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(0); // plus only
        positions.push(200);
    }
    for _ in 0..10 {
        seqs.push(String::from_utf8(ref_seq[200..320].to_vec()).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(16);
        positions.push(200);
    }

    // 3. LowAF artifact at 400: 2 alt reads (1+, 1-) out of 40 total reads (AF = 0.05 < 0.10) -> LowAF.
    for r in 0..40 {
        let mut s = ref_seq[350..470].to_vec();
        if r < 2 {
            s[50] = flip(ref_seq[400]);
        }
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(350);
    }

    // 4. LowQual artifact at 520: 6 alt reads (3+, 3-) with BQ=8 < 15 -> LowQual.
    for r in 0..6 {
        let mut s = ref_seq[470..590].to_vec();
        s[50] = flip(ref_seq[520]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![8u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(470);
    }

    let cigar = [(CigarOp::Match, 120)];
    let recs: Vec<SyntheticBamRec<'_>> = (0..seqs.len())
        .map(|i| SyntheticBamRec {
            qname: "r",
            tid: 0,
            pos: positions[i],
            mapq: 60,
            flag: flags[i],
            cigar: &cigar,
            seq: &seqs[i],
            qual: &quals[i],
        })
        .collect();

    let bam_path = dir.join("artifacts.bam");
    write_synthetic_bam(&bam_path, &[("ctg1", 600)], false, &recs).unwrap();

    let vcf_path = dir.join("out.vcf");
    run_callvariants(&parse_args(&[
        &format!("in={}", bam_path.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("vcf={}", vcf_path.display()),
        "minreads=2",
        "minquality=15",
        "minallelefraction=0.10",
        "minstrandratio=0.05",
        "quiet=t",
    ]))
    .unwrap();

    let vcf = fs::read_to_string(&vcf_path).unwrap();
    let mut filters = std::collections::HashMap::new();
    for line in vcf.lines().filter(|l| !l.starts_with('#')) {
        let cols: Vec<&str> = line.split('\t').collect();
        filters.insert(cols[1].parse::<u32>().unwrap(), cols[6].to_string());
    }
    assert_eq!(filters.get(&101).map(String::as_str), Some("PASS"));
    assert!(filters.get(&251).unwrap().contains("StrandBias"));
    assert!(filters.get(&401).unwrap().contains("LowAF"));
    assert!(filters.get(&521).unwrap().contains("LowQual"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_callvariants_threads_determinism() {
    let dir = temp_dir("cv_det");
    let mut rng = Rng(0x9988_7766_5544_3322);
    let mut fa = String::new();
    let mut contigs = Vec::new();
    let mut ref_seqs = Vec::new();
    for i in 0..8 {
        let g = rng.gen_genome(300);
        fa.push_str(&format!(">c{i}\n{}\n", String::from_utf8(g.clone()).unwrap()));
        contigs.push((format!("c{i}"), 300usize));
        ref_seqs.push(g);
    }
    let ref_fa = dir.join("ref.fa");
    fs::write(&ref_fa, &fa).unwrap();

    let mut seqs = Vec::new();
    let mut tids = Vec::new();
    let mut flags = Vec::new();
    for c in 0..8 {
        for r in 0..10 {
            let mut s = ref_seqs[c][50..170].to_vec();
            s[50] = if s[50] == b'A' { b'G' } else { b'A' };
            seqs.push(String::from_utf8(s).unwrap());
            tids.push(c as i32);
            flags.push(if r % 2 == 0 { 0 } else { 16 });
        }
    }
    let q = vec![35u8; 120];
    let cig = [(CigarOp::Match, 120)];
    let contig_refs: Vec<(&str, usize)> = contigs.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    let recs: Vec<SyntheticBamRec<'_>> = (0..seqs.len())
        .map(|i| SyntheticBamRec {
            qname: "r",
            tid: tids[i],
            pos: 50,
            mapq: 60,
            flag: flags[i],
            cigar: &cig,
            seq: &seqs[i],
            qual: &q,
        })
        .collect();
    let bam = dir.join("multi.bam");
    write_synthetic_bam(&bam, &contig_refs, true, &recs).unwrap();

    let vcf1 = dir.join("t1.vcf");
    let vcf2 = dir.join("t2.vcf");
    run_callvariants(&parse_args(&[
        &format!("in={}", bam.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("vcf={}", vcf1.display()),
        "threads=1",
        "quiet=t",
    ]))
    .unwrap();
    run_callvariants(&parse_args(&[
        &format!("in={}", bam.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("vcf={}", vcf2.display()),
        "threads=2",
        "quiet=t",
    ]))
    .unwrap();

    let t1 = fs::read_to_string(&vcf1).unwrap();
    let t2 = fs::read_to_string(&vcf2).unwrap();
    assert_eq!(t1, t2);
    assert_eq!(t1.lines().filter(|l| !l.starts_with('#')).count(), 8);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcms_packed_4bit_and_singleton_filter() {
    // Verify 4-bit packing (2 counters/byte) and saturation at 15.
    let cms = PackedCms::new(1024 * 1024, 4, 3);
    assert!(cms.memory_bytes() <= 1024 * 1024);
    assert_eq!(cms.total_cells(), cms.memory_bytes() * 2);
    for _ in 0..25 {
        cms.insert(0x1234_5678_9ABC);
    }
    assert_eq!(cms.query(0x1234_5678_9ABC), 15);
    assert_eq!(cms.query(0xFEED_FACE_1111), 0);

    // Filter singleton noise reads while keeping repeated signal reads.
    let dir = temp_dir("bbcms_filter");
    let mut rng = Rng(0xABCD_EF01_2345_6789);
    let mut fq = String::new();
    let signal_read = String::from_utf8(rng.gen_genome(100)).unwrap();
    let q100 = "I".repeat(100);
    for i in 0..20 {
        fq.push_str(&format!("@sig_{i}\n{signal_read}\n+\n{q100}\n"));
    }
    for i in 0..10 {
        let noise = String::from_utf8(rng.gen_genome(100)).unwrap();
        fq.push_str(&format!("@noise_{i}\n{noise}\n+\n{q100}\n"));
    }
    let in_fq = dir.join("in.fq");
    let out_fq = dir.join("kept.fq");
    let outm_fq = dir.join("bad.fq");
    let khist = dir.join("khist.txt");
    fs::write(&in_fq, &fq).unwrap();

    run_bbcms(&parse_args(&[
        &format!("in={}", in_fq.display()),
        &format!("out={}", out_fq.display()),
        &format!("outm={}", outm_fq.display()),
        &format!("khist={}", khist.display()),
        "k=31",
        "mincount=2",
        "hcf=0.4",
        "ecc=f",
        "bits=4",
        "hashes=3",
        "mem=2m",
        "quiet=t",
    ]))
    .unwrap();

    let kept_cnt = count_fq_records(&out_fq);
    let bad_cnt = count_fq_records(&outm_fq);
    assert_eq!(kept_cnt, 20);
    assert_eq!(bad_cnt, 10);
    let kh = fs::read_to_string(&khist).unwrap();
    assert!(kh.starts_with("#Depth\tCount\n"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcms_ecc_reduces_error_rate_over_95_pct() {
    let dir = temp_dir("bbcms_ecc");
    let mut rng = Rng(0xCAFE_BABE_1357_2468);
    let genome = rng.gen_genome(1500);
    const ACGT: [u8; 4] = *b"ACGT";

    // Generate 400 reads of length 120 bp (~32x coverage) with ~1.0% planted single-base errors.
    let mut truth_seqs: Vec<Vec<u8>> = Vec::new();
    let mut fq = String::new();
    let q120 = "I".repeat(120);
    let mut errors_before = 0usize;

    for i in 0..400 {
        let start = (rng.next() as usize) % (genome.len() - 120);
        let truth = genome[start..start + 120].to_vec();
        let mut noisy = truth.clone();
        // Plant 1 error on ~75% of reads (well-distributed across interior and ends).
        if i % 4 != 0 {
            let err_pos = (rng.next() as usize) % 120;
            let orig = noisy[err_pos];
            let alt = ACGT[(rng.next() as usize) % 4];
            noisy[err_pos] = if alt == orig {
                if orig == b'A' { b'C' } else { b'A' }
            } else {
                alt
            };
            errors_before += 1;
        }
        fq.push_str(&format!(
            "@r{i}\n{}\n+\n{q120}\n",
            String::from_utf8(noisy).unwrap()
        ));
        truth_seqs.push(truth);
    }

    let in_fq = dir.join("noisy.fq");
    let out_fq = dir.join("corrected.fq");
    fs::write(&in_fq, &fq).unwrap();

    run_bbcms(&parse_args(&[
        &format!("in={}", in_fq.display()),
        &format!("out={}", out_fq.display()),
        "k=31",
        "mincount=2",
        "hcf=0.4",
        "ecc=t",
        "bits=4",
        "hashes=3",
        "mem=4m",
        "threads=2",
        "quiet=t",
    ]))
    .unwrap();

    let mut rdr = SeqReader::open(out_fq.to_str().unwrap()).unwrap();
    let mut errors_after = 0usize;
    let mut kept = 0usize;
    while let Some(rec) = rdr.next_record().unwrap() {
        let idx: usize = std::str::from_utf8(&rec.header)
            .unwrap()
            .strip_prefix('r')
            .unwrap()
            .parse()
            .unwrap();
        let truth = &truth_seqs[idx];
        for (&a, &b) in rec.seq.iter().zip(truth.iter()) {
            if a != b {
                errors_after += 1;
            }
        }
        kept += 1;
    }

    assert_eq!(kept, 400);
    let reduction = 1.0 - (errors_after as f64 / errors_before as f64);
    assert!(
        reduction > 0.95,
        "expected >95% error reduction, got {:.2}% (before={errors_before}, after={errors_after})",
        reduction * 100.0
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcms_paired_gzip_and_threads_determinism() {
    let dir = temp_dir("bbcms_paired");
    let mut rng = Rng(0x4242_4242_1234_5678);
    let genome = rng.gen_genome(800);
    let q = "I".repeat(100);

    let in1 = dir.join("r1.fq.gz");
    let in2 = dir.join("r2.fq.gz");
    {
        let mut w1 = GzipWriter::new(fs::File::create(&in1).unwrap(), 4).unwrap();
        let mut w2 = GzipWriter::new(fs::File::create(&in2).unwrap(), 4).unwrap();
        for i in 0..80 {
            let s1 = (rng.next() as usize) % (genome.len() - 100);
            let s2 = (rng.next() as usize) % (genome.len() - 100);
            let mut r1 = genome[s1..s1 + 100].to_vec();
            let r2 = genome[s2..s2 + 100].to_vec();
            if i % 5 == 0 {
                r1[50] = if r1[50] == b'A' { b'T' } else { b'A' };
            }
            writeln!(w1, "@p{i}/1\n{}\n+\n{q}", String::from_utf8(r1).unwrap()).unwrap();
            writeln!(w2, "@p{i}/2\n{}\n+\n{q}", String::from_utf8(r2).unwrap()).unwrap();
        }
        // Add 5 noise pairs that fail depth filter.
        for i in 0..5 {
            let n1 = String::from_utf8(rng.gen_genome(100)).unwrap();
            let n2 = String::from_utf8(rng.gen_genome(100)).unwrap();
            writeln!(w1, "@bad{i}/1\n{n1}\n+\n{q}").unwrap();
            writeln!(w2, "@bad{i}/2\n{n2}\n+\n{q}").unwrap();
        }
        w1.finish().unwrap();
        w2.finish().unwrap();
    }

    let out1_t1 = dir.join("o1_t1.fq.gz");
    let out2_t1 = dir.join("o2_t1.fq.gz");
    let outm1_t1 = dir.join("m1_t1.fq");
    let outm2_t1 = dir.join("m2_t1.fq");
    let out1_t2 = dir.join("o1_t2.fq.gz");
    let out2_t2 = dir.join("o2_t2.fq.gz");

    run_bbcms(&parse_args(&[
        &format!("in={}", in1.display()),
        &format!("in2={}", in2.display()),
        &format!("out={}", out1_t1.display()),
        &format!("out2={}", out2_t1.display()),
        &format!("outm={}", outm1_t1.display()),
        &format!("outm2={}", outm2_t1.display()),
        "k=31",
        "mincount=2",
        "hcf=0.4",
        "ecc=t",
        "mem=4m",
        "threads=1",
        "quiet=t",
    ]))
    .unwrap();

    run_bbcms(&parse_args(&[
        &format!("in={}", in1.display()),
        &format!("in2={}", in2.display()),
        &format!("out={}", out1_t2.display()),
        &format!("out2={}", out2_t2.display()),
        "k=31",
        "mincount=2",
        "hcf=0.4",
        "ecc=t",
        "mem=4m",
        "threads=2",
        "quiet=t",
    ]))
    .unwrap();

    assert_eq!(count_fq_records(&out1_t1), 80);
    assert_eq!(count_fq_records(&out2_t1), 80);
    assert_eq!(count_fq_records(&outm1_t1), 5);
    assert_eq!(count_fq_records(&outm2_t1), 5);

    // Deterministic output between threads=1 and threads=2.
    assert_eq!(read_all_seqs(&out1_t1), read_all_seqs(&out1_t2));
    assert_eq!(read_all_seqs(&out2_t1), read_all_seqs(&out2_t2));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbcms_high_contention_threads_determinism() {
    let dir = temp_dir("bbcms_det_contention");
    let mut rng = Rng(0x2468_ace0_1357_9bdf);
    let genome = rng.gen_genome(4_000);
    let flip = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };

    let in_fq = dir.join("reads.fq");
    let mut txt = String::new();
    for i in 0..4_000 {
        let start = (i * 13) % (genome.len() - 120);
        let mut s = genome[start..start + 120].to_vec();
        if i % 5 == 0 {
            s[60] = flip(s[60]);
        }
        let q = "I".repeat(120);
        txt.push_str(&format!("@r{i}\n{}\n+\n{q}\n", String::from_utf8(s).unwrap()));
    }
    fs::write(&in_fq, txt).unwrap();

    let mut outputs: Vec<Vec<u8>> = Vec::new();
    for (idx, thr) in [(0, "threads=1"), (1, "threads=4"), (2, "threads=4")] {
        let out_fq = dir.join(format!("out_{idx}.fq"));
        run_bbcms(&parse_args(&[
            &format!("in={}", in_fq.display()),
            &format!("out={}", out_fq.display()),
            "k=31",
            "bits=4",
            "hashes=3",
            "mem=1m",
            "mincount=2",
            "ecc=t",
            thr,
            "quiet=t",
        ]))
        .unwrap();
        outputs.push(fs::read(&out_fq).unwrap());
    }
    assert_eq!(outputs[0], outputs[1], "bbcms t=1 vs t=4 diverged");
    assert_eq!(outputs[1], outputs[2], "bbcms t=4 repeated runs diverged");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_callvariants_border_edist_and_upstream_defaults() {
    let dir = temp_dir("cv_border_edist");
    let mut rng = Rng(0x7331_cafe_babe_0001);
    let ref_seq = rng.gen_genome(1200);
    let ref_fa = dir.join("ref.fa");
    fs::write(
        &ref_fa,
        format!(">c1\n{}\n", String::from_utf8(ref_seq.clone()).unwrap()),
    )
    .unwrap();

    let flip = |b: u8| if b == b'A' { b'T' } else { b'A' };

    let mut seqs: Vec<String> = Vec::new();
    let mut quals: Vec<Vec<u8>> = Vec::new();
    let mut flags: Vec<u16> = Vec::new();
    let mut positions: Vec<i32> = Vec::new();

    // 1. Terminal-base artefact at 0-based pos 200 (1-based 201): 12 reads ending at pos 200
    // with terminal base alt, plus 10 spanning reference reads. Must be completely eliminated by border=5.
    for r in 0..12 {
        let mut s = ref_seq[81..201].to_vec();
        s[119] = flip(ref_seq[200]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(81);
    }
    for r in 0..10 {
        seqs.push(String::from_utf8(ref_seq[150..270].to_vec()).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(150);
    }

    // 2. Near-end artefact at 0-based pos 500 (1-based 501): alt at edist=7 (past border=5,
    // but below minedist=10 and minedistmax=20) -> must fail with LowEdist, not PASS.
    for r in 0..12 {
        let mut s = ref_seq[493..613].to_vec();
        s[7] = flip(ref_seq[500]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(493);
    }

    // 3. Low max base quality at 0-based pos 750 (1-based 751): all reads have BQ=13
    // (above minquality=12, below minqualitymax=15) -> must fail with LowQual.
    for r in 0..12 {
        let mut s = ref_seq[700..820].to_vec();
        s[50] = flip(ref_seq[750]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![13u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(700);
    }

    // 4. True interior SNP at 0-based pos 950 (1-based 951): 20 interior reads + 4 edge reads
    // whose alt is within border=5 -> PASS with AD=20, DP=20, BBTools-scale QUAL in [20, 68].
    for r in 0..20 {
        let mut s = ref_seq[900..1020].to_vec();
        s[50] = flip(ref_seq[950]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(900);
    }
    for r in 0..4 {
        let mut s = ref_seq[948..1068].to_vec();
        s[2] = flip(ref_seq[950]);
        seqs.push(String::from_utf8(s).unwrap());
        quals.push(vec![35u8; 120]);
        flags.push(if r % 2 == 0 { 0 } else { 16 });
        positions.push(948);
    }

    let cigar = [(CigarOp::Match, 120)];
    let recs: Vec<SyntheticBamRec<'_>> = (0..seqs.len())
        .map(|i| SyntheticBamRec {
            qname: "r",
            tid: 0,
            pos: positions[i],
            mapq: 60,
            flag: flags[i],
            cigar: &cigar,
            seq: &seqs[i],
            qual: &quals[i],
        })
        .collect();
    let bam_path = dir.join("edge.bam");
    write_synthetic_bam(&bam_path, &[("c1", 1200)], false, &recs).unwrap();

    let vcf_path = dir.join("edge.vcf");
    // Run with default filter parameters (no overrides).
    run_callvariants(&parse_args(&[
        &format!("in={}", bam_path.display()),
        &format!("ref={}", ref_fa.display()),
        &format!("vcf={}", vcf_path.display()),
        "quiet=t",
    ]))
    .unwrap();

    let vcf = fs::read_to_string(&vcf_path).unwrap();
    assert!(vcf.contains("##rarity=1.00000\n"));
    let mut rows: std::collections::HashMap<u32, Vec<String>> = std::collections::HashMap::new();
    for line in vcf.lines().filter(|l| !l.starts_with('#')) {
        let cols: Vec<String> = line.split('\t').map(str::to_string).collect();
        rows.insert(cols[1].parse::<u32>().unwrap(), cols);
    }

    assert!(!rows.contains_key(&201), "terminal-base artefact must be trimmed by border=5");
    assert!(
        rows.get(&501).unwrap()[6].contains("LowEdist"),
        "edist=7 variant must fail LowEdist, got {}",
        rows.get(&501).unwrap()[6]
    );
    assert!(
        rows.get(&751).unwrap()[6].contains("LowQual"),
        "bq_max=13 variant must fail LowQual, got {}",
        rows.get(&751).unwrap()[6]
    );

    let true_row = rows.get(&951).expect("true SNP at 951 missing");
    assert_eq!(true_row[6], "PASS");
    let qual_val: f64 = true_row[5].parse().unwrap();
    assert!(
        (20.0..=68.0).contains(&qual_val),
        "expected BBTools-scale QUAL in [20, 68], got {qual_val}"
    );
    assert!(
        true_row[7].contains("DP=20;AD=20;"),
        "expected border=5 to exclude 4 edge reads (DP=20, AD=20), got {}",
        true_row[7]
    );

    let _ = fs::remove_dir_all(&dir);
}

fn count_fq_records(path: &PathBuf) -> usize {
    let mut r = SeqReader::open(path.to_str().unwrap()).unwrap();
    let mut n = 0;
    while r.next_record().unwrap().is_some() {
        n += 1;
    }
    n
}

fn read_all_seqs(path: &PathBuf) -> Vec<Vec<u8>> {
    let mut r = SeqReader::open(path.to_str().unwrap()).unwrap();
    let mut out = Vec::new();
    while let Some(rec) = r.next_record().unwrap() {
        out.push(rec.seq);
    }
    out
}

#[test]
fn test_bgzf_parallel_framing_error_and_crc32_verification() {
    use crate::zlib::{open_bam_stream, write_bgzf_block};
    use std::io::Read;

    let dir = temp_dir("bgzf_framing_crc");

    // Build a valid BGZF SAM stream: 1 header block + 65 single-record blocks + EOF block.
    let mut valid_bgzf = Vec::new();
    let mut expected_plain = Vec::new();
    let hdr = b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n";
    write_bgzf_block(hdr, &mut valid_bgzf).unwrap();
    expected_plain.extend_from_slice(hdr);
    for i in 0..65 {
        let rec = format!("r{i}\t0\tc1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n");
        write_bgzf_block(rec.as_bytes(), &mut valid_bgzf).unwrap();
        expected_plain.extend_from_slice(rec.as_bytes());
    }
    let valid_before_eof_len = valid_bgzf.len();
    write_bgzf_block(&[], &mut valid_bgzf).unwrap();

    // Control: valid stream decodes identically at t=1 and t=4.
    let valid_path = dir.join("valid.sam.bgz");
    fs::write(&valid_path, &valid_bgzf).unwrap();
    for threads in [1usize, 4] {
        let mut r = open_bam_stream(&valid_path, threads).unwrap();
        let mut decoded = Vec::new();
        r.read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, expected_plain, "valid BGZF mismatch at t={threads}");
    }

    // Truncated framing: 65 valid blocks followed by a 9-byte partial BGZF header must fail at t=1 and t=4.
    let mut trunc_bgzf = valid_bgzf[..valid_before_eof_len].to_vec();
    trunc_bgzf.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0]);
    let trunc_path = dir.join("trunc.sam.bgz");
    fs::write(&trunc_path, &trunc_bgzf).unwrap();
    for threads in [1usize, 4] {
        let mut r = open_bam_stream(&trunc_path, threads).unwrap();
        let mut decoded = Vec::new();
        let err = r
            .read_to_end(&mut decoded)
            .expect_err("truncated BGZF header must fail");
        assert_eq!(
            err.kind(),
            std::io::ErrorKind::UnexpectedEof,
            "unexpected error at t={threads}: {err}"
        );
    }

    // CRC32 corruption: flip one byte in the first block's CRC32 trailer (bytes -8..-4 of block 0).
    let mut crc_bad = Vec::new();
    write_bgzf_block(hdr, &mut crc_bad).unwrap();
    let crc_offset = crc_bad.len() - 8;
    crc_bad[crc_offset] ^= 0xff;
    write_bgzf_block(&[], &mut crc_bad).unwrap();
    let crc_path = dir.join("bad_crc.sam.bgz");
    fs::write(&crc_path, &crc_bad).unwrap();
    for threads in [1usize, 4] {
        let mut r = open_bam_stream(&crc_path, threads).unwrap();
        let mut decoded = Vec::new();
        let err = r
            .read_to_end(&mut decoded)
            .expect_err("corrupt BGZF CRC32 must fail");
        assert_eq!(
            err.kind(),
            std::io::ErrorKind::InvalidData,
            "unexpected CRC error at t={threads}: {err}"
        );
        assert!(
            err.to_string().contains("CRC32"),
            "expected CRC32 message at t={threads}, got: {err}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}
