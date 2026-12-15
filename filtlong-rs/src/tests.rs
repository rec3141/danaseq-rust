use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::filter::{run_filter, FilterConfig};
use crate::gzip::{AutoReader, GzWriter, ZStream};
use crate::quality::{
    compute_read_quality, filtlong_composite_score, parse_bp_arg, ScoreWeights,
};
use crate::stats::{compute_stats, StatsConfig};
use crate::validate::{salvage_fastq_gz, validate_inputs, ValidateConfig};
use std::io::Read;

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "filtlong_rs_test_{}_{}_{}",
        tag,
        std::process::id(),
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn write_fq(path: &Path, records: &[(&str, &str, &str)], gzip: bool) {
    if gzip {
        let mut w = GzWriter::create(path, 3).unwrap();
        for (h, s, q) in records {
            w.write_all(format!("@{h}\n{s}\n+\n{q}\n").as_bytes())
                .unwrap();
        }
        w.finish().unwrap();
    } else {
        let mut f = File::create(path).unwrap();
        for (h, s, q) in records {
            f.write_all(format!("@{h}\n{s}\n+\n{q}\n").as_bytes())
                .unwrap();
        }
    }
}

fn read_all_string(path: &Path) -> String {
    let mut r = AutoReader::open(path, false).unwrap();
    let mut buf = String::new();
    r.read_to_string(&mut buf).unwrap();
    buf
}

fn q_str(phred: u8, len: usize) -> String {
    let ch = (phred + 33) as char;
    std::iter::repeat(ch).take(len).collect()
}

fn seq_str(base: char, len: usize) -> String {
    std::iter::repeat(base).take(len).collect()
}

#[test]
fn zstream_abi_size_matches_system_zlib() {
    assert_eq!(std::mem::size_of::<ZStream>(), 112);
}

#[test]
fn exact_phred_error_rate_mean_q_not_arithmetic() {
    // Half Q10 (p_err = 0.1) + half Q30 (p_err = 0.001):
    // Arithmetic mean would be 20.0, whereas exact Phred error-rate mean is
    // -10 * log10((0.1 + 0.001) / 2) = -10 * log10(0.0505) = 12.967086...
    let mut qual = q_str(10, 500);
    qual.push_str(&q_str(30, 500));
    let m = compute_read_quality(qual.as_bytes(), 250);
    let expected_err: f64 = (0.1 + 0.001) / 2.0;
    let expected_q = -10.0 * expected_err.log10();

    assert!((m.mean_err - expected_err).abs() < 1e-9);
    assert!((m.mean_phred_q - expected_q).abs() < 1e-6);
    assert!(
        (m.mean_phred_q - 20.0).abs() > 7.0,
        "must not compute arithmetic Q mean"
    );

    // Worst 250 bp window lies entirely in the Q10 half -> window Q == 10.0.
    assert!((m.min_window_phred_q - 10.0).abs() < 1e-6);
    assert!((m.min_window_acc - 90.0).abs() < 1e-6);
}

#[test]
fn filtlong_composite_score_matches_reference_formula() {
    // Matches verified filtlong 0.3.1 verbose output on 5-read test:
    // r1: L=5000, acc=90.00, min_acc=74.8811, max_acc=99.00 -> len=50.00, mean=62.68, final=55.98
    let min_acc = (1.0 - 10.0_f64.powf(-0.6)) * 100.0;
    let max_acc = 99.0;
    let (ls, ms, ws, fs) =
        filtlong_composite_score(5000, 90.0, 90.0, min_acc, max_acc, ScoreWeights::default());
    assert!((ls - 50.0).abs() < 1e-6);
    assert!((ms - 62.6848).abs() < 0.01);
    assert!((ws - ms).abs() < 1e-6);
    assert!((fs - 55.984).abs() < 0.01);

    // Verify window-quality penalty matches filtlong:
    // length=3771 (ls=42.9939), mean_acc=99.48, win_acc=93.65, ms=96.13 -> final=63.03
    let (ls2, _, _, fs2) = filtlong_composite_score(
        3771,
        99.48,
        93.65,
        96.50,
        99.60,
        ScoreWeights::default(),
    );
    assert!((ls2 - 42.9939).abs() < 0.01);
    assert!((fs2 - 63.03).abs() < 0.05);
}

#[test]
fn target_bases_selects_top_scoring_reads_preserving_order() {
    let dir = temp_dir("target_bases");
    let inp = dir.join("in.fastq.gz");
    let out1 = dir.join("out_t1.fastq.gz");
    let out2 = dir.join("out_t2.fastq.gz");

    // 5 reads in mixed order: r2 (L=4000, Q20) and r4 (L=5000, Q20) are highest scoring,
    // r5 (L=3000, Q18) is next, r1 (L=1500, Q8) and r3 (L=1200, Q9) are lowest.
    let s1 = seq_str('A', 1500);
    let q1 = q_str(8, 1500);
    let s2 = seq_str('C', 4000);
    let q2 = q_str(20, 4000);
    let s3 = seq_str('G', 1200);
    let q3 = q_str(9, 1200);
    let s4 = seq_str('T', 5000);
    let q4 = q_str(20, 5000);
    let s5 = seq_str('A', 3000);
    let q5 = q_str(18, 3000);

    write_fq(
        &inp,
        &[
            ("r1 desc1", &s1, &q1),
            ("r2 desc2", &s2, &q2),
            ("r3 desc3", &s3, &q3),
            ("r4 desc4", &s4, &q4),
            ("r5 desc5", &s5, &q5),
        ],
        true,
    );

    // Budget = 9000 bp -> should pick r4 (5000) + r2 (4000) = 9000 bp, emitted in INPUT order: r2 then r4.
    let mut cfg = FilterConfig::default();
    cfg.inputs = vec![inp.clone()];
    cfg.output = Some(out1.clone());
    cfg.min_length = 1000;
    cfg.min_mean_q = 7.0;
    cfg.target_bases = Some(9000);
    cfg.threads = 1;
    let st1 = run_filter(&cfg).unwrap();
    assert_eq!(st1.kept_reads, 2);
    assert_eq!(st1.kept_bases, 9000);

    let txt1 = read_all_string(&out1);
    let hdrs1: Vec<&str> = txt1.lines().step_by(4).collect();
    assert_eq!(hdrs1, vec!["@r2 desc2", "@r4 desc4"]);

    // Verify 2-thread pipelined execution produces byte-identical selection and order.
    cfg.output = Some(out2.clone());
    cfg.threads = 2;
    let st2 = run_filter(&cfg).unwrap();
    assert_eq!(st2.kept_reads, st1.kept_reads);
    assert_eq!(st2.kept_bases, st1.kept_bases);
    assert_eq!(read_all_string(&out2), txt1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn windowed_low_q_drops_localized_bad_region() {
    let dir = temp_dir("window_q");
    let inp = dir.join("in.fq");
    let out = dir.join("out.fq");

    // r_clean: 3000 bp all Q20 -> mean Q = 20, min 250 bp window Q = 20.
    // r_dip: 1500 bp Q25 + 250 bp Q4 + 1250 bp Q25 -> mean Q ≈ 14.5 (passes Q7!),
    //        but min 250 bp window Q == 4.0 (fails --min-window-q 8.0!).
    let s = seq_str('A', 3000);
    let q_clean = q_str(20, 3000);
    let mut q_dip = q_str(25, 1500);
    q_dip.push_str(&q_str(4, 250));
    q_dip.push_str(&q_str(25, 1250));

    let m_dip = compute_read_quality(q_dip.as_bytes(), 250);
    assert!(m_dip.mean_phred_q > 14.0);
    assert!((m_dip.min_window_phred_q - 4.0).abs() < 1e-6);

    write_fq(&inp, &[("r_clean", &s, &q_clean), ("r_dip", &s, &q_dip)], false);

    let mut cfg = FilterConfig::default();
    cfg.inputs = vec![inp];
    cfg.output = Some(out.clone());
    cfg.min_length = 1000;
    cfg.min_mean_q = 7.0;
    cfg.min_window_q = 8.0;
    cfg.window_size = 250;
    cfg.threads = 2;

    let st = run_filter(&cfg).unwrap();
    assert_eq!(st.kept_reads, 1);
    assert_eq!(st.low_win_q_reads, 1);
    let txt = read_all_string(&out);
    assert!(txt.starts_with("@r_clean\n"));
    assert!(!txt.contains("@r_dip"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn headcrop_tailcrop_and_to_fasta_conversion() {
    let dir = temp_dir("crop_fasta");
    let inp = dir.join("in.fq");
    let out_fa = dir.join("out.fa");

    // r1: 50 bp Q2 head + 1200 bp Q20 core + 50 bp Q2 tail -> after crop(50,50): 1200 bp Q20 (PASS)
    // r2: 80 bp total -> after crop(50,50): 0 bp (DROP)
    let mut s1 = seq_str('T', 50);
    s1.push_str(&seq_str('G', 1200));
    s1.push_str(&seq_str('C', 50));
    let mut q1 = q_str(2, 50);
    q1.push_str(&q_str(20, 1200));
    q1.push_str(&q_str(2, 50));

    let s2 = seq_str('A', 80);
    let q2 = q_str(20, 80);

    write_fq(
        &inp,
        &[
            ("read_one flowcell=FAZ123 ch=4", &s1, &q1),
            ("read_short ch=5", &s2, &q2),
        ],
        false,
    );

    let mut cfg = FilterConfig::default();
    cfg.inputs = vec![inp];
    cfg.output = Some(out_fa.clone());
    cfg.min_length = 1000;
    cfg.min_mean_q = 15.0; // passes ONLY because low-Q ends are cropped before scoring
    cfg.headcrop = 50;
    cfg.tailcrop = 50;
    cfg.to_fasta = true;
    cfg.threads = 2;

    let st = run_filter(&cfg).unwrap();
    assert_eq!(st.kept_reads, 1);
    assert_eq!(st.kept_bases, 1200);

    let fa = read_all_string(&out_fa);
    let lines: Vec<&str> = fa.lines().collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0], ">read_one");
    assert_eq!(lines[1], seq_str('G', 1200));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn validate_detects_truncated_and_corrupt_gzip_and_bad_fastq() {
    let dir = temp_dir("validate_corrupt");
    let valid_gz = dir.join("valid.fastq.gz");
    let trunc_gz = dir.join("trunc.fastq.gz");
    let junk_tail_gz = dir.join("junk_tail.fastq.gz");
    let bitflip_gz = dir.join("bitflip.fastq.gz");
    let bad_qual_fq = dir.join("bad_qual.fq");
    let mismatch_fq = dir.join("mismatch.fq");
    let bad_plus_fq = dir.join("bad_plus.fq");
    let trunc_rec_fq = dir.join("trunc_rec.fq");

    let s = seq_str('A', 2000);
    let q = q_str(20, 2000);
    let recs: Vec<(String, &str, &str)> = (0..20)
        .map(|i| (format!("read_{i}"), s.as_str(), q.as_str()))
        .collect();
    let rec_refs: Vec<(&str, &str, &str)> = recs
        .iter()
        .map(|(h, s, q)| (h.as_str(), *s, *q))
        .collect();
    write_fq(&valid_gz, &rec_refs, true);

    // 1. Valid gzip passes cleanly.
    let v_ok = validate_inputs(&ValidateConfig {
        inputs: vec![valid_gz.clone()],
        threads: 2,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(v_ok.summary.reads, 20);
    assert_eq!(v_ok.summary.bases, 40_000);
    assert_eq!(v_ok.gzip_members, 1);

    // 2. Truncated gzip (missing last 5 bytes of trailer) MUST fail!
    let raw = fs::read(&valid_gz).unwrap();
    fs::write(&trunc_gz, &raw[..raw.len() - 5]).unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![trunc_gz],
        threads: 1,
        ..Default::default()
    })
    .is_err());

    // 3. Valid gzip + trailing non-gzip garbage MUST fail!
    let mut with_junk = raw.clone();
    with_junk.extend_from_slice(b"CORRUPT_TRAILER");
    fs::write(&junk_tail_gz, &with_junk).unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![junk_tail_gz],
        threads: 2,
        ..Default::default()
    })
    .is_err());

    // 4. Bitflip inside compressed payload MUST fail CRC/inflate!
    let mut flipped = raw.clone();
    let mid = flipped.len() / 2;
    flipped[mid] ^= 0xFF;
    fs::write(&bitflip_gz, &flipped).unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![bitflip_gz],
        threads: 1,
        ..Default::default()
    })
    .is_err());

    // 5. Invalid ASCII quality byte (space = 32 < 33) MUST fail!
    fs::write(&bad_qual_fq, "@r1\nACGT\n+\nII I\n").unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![bad_qual_fq],
        threads: 1,
        ..Default::default()
    })
    .is_err());

    // 6. Sequence/quality length mismatch MUST fail!
    fs::write(&mismatch_fq, "@r1\nACGTACGT\n+\nIIII\n").unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![mismatch_fq],
        threads: 1,
        ..Default::default()
    })
    .is_err());

    // 7. Malformed '+' line MUST fail!
    fs::write(&bad_plus_fq, "@r1\nACGT\n-\nIIII\n").unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![bad_plus_fq],
        threads: 1,
        ..Default::default()
    })
    .is_err());

    // 8. Truncated trailing record (3 lines) MUST fail!
    fs::write(&trunc_rec_fq, "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n").unwrap();
    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![trunc_rec_fq],
        threads: 1,
        ..Default::default()
    })
    .is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn multi_member_gzip_validate_and_salvage_recovery() {
    let dir = temp_dir("multi_member");
    let m1 = dir.join("m1.fq.gz");
    let m2 = dir.join("m2.fq.gz");
    let m3 = dir.join("m3.fq.gz");
    let concat_ok = dir.join("concat_ok.fq.gz");
    let concat_dmg = dir.join("concat_dmg.fq.gz");
    let salvaged = dir.join("salvaged.fq.gz");

    let s = seq_str('A', 100);
    let q = q_str(20, 100);
    write_fq(&m1, &[("r1", &s, &q), ("r2", &s, &q)], true);
    write_fq(&m2, &[("r3", &s, &q)], true);
    write_fq(&m3, &[("r4", &s, &q), ("r5", &s, &q)], true);

    let b1 = fs::read(&m1).unwrap();
    let b2 = fs::read(&m2).unwrap();
    let b3 = fs::read(&m3).unwrap();

    // Valid 3-member concatenation validates with 5 reads and 3 gzip members.
    let mut ok_bytes = Vec::new();
    ok_bytes.extend_from_slice(&b1);
    ok_bytes.extend_from_slice(&b2);
    ok_bytes.extend_from_slice(&b3);
    fs::write(&concat_ok, &ok_bytes).unwrap();
    let v = validate_inputs(&ValidateConfig {
        inputs: vec![concat_ok],
        threads: 2,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(v.summary.reads, 5);
    assert_eq!(v.gzip_members, 3);

    // Corrupt middle member m2 -> strict validation fails, salvage recovers m1 + m3 (4 reads)!
    let mut dmg_bytes = Vec::new();
    dmg_bytes.extend_from_slice(&b1);
    dmg_bytes.extend_from_slice(&b2[..b2.len() / 2]); // truncated corrupt middle member
    dmg_bytes.extend_from_slice(&b3);
    fs::write(&concat_dmg, &dmg_bytes).unwrap();

    assert!(validate_inputs(&ValidateConfig {
        inputs: vec![concat_dmg.clone()],
        threads: 2,
        ..Default::default()
    })
    .is_err());

    let (kept_reads, kept_bases) = salvage_fastq_gz(&concat_dmg, &salvaged, 3).unwrap();
    assert_eq!(kept_reads, 4);
    assert_eq!(kept_bases, 400);

    // Salvaged output must strictly validate cleanly.
    let v_salv = validate_inputs(&ValidateConfig {
        inputs: vec![salvaged],
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(v_salv.summary.reads, 4);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn stats_n50_median_q_and_q_fractions_exact() {
    let dir = temp_dir("stats");
    let inp = dir.join("reads.fq");

    // 4 reads:
    //   1000 bp Q8, 2000 bp Q12, 4000 bp Q16, 8000 bp Q22
    // Total bases = 15,000; half = 7,500 -> N50 = 8000, L50 = 1.
    // Median length = (2000 + 4000) / 2 = 3000.
    // Median Q = (12 + 16) / 2 = 14.0.
    // Q10 reads = 3/4 (75%), Q15 reads = 2/4 (50%), Q20 reads = 1/4 (25%).
    let s1 = seq_str('A', 1000);
    let q1 = q_str(8, 1000);
    let s2 = seq_str('C', 2000);
    let q2 = q_str(12, 2000);
    let s3 = seq_str('G', 4000);
    let q3 = q_str(16, 4000);
    let s4 = seq_str('T', 8000);
    let q4 = q_str(22, 8000);

    write_fq(
        &inp,
        &[
            ("r1", &s1, &q1),
            ("r2", &s2, &q2),
            ("r3", &s3, &q3),
            ("r4", &s4, &q4),
        ],
        false,
    );

    let st = compute_stats(&StatsConfig {
        inputs: vec![inp],
        threads: 2,
        ..Default::default()
    })
    .unwrap();

    assert_eq!(st.reads, 4);
    assert_eq!(st.bases, 15_000);
    assert_eq!(st.n50, 8000);
    assert_eq!(st.l50, 1);
    assert!((st.median_length - 3000.0).abs() < 1e-6);
    assert!((st.median_q - 14.0).abs() < 0.02);
    assert!((st.q10_read_pct - 75.0).abs() < 1e-6);
    assert!((st.q15_read_pct - 50.0).abs() < 1e-6);
    assert!((st.q20_read_pct - 25.0).abs() < 1e-6);
    assert_eq!(st.hist_reads[2], 1); // 1k-2k: 1000
    assert_eq!(st.hist_reads[3], 2); // 2k-5k: 2000, 4000
    assert_eq!(st.hist_reads[4], 1); // 5k-10k: 8000

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn dedupe_exclude_ids_and_nano_hq_filtering() {
    let dir = temp_dir("dedupe_ex_hq");
    let inp = dir.join("in.fq");
    let excl = dir.join("exclude.txt");
    let out = dir.join("out.fq");

    let s = seq_str('A', 2000);
    let q20 = q_str(20, 2000); // 1% error -> passes nano-hq
    let q10 = q_str(10, 2000); // 10% error -> fails nano-hq (5% floor)

    write_fq(
        &inp,
        &[
            ("keep_me", &s, &q20),
            ("keep_me", &s, &q20),      // duplicate
            ("human_hit", &s, &q20),    // excluded by ID
            ("low_hq_read", &s, &q10),  // dropped by --nano-hq
        ],
        false,
    );
    fs::write(&excl, "human_hit\n").unwrap();

    let mut cfg = FilterConfig::default();
    cfg.inputs = vec![inp];
    cfg.output = Some(out.clone());
    cfg.min_length = 1000;
    cfg.min_mean_q = 7.0;
    cfg.dedupe = true;
    cfg.exclude_ids = Some(excl);
    cfg.nano_hq = true;
    cfg.threads = 1;

    let st = run_filter(&cfg).unwrap();
    assert_eq!(st.total_reads, 4);
    assert_eq!(st.dup_reads, 1);
    assert_eq!(st.excluded_reads, 1);
    assert_eq!(st.unfit_reads, 1);
    assert_eq!(st.kept_reads, 1);

    let txt = read_all_string(&out);
    assert!(txt.starts_with("@keep_me\n"));
    assert_eq!(txt.lines().count(), 4);

    assert_eq!(parse_bp_arg("500M").unwrap(), 500_000_000);
    assert_eq!(parse_bp_arg("1.5gb").unwrap(), 1_500_000_000);
    assert_eq!(parse_bp_arg("250k").unwrap(), 250_000);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn filtlong_defaults_accuracy_scale_and_all_input_normalization() {
    let dir = temp_dir("filtlong_compat");
    let inp = dir.join("in.fq");
    let out_def = dir.join("out_default.fq");
    let out_acc = dir.join("out_acc.fq");
    let out_kp1 = dir.join("out_kp1.fq");
    let out_kp2 = dir.join("out_kp2.fq");

    // 5 reads totaling 10,000 bp:
    //   r_short: 500 bp Q30 (acc=99.90%) -> fails min_length 1000
    //   r_lowq:  2000 bp Q5  (acc=68.38%) -> fails min_mean_q 80
    //   r_mid1:  2000 bp Q10 (acc=90.00%)
    //   r_mid2:  3000 bp Q15 (acc=96.84%)
    //   r_high:  2500 bp Q20 (acc=99.00%)
    let s_short = seq_str('A', 500);
    let q_short = q_str(30, 500);
    let s_lowq = seq_str('C', 2000);
    let q_lowq = q_str(5, 2000);
    let s_mid1 = seq_str('G', 2000);
    let q_mid1 = q_str(10, 2000);
    let s_mid2 = seq_str('T', 3000);
    let q_mid2 = q_str(15, 3000);
    let s_high = seq_str('A', 2500);
    let q_high = q_str(20, 2500);

    write_fq(
        &inp,
        &[
            ("r_short", &s_short, &q_short),
            ("r_lowq", &s_lowq, &q_lowq),
            ("r_mid1", &s_mid1, &q_mid1),
            ("r_mid2", &s_mid2, &q_mid2),
            ("r_high", &s_high, &q_high),
        ],
        false,
    );

    // 1. Default FilterConfig applies no hard filters (all 5 reads kept, including 500 bp and Q5).
    let mut cfg_def = FilterConfig::default();
    cfg_def.inputs = vec![inp.clone()];
    cfg_def.output = Some(out_def.clone());
    cfg_def.threads = 1;
    let st_def = run_filter(&cfg_def).unwrap();
    assert_eq!(st_def.kept_reads, 5);
    assert_eq!(st_def.kept_bases, 10_000);

    // 2. Filtlong CLI underscore flags --min_mean_q 90 and --min_window_q 80 use 0-100% accuracy.
    let cli_args: Vec<String> = [
        "--min_mean_q",
        "90",
        "--min_window_q",
        "80",
        "-o",
        out_acc.to_str().unwrap(),
        inp.to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let cfg_acc = crate::parse_filter_args(&cli_args).unwrap().unwrap();
    assert!((cfg_acc.min_mean_acc - 90.0).abs() < 1e-9);
    assert!((cfg_acc.min_window_acc - 80.0).abs() < 1e-9);
    assert_eq!(cfg_acc.min_mean_q, 0.0);
    assert_eq!(cfg_acc.min_length, 0);
    let st_acc = run_filter(&cfg_acc).unwrap();
    // Keeps r_short (99.9%), r_mid1 (90.0%), r_mid2 (96.84%), r_high (99.0%); drops only r_lowq (68.38%).
    assert_eq!(st_acc.kept_reads, 4);
    assert_eq!(st_acc.low_q_reads, 1);

    // 3. --keep_percent 50 computes target = 50% of all 10,000 input bases = 5,000 bp (not 50% of 7,500 passing),
    //    and min/max accuracy scaling includes r_short (99.9%) and r_lowq (68.38%), selecting r_mid2 + r_high = 5,500 bp.
    let kp_args: Vec<String> = [
        "--min_length",
        "1000",
        "--min_mean_q",
        "80",
        "--keep_percent",
        "50",
        "-j",
        "1",
        "-o",
        out_kp1.to_str().unwrap(),
        inp.to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let mut cfg_kp = crate::parse_filter_args(&kp_args).unwrap().unwrap();
    let st_kp1 = run_filter(&cfg_kp).unwrap();
    assert_eq!(st_kp1.kept_reads, 2);
    assert_eq!(st_kp1.kept_bases, 5500);
    let txt_kp1 = read_all_string(&out_kp1);
    let hdrs1: Vec<&str> = txt_kp1.lines().step_by(4).collect();
    assert_eq!(hdrs1, vec!["@r_mid2", "@r_high"]);

    // Verify 2-thread pipelined mode produces identical results.
    cfg_kp.threads = 2;
    cfg_kp.output = Some(out_kp2.clone());
    let st_kp2 = run_filter(&cfg_kp).unwrap();
    assert_eq!(st_kp2.kept_reads, st_kp1.kept_reads);
    assert_eq!(st_kp2.kept_bases, st_kp1.kept_bases);
    assert_eq!(read_all_string(&out_kp2), txt_kp1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn filtlong_consistent_f64_precision_prevents_high_q_ranking_inversion() {
    let dir = temp_dir("f64_precision");
    let inp2 = dir.join("precision2.fq");
    let inp1 = dir.join("precision1.fq");

    let seq_h = seq_str('N', 2000);
    let mut q_h = String::with_capacity(2000);
    q_h.push('H');
    for _ in 0..1999 {
        q_h.push('I');
    }
    let seq_i3 = seq_str('N', 3000);
    let q_i3: String = std::iter::repeat('I').take(3000).collect();
    let seq_i2 = seq_str('N', 2000);
    let q_i2: String = std::iter::repeat('I').take(2000).collect();

    write_fq(&inp2, &[("H", &seq_h, &q_h), ("I", &seq_i3, &q_i3)], false);
    write_fq(&inp1, &[("H", &seq_h, &q_h), ("I", &seq_i2, &q_i2)], false);

    // Longer, higher-quality I must beat H under both serial (-j 1) and pipelined (-j 2).
    for threads in [1usize, 2] {
        let out = dir.join(format!("out2_j{threads}.fq"));
        let mut cfg = FilterConfig::default();
        cfg.inputs = vec![inp2.clone()];
        cfg.output = Some(out.clone());
        cfg.target_bases = Some(1500);
        cfg.threads = threads;
        let st = run_filter(&cfg).unwrap();
        assert_eq!(st.kept_reads, 1);
        assert_eq!(st.kept_bases, 3000);
        assert!(st.score_threshold.unwrap() > 60.0);
        let txt = read_all_string(&out);
        assert!(txt.starts_with("@I\n"), "j={threads}: {txt}");
    }

    // Equal-length higher-quality I must also beat H without collapsing to a zero-score tie.
    for threads in [1usize, 2] {
        let out = dir.join(format!("out1_j{threads}.fq"));
        let mut cfg = FilterConfig::default();
        cfg.inputs = vec![inp1.clone()];
        cfg.output = Some(out.clone());
        cfg.keep_percent = Some(50.0);
        cfg.threads = threads;
        let st = run_filter(&cfg).unwrap();
        assert_eq!(st.kept_reads, 1);
        assert!(st.score_threshold.unwrap() > 50.0);
        let txt = read_all_string(&out);
        assert!(txt.starts_with("@I\n"), "j={threads}: {txt}");
    }

    let _ = fs::remove_dir_all(&dir);
}
