//! Unit and integration tests for bbmask-repair-rs.

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::bbmask::{run_bbmask_config, BbMaskConfig};
use crate::cli::parse_delimiter;
use crate::demuxbyname::{run_demux_config, DemuxConfig};
use crate::filterbyname::{run_filterbyname_config, FilterByNameConfig, SubstringMode};
use crate::io::{open_output, revcomp, SeqReader, SeqRecord};
use crate::poretrim::{run_poretrim_config, PoreTrimConfig};
use crate::repair::{run_repair_config, RepairConfig};
use crate::{dispatch, resolve_tool, Tool};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(name: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bbmask_repair_rs_test_{}_{}_{}",
        std::process::id(),
        id,
        name
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Deterministic pseudo-random high-complexity coding-like DNA generator (no homopolymers >4).
fn make_normal_dna(seed: u64, len: usize) -> String {
    let bases = [b'A', b'C', b'G', b'T'];
    let mut x = seed ^ 0x9e3779b97f4a7c15;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        let mut b = bases[(x as usize) & 3];
        if out.len() >= 3 && out[out.len() - 1] == b && out[out.len() - 2] == b && out[out.len() - 3] == b {
            b = bases[((x as usize) + 1) & 3];
        }
        out.push(b);
    }
    String::from_utf8(out).unwrap()
}

fn read_all_records(path: &str) -> Vec<SeqRecord> {
    let mut r = SeqReader::open(path).unwrap();
    let mut out = Vec::new();
    let mut rec = SeqRecord {
        header: Vec::new(),
        seq: Vec::new(),
        qual: None,
    };
    while r.next_record(&mut rec).unwrap() {
        out.push(rec.clone());
    }
    out
}

#[test]
fn bbmask_masks_homopolymer_microsatellite_and_preserves_normal_dna() {
    let dir = temp_dir("bbmask_basic");
    let inp = dir.join("in.fa");
    let out_hard = dir.join("hard.fa");
    let out_soft = dir.join("soft.fa");

    let normal_long = make_normal_dna(101, 5000);
    let flank1 = make_normal_dna(202, 200);
    let flank2 = make_normal_dna(303, 200);
    let flank3 = make_normal_dna(404, 200);
    let planted = format!(
        "{}{}{}{}{}",
        flank1,
        "A".repeat(60),
        flank2,
        "AT".repeat(30),
        flank3
    );

    fs::write(
        &inp,
        format!(">normal_coding\n{normal_long}\n>planted_repeats\n{planted}\n"),
    )
    .unwrap();

    let cfg_hard = BbMaskConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out_hard.to_str().unwrap().to_string(),
        entropy: 0.70,
        window: 80,
        min_ke: 5,
        max_ke: 5,
        lowercase: false,
        threads: 1,
        ..Default::default()
    };
    let stats_hard = run_bbmask_config(&cfg_hard).unwrap();
    assert_eq!(stats_hard.sequences, 2);

    let recs_hard = read_all_records(out_hard.to_str().unwrap());
    let normal_masked = recs_hard[0].seq.iter().filter(|&&b| b == b'N').count();
    let normal_false_pct = 100.0 * normal_masked as f64 / recs_hard[0].seq.len() as f64;
    assert!(
        normal_false_pct < 0.5,
        "normal DNA false masking too high: {normal_false_pct:.3}%"
    );

    // Planted poly-A [200..260) and AT microsatellite [460..520) must be completely hard-masked.
    assert!(recs_hard[1].seq[200..260].iter().all(|&b| b == b'N'));
    assert!(recs_hard[1].seq[460..520].iter().all(|&b| b == b'N'));

    // Soft-mask mode must lowercase the exact same positions without inserting 'N'.
    let cfg_soft = BbMaskConfig {
        output: out_soft.to_str().unwrap().to_string(),
        lowercase: true,
        ..cfg_hard
    };
    let stats_soft = run_bbmask_config(&cfg_soft).unwrap();
    assert_eq!(stats_soft.masked_bases, stats_hard.masked_bases);
    let recs_soft = read_all_records(out_soft.to_str().unwrap());
    assert!(recs_soft[1].seq[200..260].iter().all(|&b| b == b'a'));
    assert!(recs_soft[1].seq[460..520].iter().all(|&b| b == b'a' || b == b't'));
    assert!(!recs_soft[1].seq.contains(&b'N'));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn bbmask_tandem_repeat_1mm_scanner() {
    let dir = temp_dir("bbmask_tandem");
    let inp = dir.join("in.fa");
    let out = dir.join("out.fa");

    let normal = make_normal_dna(777, 2000);
    // 8-mer tandem repeat (64 bp) with a single point mutation in the middle.
    let mut rep = "ACGTCTGA".repeat(8).into_bytes();
    rep[32] = b'T';
    let planted = format!(
        "{}{}{}",
        make_normal_dna(888, 120),
        String::from_utf8(rep).unwrap(),
        make_normal_dna(999, 120)
    );
    fs::write(&inp, format!(">norm\n{normal}\n>mini\n{planted}\n")).unwrap();

    let cfg = BbMaskConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out.to_str().unwrap().to_string(),
        mask_low_entropy: false,
        mask_repeats: true,
        min_kr: 1,
        max_kr: 8,
        min_len: 40,
        min_count: 4,
        repeat_1mm: true,
        threads: 1,
        ..Default::default()
    };
    let stats = run_bbmask_config(&cfg).unwrap();
    assert!(stats.repeat_masked >= 60);
    let recs = read_all_records(out.to_str().unwrap());
    assert_eq!(recs[0].seq.iter().filter(|&&b| b == b'N').count(), 0);
    assert!(recs[1].seq[120..184].iter().all(|&b| b == b'N'));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn bbmask_sam_coverage_masking() {
    let dir = temp_dir("bbmask_sam");
    let inp = dir.join("ref.fa");
    let sam = dir.join("aln.sam");
    let out = dir.join("masked.fa");

    let seq = make_normal_dna(555, 200);
    fs::write(&inp, format!(">ctg1 length=200\n{seq}\n")).unwrap();
    // 3 reads covering [20..60) (1-based pos 21, 40M), 1 read covering [100..130)
    fs::write(
        &sam,
        "@HD\tVN:1.6\n\
         r1\t0\tctg1\t21\t60\t40M\t*\t0\t0\t*\t*\n\
         r2\t0\tctg1\t21\t60\t40M\t*\t0\t0\t*\t*\n\
         r3\t0\tctg1\t21\t60\t40M\t*\t0\t0\t*\t*\n\
         r4\t0\tctg1\t101\t60\t30M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();

    // Mask high-coverage regions (cov > 2).
    let cfg = BbMaskConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out.to_str().unwrap().to_string(),
        sam_files: vec![sam.to_str().unwrap().to_string()],
        mask_low_entropy: false,
        mask_repeats: false,
        min_cov: -1,
        max_cov: 2,
        threads: 1,
        ..Default::default()
    };
    let stats = run_bbmask_config(&cfg).unwrap();
    assert_eq!(stats.sam_masked, 40);
    let recs = read_all_records(out.to_str().unwrap());
    assert!(recs[0].seq[20..60].iter().all(|&b| b == b'N'));
    assert!(!recs[0].seq[100..130].contains(&b'N'));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn bbmask_threads_1_vs_2_deterministic() {
    let dir = temp_dir("bbmask_det");
    let inp = dir.join("in.fa");
    let out1 = dir.join("out1.fa");
    let out2 = dir.join("out2.fa");

    let mut content = String::new();
    for i in 0..40 {
        let s = if i % 3 == 0 {
            format!(
                "{}{}{}",
                make_normal_dna(i as u64 + 1, 150),
                "CA".repeat(30),
                make_normal_dna(i as u64 + 99, 150)
            )
        } else {
            make_normal_dna(i as u64 + 500, 400)
        };
        content.push_str(&format!(">seq_{i}\n{s}\n"));
    }
    fs::write(&inp, content).unwrap();

    let cfg1 = BbMaskConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out1.to_str().unwrap().to_string(),
        mask_repeats: true,
        threads: 1,
        ..Default::default()
    };
    let cfg2 = BbMaskConfig {
        output: out2.to_str().unwrap().to_string(),
        threads: 2,
        ..cfg1.clone()
    };
    run_bbmask_config(&cfg1).unwrap();
    run_bbmask_config(&cfg2).unwrap();

    assert_eq!(fs::read(&out1).unwrap(), fs::read(&out2).unwrap());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn repair_shuffled_dropped_mixed_sra_names() {
    let dir = temp_dir("repair_sra");
    let in1 = dir.join("r1.fq");
    let in2 = dir.join("r2.fq");
    let out1 = dir.join("o1.fq");
    let out2 = dir.join("o2.fq");
    let outs = dir.join("os.fq");

    // Mix SRA (`/1` vs `NS500...`), Casava (`1:`/`2:`), broken read, and dropped mates in shuffled order.
    fs::write(
        &in1,
        "@ERR.1/1\nACGTACGT\n+\nIIIIIIII\n\
         @ERR.2/1\nGGGGAAAA\n+\nIIIIIIII\n\
         @INST:1:1101:100:200 1:N:0:ACT\nTTTTCCCC\n+\nIIIIIIII\n\
         @ORPHAN_R1/1\nATATATAT\n+\nIIIIIIII\n\
         @BROKEN_R1/1\nACGT\n+\nII\n",
    )
    .unwrap();
    fs::write(
        &in2,
        "@ORPHAN_R2/2\nGCGCGCGC\n+\nIIIIIIII\n\
         @INST:1:1101:100:200 2:N:0:ACT\nGGGGCCCC\n+\nIIIIIIII\n\
         @ERR.1 NS500:1 length=8\nTGCATGCA\n+\nIIIIIIII\n\
         @ERR.2 NS500:2 length=8\nCCCCAAAA\n+\nIIIIIIII\n",
    )
    .unwrap();

    let cfg = RepairConfig {
        in1: in1.to_str().unwrap().to_string(),
        in2: in2.to_str().unwrap().to_string(),
        out1: out1.to_str().unwrap().to_string(),
        out2: out2.to_str().unwrap().to_string(),
        outs: outs.to_str().unwrap().to_string(),
        toss_broken_reads: true,
        ..Default::default()
    };
    let stats = run_repair_config(&cfg).unwrap();
    assert_eq!(stats.paired_reads, 6);
    assert_eq!(stats.singleton_reads, 2);
    assert_eq!(stats.broken_reads, 1);

    let r1s = read_all_records(out1.to_str().unwrap());
    let r2s = read_all_records(out2.to_str().unwrap());
    let singletons = read_all_records(outs.to_str().unwrap());
    assert_eq!(r1s.len(), 3);
    assert_eq!(r2s.len(), 3);
    assert_eq!(singletons.len(), 2);

    // Every emitted pair must have identical normalized pair name.
    for (a, b) in r1s.iter().zip(r2s.iter()) {
        let (ka, _) = crate::io::normalize_pair_key(&a.header);
        let (kb, _) = crate::io::normalize_pair_key(&b.header);
        assert_eq!(ka, kb);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn repair_dot_suffix_and_interleaved_fint() {
    let dir = temp_dir("repair_dot_fint");
    // 1. `.1` / `.2` mate suffix pairing across twin files.
    let in1 = dir.join("dot1.fq");
    let in2 = dir.join("dot2.fq");
    let out1 = dir.join("o1.fq");
    let out2 = dir.join("o2.fq");
    let outs = dir.join("os.fq");
    fs::write(&in1, "@readA.1\nACGT\n+\nIIII\n@readB.1\nTGCA\n+\nIIII\n").unwrap();
    fs::write(&in2, "@readB.2\nGGGG\n+\nIIII\n@readA.2\nCCCC\n+\nIIII\n").unwrap();
    let st = run_repair_config(&RepairConfig {
        in1: in1.to_str().unwrap().to_string(),
        in2: in2.to_str().unwrap().to_string(),
        out1: out1.to_str().unwrap().to_string(),
        out2: out2.to_str().unwrap().to_string(),
        outs: outs.to_str().unwrap().to_string(),
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st.paired_reads, 4);
    assert_eq!(st.singleton_reads, 0);

    // 2. Interleaved `fint=t` with a dropped mate.
    let int_in = dir.join("int.fq");
    let int_out = dir.join("int_out.fq");
    let int_sing = dir.join("int_s.fq");
    fs::write(
        &int_in,
        "@r1/1\nAAAA\n+\nIIII\n@r1/2\nTTTT\n+\nIIII\n@r2/1\nCCCC\n+\nIIII\n@r3/1\nGGGG\n+\nIIII\n@r3/2\nACAC\n+\nIIII\n",
    )
    .unwrap();
    let st2 = run_repair_config(&RepairConfig {
        in1: int_in.to_str().unwrap().to_string(),
        out1: int_out.to_str().unwrap().to_string(),
        outs: int_sing.to_str().unwrap().to_string(),
        fint: true,
        repair: false,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st2.paired_reads, 4);
    assert_eq!(st2.singleton_reads, 1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn filterbyname_include_exclude_and_pe_sync() {
    let dir = temp_dir("filterbyname");
    let in1 = dir.join("r1.fq");
    let in2 = dir.join("r2.fq");
    let out1 = dir.join("o1.fq");
    let out2 = dir.join("o2.fq");
    let names = dir.join("names.txt");

    fs::write(
        &in1,
        "@read_alpha/1 desc\nACGTACGT\n+\nIIIIIIII\n\
         @read_beta/1 desc\nGGGGAAAA\n+\nIIIIIIII\n\
         @read_gamma/1 desc\nTTTTCCCC\n+\nIIIIIIII\n",
    )
    .unwrap();
    fs::write(
        &in2,
        "@read_alpha/2 desc\nTGCATGCA\n+\nIIIIIIII\n\
         @read_beta/2 desc\nCCCCAAAA\n+\nIIIIIIII\n\
         @read_gamma/2 desc\nAAAATTTT\n+\nIIIIIIII\n",
    )
    .unwrap();
    fs::write(&names, ">read_alpha\nread_gamma\n").unwrap();

    // Include mode with PE sync.
    let st_inc = run_filterbyname_config(&FilterByNameConfig {
        in1: in1.to_str().unwrap().to_string(),
        in2: in2.to_str().unwrap().to_string(),
        out1: out1.to_str().unwrap().to_string(),
        out2: out2.to_str().unwrap().to_string(),
        names_spec: vec![names.to_str().unwrap().to_string()],
        include: true,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st_inc.reads_out, 4);
    let o1 = read_all_records(out1.to_str().unwrap());
    let o2 = read_all_records(out2.to_str().unwrap());
    assert_eq!(o1.len(), 2);
    assert_eq!(o2.len(), 2);
    assert!(o1[0].header.starts_with(b"read_alpha"));
    assert!(o2[1].header.starts_with(b"read_gamma"));

    // Exclude mode with substring=name.
    let out_exc = dir.join("exc.fq");
    let st_exc = run_filterbyname_config(&FilterByNameConfig {
        in1: in1.to_str().unwrap().to_string(),
        out1: out_exc.to_str().unwrap().to_string(),
        names_spec: vec!["beta".to_string()],
        include: false,
        substring: SubstringMode::NameInHeader,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st_exc.reads_out, 2);

    // Prefix mode.
    let out_pre = dir.join("pre.fq");
    let st_pre = run_filterbyname_config(&FilterByNameConfig {
        in1: in1.to_str().unwrap().to_string(),
        out1: out_pre.to_str().unwrap().to_string(),
        names_spec: vec!["read_g".to_string()],
        include: true,
        prefix: true,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st_pre.reads_out, 1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn demuxbyname_exact_and_hdist1_barcode_stats() {
    let dir = temp_dir("demux_hdist");
    let inp = dir.join("in.fq");
    let out_tmpl = dir.join("out_%.fq");
    let outu = dir.join("unmatched.fq");
    let stats_p = dir.join("stats.tsv");

    // Two barcodes separated by Hamming distance 4 (`AAAAAAAA` vs `CCCCCCCC`),
    // plus a third close barcode (`AAAACCCC`) so `AAAACCCA` is hdist=1 to `AAAACCCC`.
    fs::write(
        &inp,
        "@r1 1:N:0:AAAAAAAA\nACGTACGT\n+\nIIIIIIII\n\
         @r2 1:N:0:AAAAAACA\nACGTACGT\n+\nIIIIIIII\n\
         @r3 1:N:0:CCCCCCCC\nTTTTGGGG\n+\nIIIIIIII\n\
         @r4 1:N:0:CCCCGGCC\nTTTTGGGG\n+\nIIIIIIII\n",
    )
    .unwrap();

    // hdist=0: only exact r1 and r3 match.
    let st0 = run_demux_config(&DemuxConfig {
        in1: inp.to_str().unwrap().to_string(),
        out1: out_tmpl.to_str().unwrap().to_string(),
        outu1: outu.to_str().unwrap().to_string(),
        names_spec: vec!["AAAAAAAA".to_string(), "CCCCCCCC".to_string()],
        barcode_mode: true,
        hdist: 0,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st0.matched_reads, 2);
    assert_eq!(st0.unmatched_reads, 2);

    // hdist=1: r1 (exact), r2 (1-mm from AAAAAAAA), and r3 (exact) match; r4 (2-mm) stays unmatched.
    let st1 = run_demux_config(&DemuxConfig {
        in1: inp.to_str().unwrap().to_string(),
        out1: out_tmpl.to_str().unwrap().to_string(),
        outu1: outu.to_str().unwrap().to_string(),
        stats_path: stats_p.to_str().unwrap().to_string(),
        names_spec: vec!["AAAAAAAA".to_string(), "CCCCCCCC".to_string()],
        barcode_mode: true,
        hdist: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st1.matched_reads, 3);
    assert_eq!(st1.unmatched_reads, 1);

    let bin_a = read_all_records(dir.join("out_AAAAAAAA.fq").to_str().unwrap());
    let bin_c = read_all_records(dir.join("out_CCCCCCCC.fq").to_str().unwrap());
    let unm = read_all_records(outu.to_str().unwrap());
    assert_eq!(bin_a.len(), 2);
    assert_eq!(bin_c.len(), 1);
    assert_eq!(unm.len(), 1);

    let stats_txt = fs::read_to_string(&stats_p).unwrap();
    assert!(stats_txt.contains("AAAAAAAA\t2\t"));
    assert!(stats_txt.contains("CCCCCCCC\t1\t"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn demuxbyname_delimiter_column_and_paired_twin() {
    let dir = temp_dir("demux_delim");
    let in1 = dir.join("r1.fq");
    let in2 = dir.join("r2.fq");
    let out_tmpl = dir.join("demux_%_#.fq.gz");

    fs::write(
        &in1,
        "@INST:1:FLOW:4:1101:10:20\nACGT\n+\nIIII\n\
         @INST:1:FLOW:4:1102:10:20\nTGCA\n+\nIIII\n",
    )
    .unwrap();
    fs::write(
        &in2,
        "@INST:1:FLOW:4:1101:10:20\nGGGG\n+\nIIII\n\
         @INST:1:FLOW:4:1102:10:20\nCCCC\n+\nIIII\n",
    )
    .unwrap();

    let st = run_demux_config(&DemuxConfig {
        in1: in1.to_str().unwrap().to_string(),
        in2: in2.to_str().unwrap().to_string(),
        out1: out_tmpl.to_str().unwrap().to_string(),
        delimiter: Some(parse_delimiter("colon")),
        column: 5,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st.matched_reads, 4);
    assert_eq!(
        read_all_records(dir.join("demux_1101_1.fq.gz").to_str().unwrap()).len(),
        1
    );
    assert_eq!(
        read_all_records(dir.join("demux_1101_2.fq.gz").to_str().unwrap()).len(),
        1
    );
    assert_eq!(
        read_all_records(dir.join("demux_1102_2.fq.gz").to_str().unwrap()).len(),
        1
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn poretrim_trims_end_adapters_and_preserves_clean_reads() {
    let dir = temp_dir("poretrim_ends");
    let inp = dir.join("ont.fq");
    let out = dir.join("trimmed.fq");

    let lsk_top = "AATGTACTTCGTTCAGTTACGTATTGCT"; // 28 bp ONT LSK114 top
    let lsk_rc = String::from_utf8(revcomp(lsk_top.as_bytes())).unwrap();
    let payload = make_normal_dna(1234, 600);
    // Plant 1 substitution inside the 5' adapter to test fuzzy edit-distance alignment.
    let mut noisy_5p = lsk_top.as_bytes().to_vec();
    noisy_5p[10] = b'A';
    let read_with_ends = format!(
        "GGGGTT{}{}{}TTAA",
        String::from_utf8(noisy_5p).unwrap(),
        payload,
        lsk_rc
    );
    let clean_read = make_normal_dna(5678, 1200);

    let q1 = "I".repeat(read_with_ends.len());
    let q2 = "I".repeat(clean_read.len());
    fs::write(
        &inp,
        format!("@ont_adapted\n{read_with_ends}\n+\n{q1}\n@ont_clean\n{clean_read}\n+\n{q2}\n"),
    )
    .unwrap();

    let st = run_poretrim_config(&PoreTrimConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out.to_str().unwrap().to_string(),
        end_threshold: 0.75,
        middle_threshold: 0.85,
        min_len: 200,
        threads: 1,
        ..Default::default()
    })
    .unwrap();

    assert_eq!(st.reads_in, 2);
    assert_eq!(st.reads_out, 2);
    assert_eq!(st.start_trimmed_reads, 1);
    assert_eq!(st.end_trimmed_reads, 1);
    assert_eq!(st.middle_chimera_reads, 0);

    let recs = read_all_records(out.to_str().unwrap());
    assert_eq!(recs[0].seq, payload.as_bytes());
    assert_eq!(recs[0].qual.as_ref().unwrap().len(), payload.len());
    // Clean read must remain completely undamaged.
    assert_eq!(recs[1].seq, clean_read.as_bytes());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn poretrim_splits_middle_chimera_and_discard_mode() {
    let dir = temp_dir("poretrim_chimera");
    let inp = dir.join("chimera.fq");
    let out_split = dir.join("split.fq");
    let out_disc = dir.join("disc.fq");

    let left = make_normal_dna(41, 500);
    let right = make_normal_dna(42, 550);
    let mid_adapter = "AATGTACTTCGTTCAGTTACGTATTGCTAAGGTTAA"; // 36 bp ONT Y-adapter
    let chimera = format!("{left}{mid_adapter}{right}");
    let clean = make_normal_dna(43, 800);

    fs::write(
        &inp,
        format!(
            "@chim_read ch=1\n{chimera}\n+\n{}\n@clean_read ch=2\n{clean}\n+\n{}\n",
            "I".repeat(chimera.len()),
            "I".repeat(clean.len())
        ),
    )
    .unwrap();

    // Default split mode: chimera splits cleanly into _1 and _2 sub-reads.
    let st_split = run_poretrim_config(&PoreTrimConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out_split.to_str().unwrap().to_string(),
        discard_middle: false,
        min_len: 200,
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st_split.middle_chimera_reads, 1);
    assert_eq!(st_split.middle_splits, 1);
    assert_eq!(st_split.reads_out, 3);

    let recs = read_all_records(out_split.to_str().unwrap());
    assert_eq!(recs.len(), 3);
    assert_eq!(recs[0].header, b"chim_read_1 ch=1");
    assert_eq!(recs[0].seq, left.as_bytes());
    assert_eq!(recs[1].header, b"chim_read_2 ch=1");
    assert_eq!(recs[1].seq, right.as_bytes());
    assert_eq!(recs[2].seq, clean.as_bytes());

    // Discard-middle mode: drops chimera, keeps clean read.
    let st_disc = run_poretrim_config(&PoreTrimConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out_disc.to_str().unwrap().to_string(),
        discard_middle: true,
        min_len: 200,
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(st_disc.middle_discarded, 1);
    assert_eq!(st_disc.reads_out, 1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn poretrim_threads_1_vs_2_deterministic() {
    let dir = temp_dir("poretrim_det");
    let inp = dir.join("ont.fq.gz");
    let out1 = dir.join("t1.fq");
    let out2 = dir.join("t2.fq");

    let lsk = "AATGTACTTCGTTCAGTTACGTATTGCT";
    {
        let mut w = open_output(inp.to_str().unwrap(), 2, false).unwrap();
        for i in 0..30 {
            let seq = if i % 4 == 0 {
                format!("{}{}", lsk, make_normal_dna(i + 10, 450))
            } else if i % 4 == 1 {
                format!(
                    "{}{}{}",
                    make_normal_dna(i + 100, 350),
                    lsk,
                    make_normal_dna(i + 200, 350)
                )
            } else {
                make_normal_dna(i + 300, 500)
            };
            let q = "H".repeat(seq.len());
            write!(w, "@read_{i}\n{seq}\n+\n{q}\n").unwrap();
        }
        w.flush().unwrap();
    }

    let cfg1 = PoreTrimConfig {
        input: inp.to_str().unwrap().to_string(),
        output: out1.to_str().unwrap().to_string(),
        threads: 1,
        min_len: 200,
        ..Default::default()
    };
    let cfg2 = PoreTrimConfig {
        output: out2.to_str().unwrap().to_string(),
        threads: 2,
        ..cfg1.clone()
    };
    run_poretrim_config(&cfg1).unwrap();
    run_poretrim_config(&cfg2).unwrap();

    assert_eq!(fs::read(&out1).unwrap(), fs::read(&out2).unwrap());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn gzip_roundtrip_and_multimember_io() {
    let dir = temp_dir("gzip_io");
    let gz = dir.join("multi.fa.gz");
    let out_gz = dir.join("out.fa.gz");

    // Write two concatenated gzip members into the same file.
    {
        let mut w1 = open_output(gz.to_str().unwrap(), 3, false).unwrap();
        w1.write_all(b">m1\nACGTACGTACGT\n").unwrap();
        w1.flush().unwrap();
    }
    {
        let mut w2 = open_output(gz.to_str().unwrap(), 3, true).unwrap();
        w2.write_all(b">m2\nGGGGCCCCAAAA\n").unwrap();
        w2.flush().unwrap();
    }

    let recs = read_all_records(gz.to_str().unwrap());
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].header, b"m1");
    assert_eq!(recs[1].header, b"m2");

    // Pass through filterbyname into gzipped output.
    run_filterbyname_config(&FilterByNameConfig {
        in1: gz.to_str().unwrap().to_string(),
        out1: out_gz.to_str().unwrap().to_string(),
        names_spec: vec!["m2".to_string()],
        include: true,
        ..Default::default()
    })
    .unwrap();
    let recs_out = read_all_records(out_gz.to_str().unwrap());
    assert_eq!(recs_out.len(), 1);
    assert_eq!(recs_out[0].seq, b"GGGGCCCCAAAA");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn argv0_multicall_dispatch() {
    assert_eq!(resolve_tool("/usr/local/bin/bbmask.sh"), Some(Tool::BbMask));
    assert_eq!(resolve_tool("repair.sh"), Some(Tool::Repair));
    assert_eq!(resolve_tool("filterbyname"), Some(Tool::FilterByName));
    assert_eq!(resolve_tool("demuxbyname.sh"), Some(Tool::DemuxByName));
    assert_eq!(resolve_tool("poretrim"), Some(Tool::PoreTrim));
    assert_eq!(resolve_tool("porechop"), Some(Tool::PoreTrim));
    assert_eq!(resolve_tool("bbmask-repair-rs"), None);

    // End-to-end dispatch via argv[0] = "filterbyname.sh".
    let dir = temp_dir("dispatch");
    let inp = dir.join("in.fa");
    let out = dir.join("out.fa");
    fs::write(&inp, ">keep\nACGTACGT\n>drop\nTTTTTTTT\n").unwrap();

    dispatch(
        "/usr/local/bin/filterbyname.sh",
        &[
            format!("in={}", inp.display()),
            format!("out={}", out.display()),
            "names=keep".to_string(),
            "include=t".to_string(),
        ],
    )
    .unwrap();
    let recs = read_all_records(out.to_str().unwrap());
    assert_eq!(recs.len(), 1);
    assert_eq!(recs[0].header, b"keep");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn repair_preserves_zero_length_reads_by_default() {
    let dir = temp_dir("repair_empty_read");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let o1 = dir.join("o1.fq");
    let o2 = dir.join("o2.fq");
    let os = dir.join("os.fq");

    // b/1 is a valid 0 bp trimmed FASTQ read; mates are shuffled across r1/r2.
    fs::write(
        &r1,
        "@a/1\nACGTACGT\n+\nIIIIIIII\n@b/1\n\n+\n\n@c/1\nGGGGTTTT\n+\nIIIIIIII\n",
    )
    .unwrap();
    fs::write(
        &r2,
        "@c/2\nAAAACCCC\n+\nIIIIIIII\n@b/2\nTTTTGGGG\n+\nIIIIIIII\n@a/2\nTGCATGCA\n+\nIIIIIIII\n",
    )
    .unwrap();

    let cfg = RepairConfig {
        in1: r1.to_str().unwrap().to_string(),
        in2: r2.to_str().unwrap().to_string(),
        out1: o1.to_str().unwrap().to_string(),
        out2: o2.to_str().unwrap().to_string(),
        outs: os.to_str().unwrap().to_string(),
        ..Default::default()
    };
    assert!(!cfg.toss_broken_reads, "tossbrokenreads default must be false");
    let stats = run_repair_config(&cfg).unwrap();
    assert_eq!(stats.paired_reads, 6);
    assert_eq!(stats.singleton_reads, 0);
    assert_eq!(stats.broken_reads, 0);

    let out1_recs = read_all_records(o1.to_str().unwrap());
    let out2_recs = read_all_records(o2.to_str().unwrap());
    assert_eq!(out1_recs.len(), 3);
    assert_eq!(out2_recs.len(), 3);
    let b1 = out1_recs.iter().find(|r| r.header == b"b/1").expect("b/1 missing");
    assert!(b1.seq.is_empty());
    assert_eq!(b1.qual.as_deref(), Some(&[][..]));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn filterbyname_interleaved_minlen_preserves_pair_sync() {
    let dir = temp_dir("fbn_int_minlen");
    let inp = dir.join("il.fq");
    let out = dir.join("out.fq");

    // p1/1 is 10 bp, p1/2 is 3 bp; p2/1 and p2/2 are 10 bp; p3/1 and p3/2 are both 3 bp.
    fs::write(
        &inp,
        "@p1/1\nACGTACGTAC\n+\nIIIIIIIIII\n\
         @p1/2\nACG\n+\nIII\n\
         @p2/1\nGGGGTTTTAA\n+\nIIIIIIIIII\n\
         @p2/2\nCCCCAAAATT\n+\nIIIIIIIIII\n\
         @p3/1\nAAA\n+\nIII\n\
         @p3/2\nTTT\n+\nIII\n",
    )
    .unwrap();

    let stats = run_filterbyname_config(&FilterByNameConfig {
        in1: inp.to_str().unwrap().to_string(),
        out1: out.to_str().unwrap().to_string(),
        names_spec: vec!["zzz".to_string()],
        include: false,
        interleaved: true,
        min_len: 5,
        ..Default::default()
    })
    .unwrap();

    // p1 kept (mate 1 >= 5), p2 kept (both >= 5), p3 dropped (both < 5) -> 4 reads, synchronized pairs.
    assert_eq!(stats.reads_out, 4);
    let recs = read_all_records(out.to_str().unwrap());
    let headers: Vec<&[u8]> = recs.iter().map(|r| r.header.as_slice()).collect();
    assert_eq!(headers, vec![&b"p1/1"[..], &b"p1/2"[..], &b"p2/1"[..], &b"p2/2"[..]]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn demuxbyname_colliding_sanitized_keys_do_not_truncate() {
    let dir = temp_dir("demux_collision");
    let inp = dir.join("in.fq");
    let tmpl = dir.join("out_%.fq");

    fs::write(
        &inp,
        "@a:b_r1\nACGTACGT\n+\nIIIIIIII\n\
         @a;b_r2\nTTTTGGGG\n+\nIIIIIIII\n\
         @a:b_r3\nCCCCAAAA\n+\nIIIIIIII\n\
         @a;b_r4\nGCTAGCTA\n+\nIIIIIIII\n",
    )
    .unwrap();

    let stats = run_demux_config(&DemuxConfig {
        in1: inp.to_str().unwrap().to_string(),
        out1: tmpl.to_str().unwrap().to_string(),
        prefix_mode: true,
        length: 3,
        ..Default::default()
    })
    .unwrap();

    assert_eq!(stats.matched_reads, 4);
    assert_eq!(stats.bin_counts.len(), 2);

    // Collect all reads written across every generated out_*.fq file.
    let mut out_files = Vec::new();
    let mut all_headers: Vec<Vec<u8>> = Vec::new();
    for entry in fs::read_dir(&dir).unwrap().flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        if name.starts_with("out_") && name.ends_with(".fq") {
            out_files.push(entry.path());
            for rec in read_all_records(entry.path().to_str().unwrap()) {
                all_headers.push(rec.header);
            }
        }
    }
    assert_eq!(out_files.len(), 2, "colliding keys must produce two distinct bin files");
    all_headers.sort();
    assert_eq!(
        all_headers,
        vec![
            b"a:b_r1".to_vec(),
            b"a:b_r3".to_vec(),
            b"a;b_r2".to_vec(),
            b"a;b_r4".to_vec()
        ]
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn repair_rejects_truncated_header_only_fastq_tail() {
    let dir = temp_dir("repair_trunc_tail");
    let inp = dir.join("trunc.fq");
    let out = dir.join("out.fq");

    // Complete FASTQ record followed by header-only tail for mate 2.
    fs::write(&inp, "@x/1\nACGT\n+\nIIII\n@x/2\n").unwrap();

    for toss in [false, true] {
        let err = run_repair_config(&RepairConfig {
            in1: inp.to_str().unwrap().to_string(),
            out1: out.to_str().unwrap().to_string(),
            toss_broken_reads: toss,
            ..Default::default()
        })
        .expect_err("header-only FASTQ tail must be rejected");
        assert!(
            err.contains("truncated FASTQ"),
            "unexpected error for toss={toss}: {err}"
        );
    }

    // Missing quality line after '+' on an empty read must also be rejected.
    let no_qual = dir.join("no_qual.fq");
    fs::write(&no_qual, "@x/1\nACGT\n+\nIIII\n@x/2\n\n+\n").unwrap();
    let err = run_repair_config(&RepairConfig {
        in1: no_qual.to_str().unwrap().to_string(),
        out1: out.to_str().unwrap().to_string(),
        ..Default::default()
    })
    .expect_err("FASTQ missing quality line must be rejected");
    assert!(err.contains("truncated FASTQ"), "unexpected error: {err}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn demuxbyname_rejects_overlapping_out2_destinations() {
    let dir = temp_dir("demux_out2_overlap");
    let in1 = dir.join("r1.fa");
    let in2 = dir.join("r2.fa");
    fs::write(&in1, ">x1\nACGT\n>y1\nTGCA\n").unwrap();
    fs::write(&in2, ">x2\nGGGG\n>y2\nCCCC\n").unwrap();

    // Missing '%' placeholder in out2 must fail before truncating across bins.
    let err1 = run_demux_config(&DemuxConfig {
        in1: in1.to_str().unwrap().to_string(),
        in2: in2.to_str().unwrap().to_string(),
        out1: dir.join("first_%.fa").to_str().unwrap().to_string(),
        out2: dir.join("second.fa").to_str().unwrap().to_string(),
        length: 1,
        ..Default::default()
    })
    .expect_err("out2 without '%' must be rejected");
    assert!(err1.contains("out2"), "unexpected error: {err1}");

    // Identical out1 and out2 templates must also be rejected.
    let err2 = run_demux_config(&DemuxConfig {
        in1: in1.to_str().unwrap().to_string(),
        in2: in2.to_str().unwrap().to_string(),
        out1: dir.join("same_%.fa").to_str().unwrap().to_string(),
        out2: dir.join("same_%.fa").to_str().unwrap().to_string(),
        length: 1,
        ..Default::default()
    })
    .expect_err("colliding out1 and out2 must be rejected");
    assert!(err2.contains("collision"), "unexpected error: {err2}");

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn demuxbyname_eviction_propagates_disk_full_errors() {
    use std::os::unix::fs::symlink;

    if !std::path::Path::new("/dev/full").exists() {
        return;
    }

    for ext in ["fa", "fa.gz"] {
        let dir = temp_dir(&format!("demux_evict_full_{ext}"));
        let evict_dir = dir.join("evict");
        fs::create_dir_all(&evict_dir).unwrap();
        let inp = dir.join("in.fa");

        let mut content = String::new();
        for id in 100..=196 {
            content.push_str(&format!(">{id}\nACGTACGT\n"));
        }
        fs::write(&inp, content).unwrap();

        let full_target = evict_dir.join(format!("100.{ext}"));
        symlink("/dev/full", &full_target).unwrap();

        let err = run_demux_config(&DemuxConfig {
            in1: inp.to_str().unwrap().to_string(),
            out1: evict_dir.join(format!("%.{ext}")).to_str().unwrap().to_string(),
            length: 3,
            ..Default::default()
        })
        .expect_err("evicting a writer backed by /dev/full must fail");
        assert!(
            err.contains("flush error") || err.contains("write error"),
            "unexpected error for {ext}: {err}"
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
