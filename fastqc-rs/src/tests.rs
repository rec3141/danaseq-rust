//! Comprehensive unit & integration tests for fastqc-rs.

use std::fs;
use std::process::Command;

use crate::adapters::{identify_contaminant, match_adapter_12mer, ADAPTERS};
use crate::fastq::{FastqReader, FastqRef};
use crate::html::render_html_report;
use crate::stats::{
    build_gc_distribution, compute_hist_quartiles, fastqc_corrected_count, parse_illumina_tile,
    ModuleStatus, QcAccumulator, PHRED_BINS,
};
use crate::text_out::{format_fastqc_data, format_summary_json, format_summary_txt};
use crate::{analyze_interleaved_file, analyze_single_file, derive_stem, write_report_outputs};

fn make_temp_dir(tag: &str) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!(
        "fastqc_rs_test_{}_{}",
        tag,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

#[test]
fn test_per_base_quartile_math() {
    // Even count: [10, 20, 30, 40] -> mean=25, median=25, q10=10, q25=10, q75=30, q90=40.
    let mut hist = [0u64; PHRED_BINS];
    hist[10] = 1;
    hist[20] = 1;
    hist[30] = 1;
    hist[40] = 1;
    let q = compute_hist_quartiles(&hist);
    assert_eq!(q.count, 4);
    assert!((q.mean - 25.0).abs() < 1e-9);
    assert!((q.median - 25.0).abs() < 1e-9);
    assert_eq!(q.p10, 10.0);
    assert_eq!(q.lower_quartile, 10.0);
    assert_eq!(q.upper_quartile, 30.0);
    assert_eq!(q.p90, 40.0);

    // Odd skewed distribution: 100 reads -> 10@Q5, 15@Q20, 50@Q35, 25@Q40.
    let mut h2 = [0u64; PHRED_BINS];
    h2[5] = 10;
    h2[20] = 15;
    h2[35] = 50;
    h2[40] = 25;
    let q2 = compute_hist_quartiles(&h2);
    assert_eq!(q2.count, 100);
    let expected_mean = (10.0 * 5.0 + 15.0 * 20.0 + 50.0 * 35.0 + 25.0 * 40.0) / 100.0;
    assert!((q2.mean - expected_mean).abs() < 1e-9);
    assert_eq!(q2.p10, 5.0);
    assert_eq!(q2.lower_quartile, 20.0);
    assert_eq!(q2.median, 35.0);
    assert_eq!(q2.upper_quartile, 35.0);
    assert_eq!(q2.p90, 40.0);
    assert!(q2.p10 <= q2.lower_quartile);
    assert!(q2.lower_quartile <= q2.median);
    assert!(q2.median <= q2.upper_quartile);
    assert!(q2.upper_quartile <= q2.p90);
}

#[test]
fn test_gc_theoretical_curve_pass_and_fail() {
    // Unimodal Gaussian centered at 50% GC with SD=6 -> PASS.
    let mut normal_hist = [0u64; 101];
    for gc in 0..=100 {
        let z = (gc as f64 - 50.0) / 6.0;
        normal_hist[gc] = (10_000.0 * (-0.5 * z * z).exp()).round() as u64;
    }
    let gc_pass = build_gc_distribution(&normal_hist);
    assert_eq!(gc_pass.mode, 50);
    assert!((gc_pass.stdev - 6.0).abs() < 0.25);
    assert!(gc_pass.deviation_pct < 5.0);
    assert_eq!(gc_pass.status, ModuleStatus::Pass);

    // Strongly bimodal GC (50% reads at 25% GC, 50% reads at 75% GC) -> FAIL (>30% deviation).
    let mut bimodal_hist = [0u64; 101];
    bimodal_hist[25] = 5000;
    bimodal_hist[75] = 5000;
    let gc_fail = build_gc_distribution(&bimodal_hist);
    assert!(gc_fail.deviation_pct > 30.0);
    assert_eq!(gc_fail.status, ModuleStatus::Fail);
}

#[test]
fn test_duplication_corrected_count_exact_identity() {
    // Verify fastqc_corrected_count matches direct FastQC product over 0..count_at_limit.
    let n = 5000u64;
    let l = 1000u64;
    for d in [1u64, 2, 3, 5, 10, 25] {
        let mut p_miss_direct = 1.0f64;
        for i in 0..l {
            p_miss_direct *= ((n - i - d) as f64) / ((n - i) as f64);
        }
        let expected = 100.0 / (1.0 - p_miss_direct);
        let actual = fastqc_corrected_count(l, n, d, 100);
        assert!(
            (actual - expected).abs() < 1e-6,
            "d={d}: actual={actual} expected={expected}"
        );
    }
}

#[test]
fn test_duplication_levels_unique_vs_duplicated() {
    // All unique reads -> 100% deduplicated -> PASS.
    let mut acc_uniq = QcAccumulator::new("uniq.fq");
    let qual = vec![b'I'; 50];
    for i in 0..200u32 {
        let mut seq = Vec::with_capacity(50);
        let mut v = i.wrapping_mul(2654435761) ^ 0x9e37_79b9;
        for _ in 0..50 {
            v = v.wrapping_mul(1664525).wrapping_add(1013904223);
            seq.push(b"ACGT"[((v >> 24) & 3) as usize]);
        }
        acc_uniq.process_record(FastqRef {
            header: b"@r",
            seq: &seq,
            qual: &qual,
        });
    }
    let rep_uniq = acc_uniq.finalize();
    assert!((rep_uniq.duplication.total_deduplicated_pct - 100.0).abs() < 1e-6);
    assert_eq!(rep_uniq.duplication.status, ModuleStatus::Pass);

    // 1000 identical copies of one sequence -> ~0.1% deduplicated -> FAIL.
    let mut acc_dup = QcAccumulator::new("dup.fq");
    let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC";
    for _ in 0..1000 {
        acc_dup.process_record(FastqRef {
            header: b"@r",
            seq,
            qual: &qual,
        });
    }
    let rep_dup = acc_dup.finalize();
    assert!(rep_dup.duplication.total_deduplicated_pct < 1.0);
    assert_eq!(rep_dup.duplication.status, ModuleStatus::Fail);
}

#[test]
fn test_overrepresented_and_contaminant_identification() {
    let truseq = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATG";
    let nextera = b"CTGTCTCTTATACACATCTCCGAGCCCACGAGACCTGTCTCTTATACACA";
    let polya = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    let polyg = b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG";

    assert!(identify_contaminant(truseq).contains("TruSeq"));
    assert!(identify_contaminant(nextera).contains("Nextera"));
    assert!(identify_contaminant(polya).contains("PolyA"));
    assert!(identify_contaminant(polyg).contains("PolyG"));

    // 1000 total reads: 20 TruSeq (2.0% -> FAIL), 5 Nextera (0.5%), 3 PolyG (0.3%), 972 unique.
    let mut acc = QcAccumulator::new("overrep.fq");
    let qual = vec![b'I'; 50];
    for _ in 0..20 {
        acc.process_record(FastqRef { header: b"@t", seq: truseq, qual: &qual });
    }
    for _ in 0..5 {
        acc.process_record(FastqRef { header: b"@n", seq: nextera, qual: &qual });
    }
    for _ in 0..3 {
        acc.process_record(FastqRef { header: b"@g", seq: polyg, qual: &qual });
    }
    for i in 0..972u32 {
        let mut seq = Vec::with_capacity(50);
        let mut v = i.wrapping_mul(1103515245).wrapping_add(12345);
        for _ in 0..50 {
            v = v.wrapping_mul(1664525).wrapping_add(1013904223);
            seq.push(b"ACGT"[((v >> 20) & 3) as usize]);
        }
        acc.process_record(FastqRef { header: b"@u", seq: &seq, qual: &qual });
    }
    let rep = acc.finalize();
    assert_eq!(rep.overrepresented.status, ModuleStatus::Fail);
    assert_eq!(rep.overrepresented.rows.len(), 3);
    assert_eq!(rep.overrepresented.rows[0].count, 20);
    assert!(rep.overrepresented.rows[0].possible_source.contains("TruSeq"));
    assert_eq!(rep.overrepresented.rows[1].count, 5);
    assert!(rep.overrepresented.rows[1].possible_source.contains("Nextera"));
    assert_eq!(rep.overrepresented.rows[2].count, 3);
    assert!(rep.overrepresented.rows[2].possible_source.contains("PolyG"));
}

#[test]
fn test_adapter_content_cumulative_and_thresholds() {
    // Verify all 6 adapter codes resolve accurately through the L1 prefilter.
    for (idx, a) in ADAPTERS.iter().enumerate() {
        assert_eq!(match_adapter_12mer(a.code), Some(idx));
    }

    // 100 reads of length 40:
    // - 8 reads have Illumina Universal Adapter starting at 0-based pos 10 (1-based pos 11)
    // - 5 reads have Illumina Universal Adapter starting at 0-based pos 20 (1-based pos 21)
    // Cumulative at pos 11 = 8%, at pos 21 = 13% -> FAIL (>10%).
    let mut acc = QcAccumulator::new("adap.fq");
    let qual = vec![b'I'; 40];
    let clean = b"ACGTACGTCTAGACGTACGTCTAGACGTACGTCTAGACGT";
    let mut r_p10 = *clean;
    r_p10[10..22].copy_from_slice(b"AGATCGGAAGAG");
    let mut r_p20 = *clean;
    r_p20[20..32].copy_from_slice(b"AGATCGGAAGAG");

    for _ in 0..8 {
        acc.process_record(FastqRef { header: b"@a", seq: &r_p10, qual: &qual });
    }
    for _ in 0..5 {
        acc.process_record(FastqRef { header: b"@b", seq: &r_p20, qual: &qual });
    }
    for _ in 0..87 {
        acc.process_record(FastqRef { header: b"@c", seq: clean, qual: &qual });
    }
    let rep = acc.finalize();
    assert_eq!(rep.adapter_content.status, ModuleStatus::Fail);
    assert!((rep.adapter_content.rows[9].pcts[0] - 0.0).abs() < 1e-6);
    assert!((rep.adapter_content.rows[10].pcts[0] - 8.0).abs() < 1e-6);
    assert!((rep.adapter_content.rows[20].pcts[0] - 13.0).abs() < 1e-6);
    assert!((rep.adapter_content.max_pct - 13.0).abs() < 1e-6);
}

#[test]
fn test_per_tile_illumina_vs_sra_skip() {
    assert_eq!(
        parse_illumina_tile(b"@NS500123:45:H7ABC:1:1101:2345:6789 1:N:0:ATCACG"),
        Some(1101)
    );
    assert_eq!(parse_illumina_tile(b"@SRR19116071.1 1 length=151"), None);
    assert_eq!(parse_illumina_tile(b"@ERR15799235.1/1"), None);

    // SRA headers -> Per tile cleanly skipped.
    let mut acc_sra = QcAccumulator::new("sra.fq");
    acc_sra.process_record(FastqRef {
        header: b"@SRR19116071.1 1 length=20",
        seq: b"ACGTACGTACGTACGTACGT",
        qual: b"IIIIIIIIIIIIIIIIIIII",
    });
    let rep_sra = acc_sra.finalize();
    assert_eq!(rep_sra.per_tile_quality.status, ModuleStatus::Skipped);
    assert!(!format_fastqc_data(&rep_sra).contains(">>Per tile sequence quality"));

    // Native Illumina headers with degraded tile 1102 (Q10 vs Q40 on tiles 1101, 1103) -> FAIL.
    let mut acc_ill = QcAccumulator::new("ill.fq");
    let seq = b"ACGTACGTACGTACGTACGT";
    let q_hi = [b'I'; 20]; // Q40
    let q_lo = [b'+'; 20]; // Q10
    for _ in 0..50 {
        acc_ill.process_record(FastqRef {
            header: b"@NS500:1:FC:1:1101:100:200 1:N:0:ACGT",
            seq,
            qual: &q_hi,
        });
        acc_ill.process_record(FastqRef {
            header: b"@NS500:1:FC:1:1103:100:200 1:N:0:ACGT",
            seq,
            qual: &q_hi,
        });
        acc_ill.process_record(FastqRef {
            header: b"@NS500:1:FC:1:1102:100:200 1:Y:0:ACGT",
            seq,
            qual: &q_lo,
        });
    }
    let rep_ill = acc_ill.finalize();
    assert_eq!(rep_ill.per_tile_quality.status, ModuleStatus::Fail);
    assert_eq!(rep_ill.per_tile_quality.tile_ids, vec![1101, 1102, 1103]);
    assert_eq!(rep_ill.basic_stats.poor_quality_sequences, 50);
    assert!(format_fastqc_data(&rep_ill).contains(">>Per tile sequence quality\tfail"));
}

#[test]
fn test_module_warn_and_fail_triggers() {
    // Low quality (Q15 -> median 15 < 20 -> FAIL), high N (30% N at pos 1 -> FAIL),
    // biased base content (100% A at pos 2 -> FAIL), variable lengths -> WARN.
    let mut acc = QcAccumulator::new("bad.fq");
    for i in 0..100 {
        let mut seq = if i % 2 == 0 {
            b"ACGTACGTACGTACGTACGT".to_vec()
        } else {
            b"ACGTACGTACGTACGT".to_vec()
        };
        if i < 30 {
            seq[0] = b'N';
        }
        seq[1] = b'A'; // 100% A at position 2 -> |A-T|=100 > 20 -> FAIL
        let qual = vec![33 + 15; seq.len()]; // Phred 15
        acc.process_record(FastqRef {
            header: b"@r",
            seq: &seq,
            qual: &qual,
        });
    }
    let rep = acc.finalize();
    assert_eq!(rep.per_base_quality.status, ModuleStatus::Fail);
    assert_eq!(rep.per_seq_quality.status, ModuleStatus::Fail);
    assert_eq!(rep.per_base_content.status, ModuleStatus::Fail);
    assert_eq!(rep.per_base_n.status, ModuleStatus::Fail);
    assert_eq!(rep.length_dist.status, ModuleStatus::Warn);
    assert_eq!(rep.basic_stats.min_length, 16);
    assert_eq!(rep.basic_stats.max_length, 20);
}

#[test]
fn test_interleaved_split_in_flight_parity_and_outputs() {
    let dir = make_temp_dir("interleaved");
    let r1_path = dir.join("sample_R1.fq");
    let r2_path = dir.join("sample_R2.fq");
    let inter_path = dir.join("sample_interleaved.fq");

    let mut r1_buf = String::new();
    let mut r2_buf = String::new();
    let mut inter_buf = String::new();

    for i in 0..250u32 {
        let h1 = format!("@READ.{i}/1\n");
        let h2 = format!("@READ.{i}/2\n");
        let s1 = format!("ACGTACGTACGT{:04}TTTTGGGGCCCCAAAA\n", i % 100)
            .replace(['0', '1', '2', '3', '4', '5', '6', '7', '8', '9'], "A");
        let s2 = "GGGCCCAAATTTGGGCCCAAATTTGGGCCCAA\n".to_string();
        let q1 = "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"; // Q40
        let q2 = "EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE\n"; // Q36
        r1_buf.push_str(&h1);
        r1_buf.push_str(&s1);
        r1_buf.push_str("+\n");
        r1_buf.push_str(q1);

        r2_buf.push_str(&h2);
        r2_buf.push_str(&s2);
        r2_buf.push_str("+\n");
        r2_buf.push_str(q2);

        inter_buf.push_str(&h1);
        inter_buf.push_str(&s1);
        inter_buf.push_str("+\n");
        inter_buf.push_str(q1);
        inter_buf.push_str(&h2);
        inter_buf.push_str(&s2);
        inter_buf.push_str("+\n");
        inter_buf.push_str(q2);
    }

    fs::write(&r1_path, &r1_buf).unwrap();
    fs::write(&r2_path, &r2_buf).unwrap();
    fs::write(&inter_path, &inter_buf).unwrap();

    let split1 = analyze_single_file(&r1_path, None).unwrap();
    let split2 = analyze_single_file(&r2_path, None).unwrap();

    // Verify both 1-thread and 2-thread interleaved pipelines match split files exactly.
    for threads in [1usize, 2usize] {
        let (int1, int2) = analyze_interleaved_file(
            &inter_path,
            "sample_R1.fq".to_string(),
            "sample_R2.fq".to_string(),
            threads,
            None,
        )
        .unwrap();

        assert_eq!(int1.basic_stats.total_sequences, split1.basic_stats.total_sequences);
        assert_eq!(int1.basic_stats.total_bases, split1.basic_stats.total_bases);
        assert!((int1.basic_stats.gc_pct - split1.basic_stats.gc_pct).abs() < 1e-9);
        assert!((int1.basic_stats.mean_q - split1.basic_stats.mean_q).abs() < 1e-9);

        assert_eq!(int2.basic_stats.total_sequences, split2.basic_stats.total_sequences);
        assert_eq!(int2.basic_stats.total_bases, split2.basic_stats.total_bases);
        assert!((int2.basic_stats.gc_pct - split2.basic_stats.gc_pct).abs() < 1e-9);
        assert!((int2.basic_stats.mean_q - split2.basic_stats.mean_q).abs() < 1e-9);
        assert_eq!(format_fastqc_data(&int1), format_fastqc_data(&split1));
        assert_eq!(format_fastqc_data(&int2), format_fastqc_data(&split2));
    }

    // Verify HTML, fastqc_data.txt, summary.txt, JSON, and valid ZIP output.
    let outdir = dir.join("out");
    write_report_outputs(&outdir, "sample_R1", &split1, true, true).unwrap();
    let html = fs::read_to_string(outdir.join("sample_R1_fastqc.html")).unwrap();
    assert!(html.contains("<svg "));
    assert!(html.contains("Per base sequence quality"));
    assert!(html.contains("Adapter Content"));
    assert!(!html.contains("<script"));
    assert!(!html.contains("https://"));
    assert!(!html.replace("http://www.w3.org/2000/svg", "").contains("http://"));

    let data = fs::read_to_string(outdir.join("sample_R1_fastqc/fastqc_data.txt")).unwrap();
    assert!(data.starts_with("##FastQC\t0.12.1\n"));
    assert!(data.contains(">>Basic Statistics\tpass"));
    assert!(data.contains(">>Adapter Content\t"));

    let summary = format_summary_txt(&split1);
    assert!(summary.contains("PASS\tBasic Statistics\tsample_R1.fq"));

    let json = format_summary_json(&split1);
    assert!(json.contains("\"total_sequences\": 250"));
    assert!(json.contains("\"q30_pct\": 100.0000"));

    // Verify ZIP archive integrity with system `unzip -t` when available.
    let zip_path = outdir.join("sample_R1_fastqc.zip");
    assert!(zip_path.exists());
    if let Ok(st) = Command::new("unzip").arg("-tq").arg(&zip_path).status() {
        assert!(st.success(), "unzip -tq failed on generated fastqc.zip");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_derive_stem_and_fastq_reader_crlf() {
    assert_eq!(derive_stem(std::path::Path::new("/a/b/foo_R1.fastq.gz")), "foo_R1");
    assert_eq!(derive_stem(std::path::Path::new("r1.fq.gz")), "r1");
    assert_eq!(derive_stem(std::path::Path::new("reads.fq")), "reads");

    // Verify CRLF line endings and no trailing newline at EOF.
    let payload = b"@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTGCA\r\n+\r\nEEEE";
    let mut reader = FastqReader::new(&payload[..]);
    let rec1 = reader.next_record().unwrap().unwrap();
    assert_eq!(rec1.header, b"@r1");
    assert_eq!(rec1.seq, b"ACGT");
    assert_eq!(rec1.qual, b"IIII");
    let rec2 = reader.next_record().unwrap().unwrap();
    assert_eq!(rec2.header, b"@r2");
    assert_eq!(rec2.seq, b"TGCA");
    assert_eq!(rec2.qual, b"EEEE");
    assert!(reader.next_record().unwrap().is_none());

    // Render HTML for minimal report without panicking.
    let mut acc = QcAccumulator::new("mini.fq");
    acc.process_record(FastqRef { header: b"@r1", seq: b"ACGT", qual: b"IIII" });
    let rep = acc.finalize();
    let html = render_html_report(&rep);
    assert!(html.contains("<!DOCTYPE html>"));
}

#[test]
fn test_gzip_streaming_input() {
    let dir = make_temp_dir("gzip");
    let plain_path = dir.join("reads.fq");
    let gz_path = dir.join("reads.fq.gz");
    let mut content = String::new();
    for i in 0..100u32 {
        content.push_str(&format!(
            "@r{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    fs::write(&plain_path, &content).unwrap();

    let status = Command::new("gzip")
        .arg("-c")
        .arg(&plain_path)
        .output()
        .expect("gzip command required");
    assert!(status.status.success());
    fs::write(&gz_path, &status.stdout).unwrap();

    let r_plain = analyze_single_file(&plain_path, None).unwrap();
    let r_gz = analyze_single_file(&gz_path, None).unwrap();
    assert_eq!(r_gz.basic_stats.total_sequences, 100);
    assert_eq!(r_gz.basic_stats.total_bases, r_plain.basic_stats.total_bases);
    assert!((r_gz.basic_stats.gc_pct - r_plain.basic_stats.gc_pct).abs() < 1e-9);
    assert!((r_gz.basic_stats.mean_q - r_plain.basic_stats.mean_q).abs() < 1e-9);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_duplication_above_100k_bloom_path() {
    // Feed 105,000 reads: 100,000 unique + 5,000 duplicates of the first 5,000 sequences.
    // Exercises the post-limit Bloom filter acceleration path and FastQC extrapolation.
    let mut acc = QcAccumulator::new("bloom.fq");
    let qual = [b'I'; 32];
    let make_seq = |idx: u32| -> [u8; 32] {
        let mut s = [b'A'; 32];
        let mut x = idx;
        for b in &mut s {
            *b = b"ACGT"[(x & 3) as usize];
            x = x.wrapping_mul(1664525).wrapping_add(1013904223) ^ (x >> 7);
        }
        s
    };

    for i in 0..100_000u32 {
        let s = make_seq(i);
        acc.process_record(FastqRef { header: b"@r", seq: &s, qual: &qual });
    }
    for i in 0..5_000u32 {
        let s = make_seq(i);
        acc.process_record(FastqRef { header: b"@r", seq: &s, qual: &qual });
    }
    let rep = acc.finalize();
    assert_eq!(rep.basic_stats.total_sequences, 105_000);
    // All 5,000 duplicates must be caught (zero false negatives from Bloom filter).
    // True deduplicated fraction = 100,000 / 105,000 = 95.24%; corrected estimate stays in 90..98%.
    assert!(
        rep.duplication.total_deduplicated_pct > 90.0
            && rep.duplication.total_deduplicated_pct < 98.0,
        "unexpected dedup pct: {}",
        rep.duplication.total_deduplicated_pct
    );
    assert_eq!(rep.duplication.status, ModuleStatus::Pass);
}

#[test]
fn test_phred64_auto_detection() {
    // ASCII 'h' = 104 -> Phred+64 score 40 (`Illumina 1.5`).
    let mut acc = QcAccumulator::new("phred64.fq");
    let seq = b"ACGTACGTACGTACGTACGT";
    let qual = [b'h'; 20];
    for _ in 0..50 {
        acc.process_record(FastqRef { header: b"@r", seq, qual: &qual });
    }
    let rep = acc.finalize();
    assert_eq!(rep.basic_stats.encoding, "Illumina 1.5");
    assert!((rep.basic_stats.mean_q - 40.0).abs() < 1e-6);
    assert_eq!(rep.per_base_quality.status, ModuleStatus::Pass);
}
