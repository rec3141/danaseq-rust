//! Comprehensive unit & integration tests for fastqc-rs.

use std::fs;
use std::process::Command;

use crate::adapters::{identify_contaminant, match_adapter_12mer, ADAPTERS};
use crate::fastq::{FastqReader, FastqRef};
use crate::html::render_html_report;
use crate::stats::{
    build_gc_distribution, compute_gc_claimed, compute_hist_quartiles, fastqc_corrected_count,
    make_base_groups, parse_illumina_tile, GroupingMode, ModuleStatus, QcAccumulator, PHRED_BINS,
};
use crate::text_out::{
    format_fastqc_data, format_summary_json, format_summary_txt, format_total_bases,
};
use crate::{
    analyze_interleaved_file, analyze_single_file, analyze_single_file_with_grouping, derive_stem,
    write_report_outputs,
};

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
    // FastQC floor percentile ranks: [10, 20, 30, 40] -> mean=25, median=20 (rank 2), q10=10, q25=10, q75=30, q90=30.
    let mut hist = [0u64; PHRED_BINS];
    hist[10] = 1;
    hist[20] = 1;
    hist[30] = 1;
    hist[40] = 1;
    let q = compute_hist_quartiles(&hist);
    assert_eq!(q.count, 4);
    assert!((q.mean - 25.0).abs() < 1e-9);
    assert_eq!(q.median, 20.0);
    assert_eq!(q.p10, 10.0);
    assert_eq!(q.lower_quartile, 10.0);
    assert_eq!(q.upper_quartile, 30.0);
    assert_eq!(q.p90, 30.0);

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

    // Floor rank check on 2999 reads: 25% rank = floor(2999 * 25 / 100) = 749 -> Q18.
    let mut h3 = [0u64; PHRED_BINS];
    h3[18] = 749;
    h3[19] = 2250;
    let q3 = compute_hist_quartiles(&h3);
    assert_eq!(q3.lower_quartile, 18.0);
}

#[test]
fn test_gc_theoretical_curve_pass_and_fail() {
    // Unimodal Gaussian centered at 50% GC with SD=6 -> PASS.
    let mut normal_hist = [0.0f64; 101];
    for gc in 0..=100 {
        let z = (gc as f64 - 50.0) / 6.0;
        normal_hist[gc] = (10_000.0 * (-0.5 * z * z).exp()).round();
    }
    let gc_pass = build_gc_distribution(&normal_hist);
    assert_eq!(gc_pass.mode, 50);
    assert!((gc_pass.stdev - 6.0).abs() < 0.25);
    assert!(gc_pass.deviation_pct < 5.0);
    assert_eq!(gc_pass.status, ModuleStatus::Pass);

    // Strongly bimodal GC (50% reads at 25% GC, 50% reads at 75% GC) -> FAIL (>30% deviation).
    let mut bimodal_hist = [0.0f64; 101];
    bimodal_hist[25] = 5000.0;
    bimodal_hist[75] = 5000.0;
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

#[test]
fn test_gc_model_random_short_reads_pass_and_exact_claim_counts() {
    // Verify binary-search claim counts match brute-force sweep on L=2000.
    let claimed_fast = compute_gc_claimed(2000);
    let mut claimed_ref = [0u32; 101];
    for c in 0..=2000usize {
        let lo = (((c as f64 - 0.5).max(0.0) * 100.0) / 2000.0).round() as usize;
        let hi = (((c as f64 + 0.5).min(2000.0) * 100.0) / 2000.0).round() as usize;
        for p in lo..=hi {
            claimed_ref[p] += 1;
        }
    }
    assert_eq!(claimed_fast, claimed_ref);

    // 5000 uniform random ACGT reads of length 75 bp and 36 bp must both PASS GC content.
    for read_len in [75usize, 36usize] {
        let mut acc = QcAccumulator::new(format!("rand_{read_len}.fq"));
        let qual = vec![b'I'; read_len];
        let mut state: u64 = 0x1234_5678_9abc_def0 ^ (read_len as u64);
        for _ in 0..5000 {
            let mut seq = Vec::with_capacity(read_len);
            for _ in 0..read_len {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                seq.push(b"ACGT"[((state >> 32) & 3) as usize]);
            }
            acc.process_record(FastqRef {
                header: b"@r",
                seq: &seq,
                qual: &qual,
            });
        }
        let rep = acc.finalize();
        assert_eq!(
            rep.per_seq_gc.status,
            ModuleStatus::Pass,
            "len={read_len} gave {:?} with deviation={:.2}%",
            rep.per_seq_gc.status,
            rep.per_seq_gc.deviation_pct
        );
        assert!(
            rep.per_seq_gc.deviation_pct < 15.0,
            "len={read_len} deviation={:.2}%",
            rep.per_seq_gc.deviation_pct
        );
    }
}

#[test]
fn test_per_seq_quality_truncation_and_inclusive_thresholds() {
    // All Q27 -> WARN (mode <= 27).
    let mut acc_q27 = QcAccumulator::new("q27.fq");
    let seq = [b'A'; 50];
    let q27 = [33 + 27; 50];
    for _ in 0..100 {
        acc_q27.process_record(FastqRef { header: b"@r", seq: &seq, qual: &q27 });
    }
    let rep_q27 = acc_q27.finalize();
    assert_eq!(rep_q27.per_seq_quality.mode, 27);
    assert_eq!(rep_q27.per_seq_quality.status, ModuleStatus::Warn);

    // All Q20 -> FAIL (mode <= 20).
    let mut acc_q20 = QcAccumulator::new("q20.fq");
    let q20 = [33 + 20; 50];
    for _ in 0..100 {
        acc_q20.process_record(FastqRef { header: b"@r", seq: &seq, qual: &q20 });
    }
    let rep_q20 = acc_q20.finalize();
    assert_eq!(rep_q20.per_seq_quality.mode, 20);
    assert_eq!(rep_q20.per_seq_quality.status, ModuleStatus::Fail);

    // Fractional mean 27.8 truncates to bin 27 (not rounded to 28) -> WARN.
    let mut acc_trunc = QcAccumulator::new("trunc.fq");
    let mut q_mix = [33 + 28; 50];
    for b in &mut q_mix[..10] {
        *b = 33 + 27; // mean = (10*27 + 40*28) / 50 = 27.8 -> floor 27
    }
    for _ in 0..50 {
        acc_trunc.process_record(FastqRef { header: b"@r", seq: &seq, qual: &q_mix });
    }
    let rep_trunc = acc_trunc.finalize();
    assert_eq!(rep_trunc.per_seq_quality.mode, 27);
    assert_eq!(rep_trunc.per_seq_quality.status, ModuleStatus::Warn);
}

#[test]
fn test_base_grouping_long_reads_and_nogroup() {
    // FastQC linear base groups for 300 kb read must have < 75 groups.
    let g300k = make_base_groups(300_000, GroupingMode::Linear);
    assert!(g300k.len() < 75, "expected <75 groups, got {}", g300k.len());
    assert_eq!(g300k[0].label(), "1");
    assert_eq!(g300k[8].label(), "9");
    assert_eq!(g300k[9].label(), "10-4999");
    assert_eq!(g300k.last().unwrap().upper, 300_000);

    // Run on a synthetic long-read FASTQ (one 120 kb read + 20 reads of 2 kb).
    let dir = make_temp_dir("long_read_grouping");
    let fq = dir.join("long.fq");
    let mut payload = String::new();
    let long_seq = "ACGT".repeat(30_000); // 120,000 bp
    let long_qual = "I".repeat(120_000);
    payload.push_str("@long0\n");
    payload.push_str(&long_seq);
    payload.push_str("\n+\n");
    payload.push_str(&long_qual);
    payload.push('\n');
    let short_seq = "ACGT".repeat(500); // 2,000 bp
    let short_qual = "I".repeat(2_000);
    for i in 0..20 {
        payload.push_str(&format!("@short{i}\n{short_seq}\n+\n{short_qual}\n"));
    }
    fs::write(&fq, payload).unwrap();

    let rep_grouped = analyze_single_file_with_grouping(&fq, None, GroupingMode::Linear).unwrap();
    assert!(rep_grouped.per_base_quality.rows.len() < 75);
    assert!(rep_grouped.per_base_content.rows.len() < 75);
    assert!(rep_grouped.per_base_n.rows.len() < 75);
    assert!(rep_grouped.adapter_content.rows.len() < 75);
    assert!(rep_grouped.length_dist.rows.len() <= 55);
    let data_txt = format_fastqc_data(&rep_grouped);
    let html_str = render_html_report(&rep_grouped);
    assert!(data_txt.len() < 64 * 1024, "grouped fastqc_data.txt too large: {}", data_txt.len());
    assert!(html_str.len() < 128 * 1024, "grouped HTML too large: {}", html_str.len());

    // Ungrouped mode on 100 bp reads emits 100 per-base rows, whereas grouped mode emits <= 74.
    let fq100 = dir.join("len100.fq");
    let seq100 = "ACGT".repeat(25);
    let qual100 = "I".repeat(100);
    fs::write(&fq100, format!("@r1\n{seq100}\n+\n{qual100}\n")).unwrap();
    let rep_g = analyze_single_file_with_grouping(&fq100, None, GroupingMode::Linear).unwrap();
    let rep_u = analyze_single_file_with_grouping(&fq100, None, GroupingMode::Ungrouped).unwrap();
    assert_eq!(rep_u.per_base_quality.rows.len(), 100);
    assert!(rep_g.per_base_quality.rows.len() < 75);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_fastqc_012_formatting_spec_parity() {
    // Total Bases truncation without trailing .0.
    assert_eq!(format_total_bases(80), "80 bp");
    assert_eq!(format_total_bases(240_000), "240 kbp");
    assert_eq!(format_total_bases(434_789), "434.7 kbp");
    assert_eq!(format_total_bases(1_050_000), "1 Mbp");
    assert_eq!(format_total_bases(2_390_000_000), "2.3 Gbp");

    // %GC truncation: 54.84% (5484 GC out of 10000) -> integer 54 (not rounded 55).
    let mut acc = QcAccumulator::new("gc_trunc.fq");
    let mut seq = vec![b'G'; 5484];
    seq.extend(vec![b'A'; 4516]);
    let qual = vec![b'I'; 10_000];
    acc.process_record(FastqRef { header: b"@r", seq: &seq, qual: &qual });
    let rep = acc.finalize();
    assert_eq!(rep.basic_stats.gc_pct_rounded, 54);
    let txt = format_fastqc_data(&rep);
    assert!(txt.contains("%GC\t54\n"));
    // FastQC 0.12.1 two-column duplication header.
    assert!(txt.contains("#Duplication Level\tPercentage of total\n"));
    assert!(!txt.contains("Percentage of deduplicated"));
}

#[test]
fn test_sparse_only_lengths_do_not_panic() {
    // Both lengths exceed LEN_HIST_DIRECT_LIMIT so the dense length histogram stays empty.
    let mut acc = QcAccumulator::new("huge.fq");
    for len in [5_000usize, 300_000usize] {
        let seq = vec![b'A'; len];
        let qual = vec![b'I'; len];
        acc.process_record(FastqRef {
            header: b"@r",
            seq: &seq,
            qual: &qual,
        });
    }
    let rep = acc.finalize();
    assert_eq!(rep.basic_stats.total_sequences, 2);
    assert_eq!(rep.basic_stats.min_length, 5_000);
    assert_eq!(rep.basic_stats.max_length, 300_000);
    let total_counted: u64 = rep.length_dist.rows.iter().map(|(_, c)| *c).sum();
    assert_eq!(total_counted, 2);
}

#[test]
fn test_coarse_bucket_position_weighting_and_json_labels() {
    // 10 reads of 10,099 Q40 bases followed by a single Q0 final base (length 10,100).
    let mut acc = QcAccumulator::new("tail.fq");
    let seq = vec![b'A'; 10_100];
    let mut qual = vec![b'I'; 10_100]; // 'I' = 73 -> Phred 40
    qual[10_099] = b'!'; // '!' = 33 -> Phred 0
    for _ in 0..10 {
        acc.process_record(FastqRef {
            header: b"@r",
            seq: &seq,
            qual: &qual,
        });
    }
    let rep = acc.finalize();
    let last = rep.per_base_quality.rows.last().unwrap();
    assert_eq!(last.base, "10000-10100");
    let expected = (100.0 * 40.0 + 1.0 * 0.0) / 101.0;
    assert!(
        (last.mean - expected).abs() < 1e-3,
        "expected weighted mean {expected:.4}, got {:.4}",
        last.mean
    );
    assert!(
        (last.median - expected).abs() < 1e-3,
        "expected weighted median {expected:.4}, got {:.4}",
        last.median
    );
    assert_eq!(rep.per_base_quality.status, ModuleStatus::Pass);

    // JSON summary includes per_base_labels aligned with per_base_mean_q.
    let json = format_summary_json(&rep);
    assert!(json.contains("\"per_base_labels\": [\"1\","));
    assert!(json.contains("\"10000-10100\"]"));
}

#[test]
fn test_validate_output_stems_rejects_same_stem_collision() {
    use crate::{validate_output_stems, CliConfig};
    use std::path::PathBuf;
    let cfg = CliConfig {
        inputs: vec![PathBuf::from("foo/reads.fq"), PathBuf::from("bar/reads.fq")],
        outdir: PathBuf::from("collision"),
        threads: 1,
        interleaved: false,
        prefix: None,
        json_out: None,
        extract: true,
        write_zip: true,
        grouping: GroupingMode::Linear,
        max_reads: None,
        quiet: true,
    };
    let err = validate_output_stems(&cfg).unwrap_err();
    assert!(err.contains("reads"), "unexpected error: {err}");

    // Interleaved mode with --prefix and two inputs collides on `<prefix>.r1`.
    let cfg_inter = CliConfig {
        inputs: vec![PathBuf::from("a.fq"), PathBuf::from("b.fq")],
        outdir: PathBuf::from("collision"),
        threads: 2,
        interleaved: true,
        prefix: Some("dup".to_string()),
        json_out: None,
        extract: true,
        write_zip: true,
        grouping: GroupingMode::Linear,
        max_reads: None,
        quiet: true,
    };
    let err_i = validate_output_stems(&cfg_inter).unwrap_err();
    assert!(err_i.contains("dup.r1"), "unexpected error: {err_i}");

    // Distinct stems pass cleanly.
    let cfg_ok = CliConfig {
        inputs: vec![PathBuf::from("foo/a.fq"), PathBuf::from("bar/b.fq")],
        outdir: PathBuf::from("ok"),
        threads: 2,
        interleaved: false,
        prefix: None,
        json_out: None,
        extract: true,
        write_zip: true,
        grouping: GroupingMode::Linear,
        max_reads: None,
        quiet: true,
    };
    assert!(validate_output_stems(&cfg_ok).is_ok());
}
