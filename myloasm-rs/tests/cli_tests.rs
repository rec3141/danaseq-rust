use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use myloasm_rs::io::load_reads;
use myloasm_rs::{run_pipeline, AssemblyConfig};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "myloasm_rs_cli_test_{}_{}_{}",
        tag,
        std::process::id(),
        id
    ));
    let _ = fs::create_dir_all(&p);
    p
}

#[test]
fn test_malformed_fastq_rejected() {
    let dir = temp_dir("bad_fq");

    // 1. Quality length mismatch on second record (4 bp seq, 1 char qual).
    let mismatch_fq = dir.join("mismatch.fq");
    fs::write(&mismatch_fq, "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nI\n").unwrap();
    let err = load_reads(&mismatch_fq, 1).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 2. Record ending immediately after '+' separator line.
    let trunc_qual_fq = dir.join("trunc_qual.fq");
    fs::write(&trunc_qual_fq, "@r1\nACGT\n+\n").unwrap();
    let err = load_reads(&trunc_qual_fq, 1).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

    // 3. Record truncated after header line.
    let trunc_seq_fq = dir.join("trunc_seq.fq");
    fs::write(&trunc_seq_fq, "@r1\n").unwrap();
    let err = load_reads(&trunc_seq_fq, 1).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

    // 4. Invalid separator line not starting with '+'.
    let bad_sep_fq = dir.join("bad_sep.fq");
    fs::write(&bad_sep_fq, "@r1\nACGT\n-\nIIII\n").unwrap();
    let err = load_reads(&bad_sep_fq, 1).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 5. Invalid second header not starting with '@'.
    let bad_hdr_fq = dir.join("bad_hdr.fq");
    fs::write(&bad_hdr_fq, "@r1\nACGT\n+\nIIII\n>r2\nTGCA\n+\nIIII\n").unwrap();
    let err = load_reads(&bad_hdr_fq, 1).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 6. Valid two-record control succeeds.
    let ok_fq = dir.join("ok.fq");
    fs::write(&ok_fq, "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n").unwrap();
    let (reads, total) = load_reads(&ok_fq, 1).unwrap();
    assert_eq!(total, 2);
    assert_eq!(reads.len(), 2);

    // 7. CLI rejects malformed FASTQ inputs with nonzero exit status.
    let bin = env!("CARGO_BIN_EXE_myloasm-rs");
    for bad in [&mismatch_fq, &trunc_qual_fq] {
        let out_dir = dir.join("cli_out");
        let out = Command::new(bin)
            .args(["--in", bad.to_str().unwrap(), "-o", out_dir.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(!out.status.success(), "CLI must reject {}", bad.display());
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_nonfinite_cli_values_rejected_and_valid_json_emitted() {
    let dir = temp_dir("cli_floats");
    let dummy_fa = dir.join("dummy.fa");
    fs::write(&dummy_fa, ">r1\nACGTACGT\n").unwrap();

    // Library API rejects nonfinite min_id and contain_id before creating output.
    let bad_cfg = AssemblyConfig {
        min_id: f32::INFINITY,
        ..Default::default()
    };
    let err = run_pipeline(&dummy_fa, dir.join("lib_out"), &bad_cfg).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);

    let bin = env!("CARGO_BIN_EXE_myloasm-rs");

    // Nonfinite and out-of-range CLI values fail with exit code 2 and write no stats JSON.
    for (flag, val) in [
        ("--min-id", "inf"),
        ("--min-id", "-inf"),
        ("--min-id", "NaN"),
        ("--min-id", "1.5"),
        ("--min-id", "-0.1"),
        ("--contain-id", "inf"),
        ("--contain-id", "NaN"),
    ] {
        let out_dir = dir.join(format!("out_{}_{}", flag.trim_start_matches('-'), val));
        let stats_path = dir.join(format!("stats_{}_{}.json", flag.trim_start_matches('-'), val));
        let out = Command::new(bin)
            .args([
                "--in",
                dummy_fa.to_str().unwrap(),
                "-o",
                out_dir.to_str().unwrap(),
                flag,
                val,
                "--stats",
                stats_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            out.status.code(),
            Some(2),
            "expected exit 2 for {flag} {val}"
        );
        assert!(
            !stats_path.exists(),
            "stats JSON must not be written for invalid {flag} {val}"
        );
    }

    // Finite control succeeds and writes valid JSON with inherited contain_id == 0.99.
    let ok_out = dir.join("out_ok");
    let ok_stats = dir.join("ok.json");
    let out = Command::new(bin)
        .args([
            "--in",
            dummy_fa.to_str().unwrap(),
            "-o",
            ok_out.to_str().unwrap(),
            "--min-id",
            "0.99",
            "--stats",
            ok_stats.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "finite control must succeed");
    let json = fs::read_to_string(&ok_stats).unwrap();
    assert!(json.contains("\"min_id\": 0.99"));
    assert!(json.contains("\"contain_id\": 0.99"));
    assert!(!json.contains(": inf") && !json.contains(": -inf") && !json.contains(": NaN"));

    let _ = fs::remove_dir_all(&dir);
}
