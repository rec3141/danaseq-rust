//! Regression tests for stage directory cleanup, boolean gating of optional
//! downstream flags, and failure trace persistence in `danaseq-rs mag-run`.

use std::fs;
use std::os::unix::fs::{symlink, PermissionsExt};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn unique_dir(label: &str) -> PathBuf {
    let n = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("danaseq_{}_{}_{}", label, std::process::id(), n));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn write_fake_tool(root: &Path, name: &str, body: &str) {
    let path = root.join(name).join("target/release").join(name);
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(&path, body).unwrap();
    fs::set_permissions(&path, fs::Permissions::from_mode(0o700)).unwrap();
}

#[test]
fn rerun_cleans_stage_dirs_and_gates_optional_flags_on_current_run() {
    let root = unique_dir("rerun_clean");
    let outdir = root.join("out");

    // Pre-populate stale files from a simulated prior run across stages.
    fs::create_dir_all(outdir.join("01_eukscreen/split")).unwrap();
    fs::write(outdir.join("01_eukscreen/split/prok.fa"), ">stale\nAAAA\n").unwrap();
    fs::create_dir_all(outdir.join("03_hmmscan")).unwrap();
    fs::write(outdir.join("03_hmmscan/markers.tbl"), "stale tblout\n").unwrap();
    fs::create_dir_all(outdir.join("04_binners")).unwrap();
    fs::write(outdir.join("04_binners/semibin_rs.tsv"), "contig_1\tstale_bin\n").unwrap();
    fs::write(outdir.join("04_binners/maxbin_rs.tsv"), "contig_1\tstale_maxbin\n").unwrap();
    fs::create_dir_all(outdir.join("07_qc/checkm_rs")).unwrap();
    fs::write(
        outdir.join("07_qc/checkm_rs/quality_report.tsv"),
        "Name\tCompleteness\tContamination\nbin1\t99\t0\n",
    )
    .unwrap();

    // Fake tools:
    // - eukscreen-rs succeeds WITHOUT creating split/prok.fa
    // - orfcall-rs records its CLI args and creates proteins.faa / genes.gff3
    // - metabat-rs produces 1 binned contig; semibin-rs & comebin-rs produce empty TSVs
    // - nclb-peel-rs copies input bins to output
    // - binette-rs & magscot-rs produce empty consensus TSVs (0 bins -> Stage 7 skipped)
    // - bgc-defense-rs & vizprep-rs record their CLI args
    write_fake_tool(&root, "eukscreen-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(
        &root,
        "orfcall-rs",
        "#!/bin/sh\n\
         printf '%s\\n' \"$@\" > orfcall.args\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -a) shift; printf '>c1_1\\nM*\\n' > \"$1\" ;;\n\
             -o) shift; printf '##gff-version 3\\n' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "hmmscan-rs", "#!/bin/sh\nexit 99\n");
    write_fake_tool(
        &root,
        "metabat-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; printf 'c1\\tbin1\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "semibin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"--out\" ]; then shift; : > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "comebin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; : > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "nclb-peel-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; printf 'c1\\tbin1\\n' > \"$1\" ;;\n\
             --report) shift; printf '{}' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "binette-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             --out) shift; : > \"$1\" ;;\n\
             --summary-tsv) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "magscot-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; : > \"$1\" ;;\n\
             --summary) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "checkm-rs", "#!/bin/sh\nexit 98\n");
    write_fake_tool(&root, "rrna-sort-rs", "#!/bin/sh\nexit 97\n");
    write_fake_tool(&root, "mge-scan-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(
        &root,
        "bgc-defense-rs",
        "#!/bin/sh\nprintf '%s\\n' \"$@\" > bgc.args\n",
    );
    write_fake_tool(
        &root,
        "vizprep-rs",
        "#!/bin/sh\nprintf '%s\\n' \"$@\" > viz.args\n",
    );

    fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
    fs::write(
        root.join("depths.tsv"),
        "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
    )
    .unwrap();
    fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "input.fa",
            "--depths",
            "depths.tsv",
            "--markers",
            "pre_markers.json",
            "--filter-euk",
            "--outdir",
            "out",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "pipeline failed: {stderr}");

    // Stale files must have been removed/replaced before their stages ran.
    assert!(!outdir.join("01_eukscreen/split/prok.fa").exists());
    assert!(!outdir.join("03_hmmscan/markers.tbl").exists());
    assert!(!outdir.join("04_binners/maxbin_rs.tsv").exists());
    assert_eq!(
        fs::read_to_string(outdir.join("04_binners/semibin_rs.tsv")).unwrap(),
        ""
    );
    assert!(!outdir.join("07_qc/checkm_rs/quality_report.tsv").exists());

    // orfcall-rs must receive input.fa (not stale prok.fa).
    let orf_args = fs::read_to_string(root.join("orfcall.args")).unwrap();
    let orf_lines: Vec<&str> = orf_args.lines().collect();
    assert!(orf_lines.windows(2).any(|w| w == ["-i", "input.fa"]), "{orf_args}");

    // bgc-defense-rs must NOT receive --hmm when --markers was used.
    let bgc_args = fs::read_to_string(root.join("bgc.args")).unwrap();
    assert!(!bgc_args.lines().any(|l| l == "--hmm"), "unexpected --hmm in {bgc_args}");

    // vizprep-rs must NOT receive --checkm2 when Stage 7 did not run.
    let viz_args = fs::read_to_string(root.join("viz.args")).unwrap();
    assert!(
        !viz_args.lines().any(|l| l == "--checkm2"),
        "unexpected --checkm2 in {viz_args}"
    );

    // pipeline_trace.json must report ok status and only metabat_rs (not stale semibin_rs).
    let trace = fs::read_to_string(outdir.join("pipeline_trace.json")).unwrap();
    assert!(trace.contains("\"status\": \"ok\""), "{trace}");
    assert!(trace.contains("\"failed_stage\": null"), "{trace}");
    assert!(trace.contains("\"binners_used\": [\"metabat_rs\"]"), "{trace}");

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn failed_stage_overwrites_stale_ok_trace_with_failed_status() {
    let root = unique_dir("failed_trace");
    let outdir = root.join("out");
    fs::create_dir_all(&outdir).unwrap();

    // Plant a stale successful pipeline_trace.json from a prior run.
    let trace_path = outdir.join("pipeline_trace.json");
    fs::write(
        &trace_path,
        "{\n  \"pipeline\": \"danaseq-rs mag-run\",\n  \"status\": \"ok\",\n  \"stale\": true\n}\n",
    )
    .unwrap();

    for tool in [
        "eukscreen-rs",
        "orfcall-rs",
        "hmmscan-rs",
        "metabat-rs",
        "semibin-rs",
        "comebin-rs",
        "nclb-peel-rs",
        "binette-rs",
        "magscot-rs",
        "checkm-rs",
        "rrna-sort-rs",
        "mge-scan-rs",
        "bgc-defense-rs",
        "vizprep-rs",
    ] {
        let script = match tool {
            "eukscreen-rs" => "#!/bin/sh\nexit 0\n",
            "orfcall-rs" => "#!/bin/sh\necho 'simulated orfcall failure' >&2\nexit 43\n",
            _ => "#!/bin/sh\nexit 44\n",
        };
        write_fake_tool(&root, tool, script);
    }

    fs::write(root.join("input.fa"), ">c1\nACGTACGT\n").unwrap();
    fs::write(root.join("depths.tsv"), "").unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "input.fa",
            "--depths",
            "depths.tsv",
            "--outdir",
            "out",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!output.status.success(), "expected pipeline to fail");

    let trace = fs::read_to_string(&trace_path).expect("pipeline_trace.json must exist on failure");
    assert!(!trace.contains("\"stale\": true"), "stale trace survived: {trace}");
    assert!(trace.contains("  \"status\": \"failed\","), "{trace}");
    assert!(trace.contains("  \"failed_stage\": \"02_orfcall\","), "{trace}");
    assert!(trace.contains("exit code 43"), "{trace}");
    assert!(trace.contains("\"name\": \"01_eukscreen\""), "{trace}");
    assert!(trace.contains("\"name\": \"02_orfcall\""), "{trace}");
    assert!(trace.contains("\"exit_code\": 43"), "{trace}");

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn post_peel_empty_binner_is_omitted_from_trace_binners_used() {
    let root = unique_dir("peel_drop");
    let outdir = root.join("out");

    write_fake_tool(&root, "eukscreen-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(
        &root,
        "orfcall-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -a) shift; printf '>c1_1\\nM*\\n' > \"$1\" ;;\n\
             -o) shift; printf '##gff-version 3\\n' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "hmmscan-rs", "#!/bin/sh\nexit 0\n");
    // Both metabat-rs and semibin-rs produce binned contigs before peeling.
    write_fake_tool(
        &root,
        "metabat-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; printf 'c1\\tbin1\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "semibin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"--out\" ]; then shift; printf 'c1\\tbin2\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "comebin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; : > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    // nclb-peel-rs keeps metabat_rs contigs, but peels semibin_rs down to 0 contigs.
    write_fake_tool(
        &root,
        "nclb-peel-rs",
        "#!/bin/sh\n\
         out=''\n\
         rep=''\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; out=\"$1\" ;;\n\
             --report) shift; rep=\"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n\
         printf '{}' > \"$rep\"\n\
         case \"$out\" in\n\
           *metabat_rs_peeled.tsv) printf 'c1\\tbin1\\n' > \"$out\" ;;\n\
           *) : > \"$out\" ;;\n\
         esac\n",
    );
    write_fake_tool(
        &root,
        "binette-rs",
        "#!/bin/sh\n\
         printf '%s\\n' \"$@\" > binette.args\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             --out) shift; : > \"$1\" ;;\n\
             --summary-tsv) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "magscot-rs",
        "#!/bin/sh\n\
         printf '%s\\n' \"$@\" > magscot.args\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; : > \"$1\" ;;\n\
             --summary) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "checkm-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "rrna-sort-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "mge-scan-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "bgc-defense-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "vizprep-rs", "#!/bin/sh\nexit 0\n");

    fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
    fs::write(
        root.join("depths.tsv"),
        "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
    )
    .unwrap();
    fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "input.fa",
            "--depths",
            "depths.tsv",
            "--markers",
            "pre_markers.json",
            "--outdir",
            "out",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "pipeline failed: {stderr}");

    // Consensus tools received only metabat_rs (semibin_rs peeled to empty).
    let magscot_args = fs::read_to_string(root.join("magscot.args")).unwrap();
    assert!(magscot_args.contains("metabat_rs="), "{magscot_args}");
    assert!(!magscot_args.contains("semibin_rs="), "{magscot_args}");

    // pipeline_trace.json must reflect post-peel binners_used accurately.
    let trace = fs::read_to_string(outdir.join("pipeline_trace.json")).unwrap();
    assert!(
        trace.contains("\"binners_used\": [\"metabat_rs\"]"),
        "expected only post-peel surviving binner metabat_rs in trace:\n{trace}"
    );
    assert!(
        !trace.contains("\"binners_used\": [\"metabat_rs\", \"semibin_rs\"]"),
        "dropped empty-peel binner must not appear in binners_used:\n{trace}"
    );

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn bin_specs_use_repeated_flags_support_equals_and_validate_commas_and_bams() {
    let root = unique_dir("bins_special_chars");

    write_fake_tool(
        &root,
        "covdepth-rs",
        "#!/bin/sh\n\
         printf '%s\\n' \"$@\" > covdepth.args\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; printf 'contigName\\tcontigLen\\ttotalAvgDepth\\ts1.bam\\ts1.bam-var\\nc1\\t12\\t10.0\\t10.0\\t0.0\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "eukscreen-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(
        &root,
        "orfcall-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -a) shift; printf '>c1_1\\nM*\\n' > \"$1\" ;;\n\
             -o) shift; printf '##gff-version 3\\n' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "hmmscan-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(
        &root,
        "metabat-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; printf 'c1\\tbin1\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "semibin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"--out\" ]; then shift; printf 'c1\\tbin2\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "comebin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; : > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "nclb-peel-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; printf 'c1\\tbin1\\n' > \"$1\" ;;\n\
             --report) shift; printf '{}' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "binette-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             --out) shift; : > \"$1\" ;;\n\
             --summary-tsv) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        &root,
        "magscot-rs",
        "#!/bin/sh\n\
         printf '%s\\n' \"$@\" > magscot.args\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; : > \"$1\" ;;\n\
             --summary) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(&root, "checkm-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "rrna-sort-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "mge-scan-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "bgc-defense-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(&root, "vizprep-rs", "#!/bin/sh\nexit 0\n");

    fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
    fs::write(root.join("pre_markers.json"), "{}\n").unwrap();
    let special_bam = root.join("sample,1=lane2.bam");
    fs::write(&special_bam, b"BAM").unwrap();

    // 1) Outdir containing '=' and BAM file containing ',' and '=' must succeed,
    //    passing separate `--bins <name>=<path>` flags to magscot-rs and the intact BAM path to covdepth-rs.
    let out_eq = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "input.fa",
            "--bams",
            "sample,1=lane2.bam",
            "--markers",
            "pre_markers.json",
            "--outdir",
            "out=run1",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    let stderr_eq = String::from_utf8_lossy(&out_eq.stderr);
    assert!(out_eq.status.success(), "pipeline with '=' outdir failed: {stderr_eq}");

    let cov_args = fs::read_to_string(root.join("covdepth.args")).unwrap();
    assert!(
        cov_args.lines().any(|l| l == "sample,1=lane2.bam"),
        "expected intact comma+equals BAM path in covdepth args:\n{cov_args}"
    );

    let magscot_args = fs::read_to_string(root.join("magscot.args")).unwrap();
    let magscot_lines: Vec<&str> = magscot_args.lines().collect();
    assert!(
        magscot_lines
            .windows(2)
            .any(|w| w == ["--bins", "metabat_rs=out=run1/05_peel/metabat_rs_peeled.tsv"]),
        "expected separate --bins flag for metabat_rs:\n{magscot_args}"
    );
    assert!(
        magscot_lines
            .windows(2)
            .any(|w| w == ["--bins", "semibin_rs=out=run1/05_peel/semibin_rs_peeled.tsv"]),
        "expected separate --bins flag for semibin_rs:\n{magscot_args}"
    );

    // 2) Outdir containing ',' fails with a clear diagnostic instead of silently splitting args in magscot-rs.
    let out_comma = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "input.fa",
            "--bams",
            "sample,1=lane2.bam",
            "--markers",
            "pre_markers.json",
            "--outdir",
            "out,run2",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!out_comma.status.success());
    let stderr_comma = String::from_utf8_lossy(&out_comma.stderr);
    assert!(
        stderr_comma.contains("','"),
        "expected clear comma validation error, got: {stderr_comma}"
    );

    let _ = fs::remove_dir_all(&root);
}

fn install_standard_stubs(root: &Path, include_hmmscan: bool) {
    write_fake_tool(root, "eukscreen-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(
        root,
        "orfcall-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -a) shift; printf '>c1_1\\nM*\\n' > \"$1\" ;;\n\
             -o) shift; printf '##gff-version 3\\n' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    if include_hmmscan {
        write_fake_tool(root, "hmmscan-rs", "#!/bin/sh\nexit 0\n");
    }
    write_fake_tool(
        root,
        "metabat-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; printf 'c1\\tbin1\\n' > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        root,
        "semibin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"--out\" ]; then shift; : > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        root,
        "comebin-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           if [ \"$1\" = \"-o\" ]; then shift; : > \"$1\"; fi\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        root,
        "nclb-peel-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; printf 'c1\\tbin1\\n' > \"$1\" ;;\n\
             --report) shift; printf '{}' > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        root,
        "binette-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             --out) shift; printf 'c1\\tbin1\\n' > \"$1\" ;;\n\
             --summary-tsv) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(
        root,
        "magscot-rs",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in\n\
             -o) shift; printf 'c1\\tbin1\\n' > \"$1\" ;;\n\
             --summary) shift; : > \"$1\" ;;\n\
           esac\n\
           shift\n\
         done\n",
    );
    write_fake_tool(root, "checkm-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(root, "rrna-sort-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(root, "mge-scan-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(root, "bgc-defense-rs", "#!/bin/sh\nexit 0\n");
    write_fake_tool(root, "vizprep-rs", "#!/bin/sh\nexit 0\n");
}

#[test]
fn cleanup_preserves_nested_inputs_sentinels_custom_markers_and_rejects_overlaps() {
    let root = unique_dir("input_protection");
    install_standard_stubs(&root, true);

    let outdir = root.join("sample");
    let nested_fasta = outdir.join("02_orfcall/input.dat");
    let s2_sentinel = outdir.join("02_orfcall/sentinel.txt");
    let s1_sentinel = outdir.join("01_eukscreen/split/sentinel.txt");
    let s3_explicit = outdir.join("03_hmmscan/explicit.json");
    let s3_sentinel = outdir.join("03_hmmscan/keep_me.txt");
    let s6_sentinel = outdir.join("06_consensus/binette_rs_bins/keep_me.txt");

    fs::create_dir_all(nested_fasta.parent().unwrap()).unwrap();
    fs::create_dir_all(s1_sentinel.parent().unwrap()).unwrap();
    fs::create_dir_all(s3_explicit.parent().unwrap()).unwrap();
    fs::create_dir_all(s6_sentinel.parent().unwrap()).unwrap();

    let fasta_bytes = ">c1\nACGTACGTACGT\n";
    let explicit_bytes = "{\"c1\": [\"PF00181\"]}\n";
    fs::write(&nested_fasta, fasta_bytes).unwrap();
    fs::write(&s2_sentinel, "s2-sentinel\n").unwrap();
    fs::write(&s1_sentinel, "s1-sentinel\n").unwrap();
    fs::write(&s3_explicit, explicit_bytes).unwrap();
    fs::write(&s3_sentinel, "s3-sentinel\n").unwrap();
    fs::write(&s6_sentinel, "s6-sentinel\n").unwrap();
    fs::write(
        root.join("depths.tsv"),
        "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
    )
    .unwrap();

    // Symlink alias to the nested non-owned input inside 02_orfcall.
    let fasta_alias = root.join("fasta_alias.fa");
    symlink(&nested_fasta, &fasta_alias).unwrap();

    // Run TWICE with identical arguments: nested input, symlink alias, custom-named markers,
    // and all sibling sentinels must survive both runs intact.
    for run_idx in 0..2 {
        let fasta_arg = if run_idx == 0 {
            "sample/02_orfcall/input.dat"
        } else {
            "fasta_alias.fa"
        };
        let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .current_dir(&root)
            .args([
                "mag-run",
                "--root",
                ".",
                "--fasta",
                fasta_arg,
                "--depths",
                "depths.tsv",
                "--markers",
                "sample/03_hmmscan/explicit.json",
                "--outdir",
                "sample",
                "--min-len",
                "1",
                "--threads",
                "1",
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "run {run_idx} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(fs::read_to_string(&nested_fasta).unwrap(), fasta_bytes);
        assert_eq!(fs::read_to_string(&s2_sentinel).unwrap(), "s2-sentinel\n");
        assert_eq!(fs::read_to_string(&s1_sentinel).unwrap(), "s1-sentinel\n");
        assert_eq!(fs::read_to_string(&s3_explicit).unwrap(), explicit_bytes);
        assert_eq!(fs::read_to_string(&s3_sentinel).unwrap(), "s3-sentinel\n");
        assert_eq!(fs::read_to_string(&s6_sentinel).unwrap(), "s6-sentinel\n");
    }

    // Passing --markers directly at 03_hmmscan/markers.json must preserve it in place on rerun.
    let in_place_markers = outdir.join("03_hmmscan/markers.json");
    let rerun_in_place = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "sample/02_orfcall/input.dat",
            "--depths",
            "depths.tsv",
            "--markers",
            "sample/03_hmmscan/markers.json",
            "--outdir",
            "sample",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    assert!(
        rerun_in_place.status.success(),
        "in-place markers rerun failed: {}",
        String::from_utf8_lossy(&rerun_in_place.stderr)
    );
    assert_eq!(fs::read_to_string(&in_place_markers).unwrap(), explicit_bytes);

    // Symlink alias pointing to an owned output path (02_orfcall/contigs_1kb.fa) must be rejected
    // BEFORE deleting or modifying that file or any sentinel.
    let owned_target = outdir.join("02_orfcall/contigs_1kb.fa");
    let original_owned = ">owned_input\nGGGGCCCCAAAA\n";
    fs::write(&owned_target, original_owned).unwrap();
    let colliding_alias = root.join("colliding_alias.fa");
    symlink(&owned_target, &colliding_alias).unwrap();

    let overlap = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "colliding_alias.fa",
            "--depths",
            "depths.tsv",
            "--markers",
            "sample/03_hmmscan/explicit.json",
            "--outdir",
            "sample",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!overlap.status.success(), "expected overlap collision to fail");
    let overlap_err = String::from_utf8_lossy(&overlap.stderr);
    assert!(
        overlap_err.contains("overlaps pipeline output path"),
        "expected overlap diagnostic, got: {overlap_err}"
    );
    assert_eq!(fs::read_to_string(&owned_target).unwrap(), original_owned);
    assert_eq!(fs::read_to_string(&s2_sentinel).unwrap(), "s2-sentinel\n");
    assert_eq!(fs::read_to_string(&s3_explicit).unwrap(), explicit_bytes);

    // Mid-pipeline failure must also leave nested inputs, sentinels, and failed trace intact.
    write_fake_tool(&root, "orfcall-rs", "#!/bin/sh\nexit 19\n");
    let fail_run = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run",
            "--root",
            ".",
            "--fasta",
            "sample/02_orfcall/input.dat",
            "--depths",
            "depths.tsv",
            "--markers",
            "sample/03_hmmscan/explicit.json",
            "--outdir",
            "sample",
            "--min-len",
            "1",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!fail_run.status.success());
    assert_eq!(fs::read_to_string(&nested_fasta).unwrap(), fasta_bytes);
    assert_eq!(fs::read_to_string(&s2_sentinel).unwrap(), "s2-sentinel\n");
    assert_eq!(fs::read_to_string(&s1_sentinel).unwrap(), "s1-sentinel\n");
    assert_eq!(fs::read_to_string(&s3_explicit).unwrap(), explicit_bytes);
    assert_eq!(fs::read_to_string(&s3_sentinel).unwrap(), "s3-sentinel\n");
    assert_eq!(fs::read_to_string(&s6_sentinel).unwrap(), "s6-sentinel\n");
    let fail_trace = fs::read_to_string(outdir.join("pipeline_trace.json")).unwrap();
    assert!(fail_trace.contains("  \"status\": \"failed\","), "{fail_trace}");
    assert!(
        fail_trace.contains("  \"failed_stage\": \"02_orfcall\","),
        "{fail_trace}"
    );

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn invalid_utf8_and_absent_binner_outputs_fail_while_valid_empty_keeps_fallback_policy() {
    // 1) Valid empty peeled TSV -> preserves documented fallback to unpeeled binner outputs.
    {
        let root = unique_dir("valid_empty_peel");
        install_standard_stubs(&root, true);
        write_fake_tool(
            &root,
            "nclb-peel-rs",
            "#!/bin/sh\n\
             while [ $# -gt 0 ]; do\n\
               case \"$1\" in\n\
                 -o) shift; : > \"$1\" ;;\n\
                 --report) shift; printf '{}' > \"$1\" ;;\n\
               esac\n\
               shift\n\
             done\n",
        );
        fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
        fs::write(
            root.join("depths.tsv"),
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
        )
        .unwrap();
        fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

        let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .current_dir(&root)
            .args([
                "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
                "--markers", "pre_markers.json", "--outdir", "out", "--min-len", "1", "--threads", "1",
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "valid empty peel TSV should fall back and succeed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let trace = fs::read_to_string(root.join("out/pipeline_trace.json")).unwrap();
        assert!(trace.contains("\"status\": \"ok\""), "{trace}");
        let _ = fs::remove_dir_all(&root);
    }

    // 2) Invalid UTF-8 byte (0xff) written by nclb-peel-rs -> must fail, mark stage failed, no fallback.
    {
        let root = unique_dir("invalid_utf8_peel");
        install_standard_stubs(&root, true);
        write_fake_tool(
            &root,
            "nclb-peel-rs",
            "#!/bin/sh\n\
             while [ $# -gt 0 ]; do\n\
               case \"$1\" in\n\
                 -o) shift; printf '\\377\\n' > \"$1\" ;;\n\
                 --report) shift; printf '{}' > \"$1\" ;;\n\
               esac\n\
               shift\n\
             done\n",
        );
        fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
        fs::write(
            root.join("depths.tsv"),
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
        )
        .unwrap();
        fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

        let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .current_dir(&root)
            .args([
                "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
                "--markers", "pre_markers.json", "--outdir", "out", "--min-len", "1", "--threads", "1",
            ])
            .output()
            .unwrap();
        assert!(!out.status.success(), "invalid UTF-8 TSV must fail pipeline");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains("05_peel_metabat_rs"), "{stderr}");
        assert!(stderr.contains("metabat_rs_peeled.tsv"), "{stderr}");
        let trace = fs::read_to_string(root.join("out/pipeline_trace.json")).unwrap();
        assert!(trace.contains("  \"status\": \"failed\","), "{trace}");
        assert!(
            trace.contains("  \"failed_stage\": \"05_peel_metabat_rs\","),
            "{trace}"
        );
        let peel_pos = trace.find("\"name\": \"05_peel_metabat_rs\"").unwrap();
        assert!(
            trace[peel_pos..].contains("\"status\": \"failed\""),
            "producer stage must be marked failed:\n{trace}"
        );
        let _ = fs::remove_dir_all(&root);
    }

    // 3) Absent output TSV (binner exits 0 without creating requested TSV) -> must fail with stage & path.
    {
        let root = unique_dir("absent_binner_tsv");
        install_standard_stubs(&root, true);
        write_fake_tool(&root, "semibin-rs", "#!/bin/sh\nexit 0\n");
        fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
        fs::write(
            root.join("depths.tsv"),
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
        )
        .unwrap();
        fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

        let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .current_dir(&root)
            .args([
                "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
                "--markers", "pre_markers.json", "--outdir", "out", "--min-len", "1", "--threads", "1",
            ])
            .output()
            .unwrap();
        assert!(!out.status.success(), "absent binner TSV must fail pipeline");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains("04b_semibin_rs"), "{stderr}");
        assert!(stderr.contains("semibin_rs.tsv"), "{stderr}");
        let trace = fs::read_to_string(root.join("out/pipeline_trace.json")).unwrap();
        assert!(trace.contains("  \"status\": \"failed\","), "{trace}");
        assert!(
            trace.contains("  \"failed_stage\": \"04b_semibin_rs\","),
            "{trace}"
        );
        let _ = fs::remove_dir_all(&root);
    }
}

#[test]
fn log_setup_failure_and_stage_open_failure_write_failed_traces() {
    // 1) Blocking logs directory with a regular file replaces a stale ok trace with failed setup trace.
    {
        let root = unique_dir("log_setup_fail");
        install_standard_stubs(&root, true);
        let outdir = root.join("out1");
        fs::create_dir_all(&outdir).unwrap();
        let trace_path = outdir.join("pipeline_trace.json");
        fs::write(
            &trace_path,
            "{\n  \"pipeline\": \"danaseq-rs mag-run\",\n  \"status\": \"ok\",\n  \"stale\": true\n}\n",
        )
        .unwrap();
        fs::write(outdir.join("logs"), "not a directory\n").unwrap();
        fs::write(root.join("input.fa"), ">c1\nACGT\n").unwrap();
        fs::write(root.join("depths.tsv"), "").unwrap();

        let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .current_dir(&root)
            .args([
                "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
                "--outdir", "out1", "--min-len", "1", "--threads", "1",
            ])
            .output()
            .unwrap();
        assert!(!out.status.success());
        let trace = fs::read_to_string(&trace_path).expect("failed setup trace must be written");
        assert!(!trace.contains("\"stale\": true"), "stale ok trace survived: {trace}");
        assert!(trace.contains("  \"status\": \"failed\","), "{trace}");
        assert!(trace.contains("  \"failed_stage\": \"setup\","), "{trace}");
        let _ = fs::remove_dir_all(&root);
    }

    // 2) Stage-local open failure (no nonzero subprocess exit) retains its stage name in trace.
    {
        let root = unique_dir("stage_open_fail");
        install_standard_stubs(&root, true);
        fs::write(root.join("depths.tsv"), "").unwrap();
        fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

        let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .current_dir(&root)
            .args([
                "mag-run", "--root", ".", "--fasta", "does_not_exist.fa", "--depths", "depths.tsv",
                "--markers", "pre_markers.json", "--outdir", "out2", "--min-len", "1", "--threads", "1",
            ])
            .output()
            .unwrap();
        assert!(!out.status.success());
        let trace = fs::read_to_string(root.join("out2/pipeline_trace.json")).unwrap();
        assert!(trace.contains("  \"status\": \"failed\","), "{trace}");
        assert!(
            trace.contains("  \"failed_stage\": \"02a_filter_1kb\","),
            "expected stage-local open failure to retain stage name:\n{trace}"
        );
        let _ = fs::remove_dir_all(&root);
    }
}

#[test]
fn preflight_skips_hmmscan_when_markers_provided_and_requires_it_otherwise() {
    let root = unique_dir("skip_hmmscan");
    // Omit ONLY hmmscan-rs.
    install_standard_stubs(&root, false);
    fs::write(root.join("input.fa"), ">c1\nACGTACGTACGT\n").unwrap();
    fs::write(
        root.join("depths.tsv"),
        "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t12\t10.0\t10.0\t0.0\n",
    )
    .unwrap();
    fs::write(root.join("pre_markers.json"), "{}\n").unwrap();

    // With --markers present: must succeed without hmmscan-rs.
    let with_markers = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
            "--markers", "pre_markers.json", "--outdir", "out_with", "--min-len", "1", "--threads", "1",
        ])
        .output()
        .unwrap();
    assert!(
        with_markers.status.success(),
        "expected pipeline with --markers to succeed without hmmscan-rs: {}",
        String::from_utf8_lossy(&with_markers.stderr)
    );

    // Without --markers: must fail requiring hmmscan-rs.
    let without_markers = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&root)
        .args([
            "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
            "--outdir", "out_without", "--min-len", "1", "--threads", "1",
        ])
        .output()
        .unwrap();
    assert!(!without_markers.status.success());
    let stderr = String::from_utf8_lossy(&without_markers.stderr);
    assert!(
        stderr.contains("hmmscan-rs"),
        "expected missing hmmscan-rs diagnostic, got: {stderr}"
    );

    let _ = fs::remove_dir_all(&root);
}
