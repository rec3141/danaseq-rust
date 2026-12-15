//! Regression tests for `prodigal` shim strict flag validation (#11) and
//! canonicalized target paths in `danaseq-rs install-shims` (#12).

use std::fs;
use std::os::unix::fs::{symlink, PermissionsExt};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn unique_dir(label: &str) -> PathBuf {
    let n = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "danaseq_shims_{}_{}_{}",
        label,
        std::process::id(),
        n
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn write_fake_bin(root: &Path, crate_name: &str) -> PathBuf {
    let bin_path = root
        .join(crate_name)
        .join("target/release")
        .join(crate_name);
    fs::create_dir_all(bin_path.parent().unwrap()).unwrap();
    let script = format!(
        "#!/bin/sh\necho \"{}:$*\"\n",
        crate_name
    );
    fs::write(&bin_path, script).unwrap();
    fs::set_permissions(&bin_path, fs::Permissions::from_mode(0o755)).unwrap();
    bin_path
}

#[test]
fn prodigal_shim_rejects_unsupported_flags_and_accepts_meta_gff() {
    let root = unique_dir("prodigal_flags");
    let crates = root.join("crates");
    let bin_dir = root.join("bin");
    write_fake_bin(&crates, "orfcall-rs");

    let install = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .args([
            "install-shims",
            "--root",
            crates.to_str().unwrap(),
            "--bin-dir",
            bin_dir.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        install.status.success(),
        "install-shims failed: {}",
        String::from_utf8_lossy(&install.stderr)
    );

    let prodigal = bin_dir.join("prodigal");
    assert!(prodigal.is_file());

    // Supported flags: -p meta / -p anon / -pmeta, -f gff / -fgff / -f gff3, -v -> --version, --threads.
    let ok1 = Command::new(&prodigal)
        .args(["-p", "meta", "-f", "gff", "-i", "in.fa", "-a", "out.faa"])
        .output()
        .unwrap();
    assert!(
        ok1.status.success(),
        "expected -p meta -f gff to succeed: {}",
        String::from_utf8_lossy(&ok1.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&ok1.stdout).trim(),
        "orfcall-rs:-i in.fa -a out.faa"
    );

    let ok2 = Command::new(&prodigal)
        .args(["-panon", "-fgff3", "--threads", "4", "-v"])
        .output()
        .unwrap();
    assert!(
        ok2.status.success(),
        "expected -panon -fgff3 --threads 4 -v to succeed: {}",
        String::from_utf8_lossy(&ok2.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&ok2.stdout).trim(),
        "orfcall-rs:--threads 4 --version"
    );

    // Unsupported Prodigal flags must fail fast with exit code 2 and a clear stderr diagnostic.
    let bad_cases: &[&[&str]] = &[
        &["-p", "single", "-i", "in.fa"],
        &["-psingle", "-i", "in.fa"],
        &["-p"],
        &["-f", "gbk", "-i", "in.fa"],
        &["-f", "sco", "-i", "in.fa"],
        &["-fgbk", "-i", "in.fa"],
        &["-f"],
        &["-s", "starts.txt", "-i", "in.fa"],
        &["-sstarts.txt", "-i", "in.fa"],
        &["-w", "summary.txt", "-i", "in.fa"],
        &["-wsummary.txt", "-i", "in.fa"],
        &["-t", "train.trn", "-i", "in.fa"],
        &["-t", "4", "-i", "in.fa"],
        &["-ttrain.trn", "-i", "in.fa"],
    ];

    for args in bad_cases {
        let out = Command::new(&prodigal).args(*args).output().unwrap();
        assert_eq!(
            out.status.code(),
            Some(2),
            "expected exit code 2 for {:?}, got {:?} (stdout={}, stderr={})",
            args,
            out.status.code(),
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("prodigal shim:"),
            "expected clear prodigal shim error for {:?}, got: {}",
            args,
            stderr
        );
        assert!(
            out.stdout.is_empty(),
            "fake orfcall-rs must not have been executed for {:?}, got stdout: {}",
            args,
            String::from_utf8_lossy(&out.stdout)
        );
    }

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn install_shims_with_relative_root_canonicalizes_symlinks_and_wrappers() {
    let base = unique_dir("rel_root");
    let relroot = base.join("relroot");
    let elsewhere = base.join("elsewhere");
    fs::create_dir_all(&elsewhere).unwrap();

    let skani_real = fs::canonicalize(write_fake_bin(&relroot, "skani-coverm-rs")).unwrap();
    let _orf_real = fs::canonicalize(write_fake_bin(&relroot, "orfcall-rs")).unwrap();

    // Case 1: relative --root relroot --bin-dir relbin.
    let out1 = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&base)
        .args(["install-shims", "--root", "relroot", "--bin-dir", "relbin"])
        .output()
        .unwrap();
    assert!(
        out1.status.success(),
        "install-shims failed: {}",
        String::from_utf8_lossy(&out1.stderr)
    );

    let relbin = base.join("relbin");
    let skani_link = relbin.join("skani");
    let link_target = fs::read_link(&skani_link).expect("skani must be a symlink");
    assert!(
        link_target.is_absolute(),
        "symlink target must be absolute, got {}",
        link_target.display()
    );
    assert_eq!(link_target, skani_real);

    // Invoke both symlink and POSIX wrapper from a completely different working directory.
    let run_skani = Command::new(&skani_link)
        .current_dir(&elsewhere)
        .args(["triangle", "a.fa"])
        .output()
        .unwrap();
    assert!(
        run_skani.status.success(),
        "skani symlink failed from elsewhere: {}",
        String::from_utf8_lossy(&run_skani.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&run_skani.stdout).trim(),
        "skani-coverm-rs:triangle a.fa"
    );

    let run_prodigal = Command::new(relbin.join("prodigal"))
        .current_dir(&elsewhere)
        .args(["-p", "meta", "-i", "contigs.fa"])
        .output()
        .unwrap();
    assert!(
        run_prodigal.status.success(),
        "prodigal shim failed from elsewhere: {}",
        String::from_utf8_lossy(&run_prodigal.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&run_prodigal.stdout).trim(),
        "orfcall-rs:-i contigs.fa"
    );

    // Case 2: --root "." from inside relroot with --bin-dir ../relbin_dot.
    let out2 = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&relroot)
        .args(["install-shims", "--root", ".", "--bin-dir", "../relbin_dot"])
        .output()
        .unwrap();
    assert!(
        out2.status.success(),
        "install-shims --root . failed: {}",
        String::from_utf8_lossy(&out2.stderr)
    );
    let dot_skani = base.join("relbin_dot/skani");
    assert!(fs::read_link(&dot_skani).unwrap().is_absolute());
    let run_dot = Command::new(&dot_skani)
        .current_dir(&elsewhere)
        .arg("dist")
        .output()
        .unwrap();
    assert!(run_dot.status.success());
    assert_eq!(
        String::from_utf8_lossy(&run_dot.stdout).trim(),
        "skani-coverm-rs:dist"
    );

    let run_dot_prod = Command::new(base.join("relbin_dot/prodigal"))
        .current_dir(&elsewhere)
        .args(["-f", "gff", "-i", "x.fa"])
        .output()
        .unwrap();
    assert!(run_dot_prod.status.success());
    assert_eq!(
        String::from_utf8_lossy(&run_dot_prod.stdout).trim(),
        "orfcall-rs:-i x.fa"
    );

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn install_shims_rejects_flat_alias_and_hardlink_collisions_preserving_executables() {
    let base = unique_dir("flat_collision");
    let flat_root = base.join("flat");
    let flat_bin = flat_root.join("bin");
    fs::create_dir_all(&flat_bin).unwrap();

    let orig_bytes = b"#!/bin/sh\necho \"orig-orfcall:$*\"\n";
    let orf_exe = flat_bin.join("orfcall-rs");
    fs::write(&orf_exe, orig_bytes).unwrap();
    fs::set_permissions(&orf_exe, fs::Permissions::from_mode(0o755)).unwrap();

    let assert_preserved = || {
        let lmeta = fs::symlink_metadata(&orf_exe).expect("orfcall-rs must still exist");
        assert!(
            !lmeta.file_type().is_symlink() && lmeta.is_file(),
            "orfcall-rs must remain a regular file, not a symlink"
        );
        assert_eq!(lmeta.permissions().mode() & 0o777, 0o755);
        assert_eq!(fs::read(&orf_exe).unwrap(), orig_bytes);
        let run = Command::new(&orf_exe).arg("probe").output().unwrap();
        assert!(run.status.success(), "original executable must stay runnable");
        assert_eq!(String::from_utf8_lossy(&run.stdout).trim(), "orig-orfcall:probe");
        assert!(
            !flat_bin.join("prodigal").exists(),
            "colliding install must not partially write prodigal before rejecting"
        );
    };

    // 1) Installing directly into flat/bin must fail before mutating any file.
    let direct = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .args([
            "install-shims",
            "--root",
            flat_root.to_str().unwrap(),
            "--bin-dir",
            flat_bin.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !direct.status.success(),
        "expected flat/bin collision to be rejected"
    );
    let direct_err = String::from_utf8_lossy(&direct.stderr);
    assert!(
        direct_err.contains("refusing to overwrite source executable"),
        "unexpected stderr: {direct_err}"
    );
    assert_preserved();

    // 2) Installing via a directory symlink alias pointing to flat/bin must also be rejected.
    let alias_bin = base.join("alias_bin");
    symlink(&flat_bin, &alias_bin).unwrap();
    let alias_res = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .args([
            "install-shims",
            "--root",
            flat_root.to_str().unwrap(),
            "--bin-dir",
            alias_bin.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !alias_res.status.success(),
        "expected directory alias collision to be rejected"
    );
    assert_preserved();

    // 3) Installing into a directory containing a hard link to the source executable must fail.
    let hl_bin = base.join("hl_bin");
    fs::create_dir_all(&hl_bin).unwrap();
    let hl_path = hl_bin.join("orfcall-rs");
    fs::hard_link(&orf_exe, &hl_path).unwrap();
    let hl_res = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .args([
            "install-shims",
            "--root",
            flat_root.to_str().unwrap(),
            "--bin-dir",
            hl_bin.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !hl_res.status.success(),
        "expected hard-link collision to be rejected"
    );
    assert_eq!(fs::read(&hl_path).unwrap(), orig_bytes);
    assert!(
        !hl_bin.join("prodigal").exists(),
        "hard-link collision must abort before writing wrappers"
    );
    assert_preserved();

    // 4) Installing repeatedly into a separate bin directory succeeds and leaves working wrappers.
    let sep_bin = base.join("separate_bin");
    for _ in 0..2 {
        let ok = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
            .args([
                "install-shims",
                "--root",
                flat_root.to_str().unwrap(),
                "--bin-dir",
                sep_bin.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            ok.status.success(),
            "separate bin-dir install failed: {}",
            String::from_utf8_lossy(&ok.stderr)
        );
    }
    let run_wrap = Command::new(sep_bin.join("prodigal"))
        .args(["-p", "meta", "-i", "in.fa"])
        .output()
        .unwrap();
    assert!(run_wrap.status.success());
    assert_eq!(
        String::from_utf8_lossy(&run_wrap.stdout).trim(),
        "orig-orfcall:-i in.fa"
    );
    assert_preserved();

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn barrnap_shim_preserves_valid_kingdoms_and_rejects_invalid_or_missing_values() {
    let base = unique_dir("barrnap_kingdom");
    // Place target under a path containing spaces and an apostrophe.
    let root = base.join("o'brien tools");
    let target = root
        .join("rrna-sort-rs")
        .join("target/release")
        .join("rrna-sort-rs");
    fs::create_dir_all(target.parent().unwrap()).unwrap();
    fs::write(
        &target,
        "#!/bin/sh\nfor a in \"$@\"; do printf '<%s>\\n' \"$a\"; done\n",
    )
    .unwrap();
    fs::set_permissions(&target, fs::Permissions::from_mode(0o755)).unwrap();

    let bin_dir = base.join("shims");
    let install = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .args([
            "install-shims",
            "--root",
            root.to_str().unwrap(),
            "--bin-dir",
            bin_dir.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        install.status.success(),
        "install-shims failed: {}",
        String::from_utf8_lossy(&install.stderr)
    );

    let barrnap = bin_dir.join("barrnap");

    // Valid mixed-case, aliases, and '=' form must be preserved without widening to 'all'.
    let valid_cases: &[(&[&str], &[&str])] = &[
        (
            &["--kingdom", "BAC", "my file & contigs.fa"],
            &["<scan>", "<--kingdom>", "<BAC>", "<my file & contigs.fa>"],
        ),
        (
            &["--kingdom", "Bacteria", "-q", "in.fa"],
            &["<scan>", "<--kingdom>", "<Bacteria>", "<in.fa>"],
        ),
        (
            &["--kingdom", "archaea", "in.fa"],
            &["<scan>", "<--kingdom>", "<archaea>", "<in.fa>"],
        ),
        (
            &["--kingdom=Arc", "--incseq", "in.fa"],
            &["<scan>", "<--kingdom>", "<Arc>", "<in.fa>"],
        ),
        (
            &["--kingdom", "ALL", "in.fa"],
            &["<scan>", "<--kingdom>", "<ALL>", "<in.fa>"],
        ),
    ];

    for (args, expected) in valid_cases {
        let out = Command::new(&barrnap).args(*args).output().unwrap();
        assert!(
            out.status.success(),
            "expected {:?} to succeed, stderr={}",
            args,
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8_lossy(&out.stdout);
        let lines: Vec<&str> = stdout.lines().collect();
        assert_eq!(lines, *expected, "unexpected forwarded argv for {:?}", args);
    }

    // Invalid and missing operands must exit 2 with a clear diagnostic and never invoke target.
    let bad_cases: &[&[&str]] = &[
        &["--kingdom", "euk", "in.fa"],
        &["--kingdom", "mito", "in.fa"],
        &["--kingdom", "bogus", "in.fa"],
        &["--kingdom=euk", "in.fa"],
        &["--kingdom"],
        &["in.fa", "--kingdom"],
        &["--kingdom=", "in.fa"],
    ];

    for args in bad_cases {
        let out = Command::new(&barrnap).args(*args).output().unwrap();
        assert_eq!(
            out.status.code(),
            Some(2),
            "expected exit 2 for {:?}, got {:?}, stdout={}, stderr={}",
            args,
            out.status.code(),
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("barrnap shim:"),
            "expected clear barrnap shim diagnostic for {:?}, got: {stderr}",
            args
        );
        assert!(
            out.stdout.is_empty(),
            "target must not run for invalid {:?}, got stdout: {}",
            args,
            String::from_utf8_lossy(&out.stdout)
        );
    }

    let _ = fs::remove_dir_all(&base);
}
