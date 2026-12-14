//! Regression tests for `prodigal` shim strict flag validation (#11) and
//! canonicalized target paths in `danaseq-rs install-shims` (#12).

use std::fs;
use std::os::unix::fs::PermissionsExt;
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
