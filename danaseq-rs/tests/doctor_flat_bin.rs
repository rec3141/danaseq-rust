//! Verifies that `danaseq-rs doctor` discovers a flat binary directory via `DANASEQ_BIN_DIR`
//! (the container layout `/opt/danaseq-rust/bin`) even when invoked from an empty working directory.

use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::process::Command;

const EXPERIMENTAL: [&str; 3] = ["dbg-asm-rs", "lr-asm-rs", "myloasm-rs"];

#[test]
fn doctor_discovers_flat_danaseq_bin_dir_env() {
    let base = std::env::temp_dir().join(format!(
        "danaseq_flat_env_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    let flat_bin = base.join("bin");
    let empty_work = base.join("work");
    fs::create_dir_all(&flat_bin).unwrap();
    fs::create_dir_all(&empty_work).unwrap();

    // Populate a flat bin directory with 69 synthetic executable tools (all non-experimental crates).
    let crate_names = [
        "fastprep-rs", "fastqc-rs", "bbduk-rs", "bbnorm-rs", "bbmask-repair-rs", "dedupe-rs",
        "bbkmer-rs", "bbsplit-rs", "bbmap-rs", "bbvar-rs", "sketch-rs", "rrna-sort-rs",
        "filtlong-rs", "lr-map-rs", "lr-polish-rs", "hyb-asm-rs", "graph-close-rs", "quast-rs",
        "bandage-rs", "seqkit-rs", "strobe-rs", "samtools-rs", "covdepth-rs", "bcftools-rs",
        "bedtools-rs", "snv-phase-rs", "eukscreen-rs", "metabat-rs", "maxbin-rs", "semibin-rs",
        "comebin-rs", "vamb-rs", "vamb-tax-rs", "lorbin-rs", "nclb-peel-rs", "nclb-euk-rs",
        "binette-rs", "magscot-rs", "orfcall-rs", "hmmscan-rs", "protalign-rs", "checkm-rs",
        "checkm2-rs", "busco-euk-rs", "skani-coverm-rs", "gtdb-place-rs", "taxkmer-rs",
        "quickclade-rs", "msa-rs", "phylotree-rs", "linclust-rs", "bakta-annot-rs",
        "kofam-emapper-rs", "keggpath-rs", "amr-scan-rs", "bgc-defense-rs", "metaeuk-rs",
        "pangenome-rs", "featcount-rs", "salmon-rs", "diffexpr-rs", "mge-scan-rs",
        "plasmid-link-rs", "ecodiv-rs", "fastsne-rs", "vizprep-rs", "multiqc-rs", "live-db-rs",
        "danaseq-rs",
    ];
    assert_eq!(crate_names.len(), 69);
    for name in crate_names {
        assert!(!EXPERIMENTAL.contains(&name));
        let p = flat_bin.join(name);
        let script = format!("#!/bin/sh\necho \"{} 0.2.0 usage\"\n", name);
        fs::write(&p, script).unwrap();
        fs::set_permissions(&p, fs::Permissions::from_mode(0o755)).unwrap();
    }

    let json_out = base.join("doctor.json");
    let out = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"))
        .current_dir(&empty_work)
        .env_remove("DANASEQ_RUST_ROOT")
        .env("DANASEQ_BIN_DIR", &flat_bin)
        .args(["doctor", "--json", json_out.to_str().unwrap()])
        .output()
        .unwrap();

    assert!(
        out.status.success(),
        "doctor failed: stderr={}",
        String::from_utf8_lossy(&out.stderr)
    );
    let jtxt = fs::read_to_string(&json_out).unwrap();
    assert!(jtxt.contains("\"registered_crates\": 72"), "{jtxt}");
    assert!(jtxt.contains("\"verified_ok\": 69"), "{jtxt}");

    let _ = fs::remove_dir_all(&base);
}
