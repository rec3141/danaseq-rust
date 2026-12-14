//! `danaseq-rs`: Zero-dependency pure-Rust unified CLI driver, drop-in shim installer,
//! and 100% pure-Rust end-to-end MAG pipeline for danaSeq.

mod doctor;
mod fasta;
mod json;
mod markers;
mod pipeline;
mod process;
mod registry;
mod sha256;
mod shims;

use pipeline::{default_crates_root, run_mag_pipeline, MagRunConfig};
use std::env;
use std::path::{Path, PathBuf};
use std::process as std_process;

fn print_usage() {
    eprintln!(
        "danaseq-rs {} — Zero-dependency pure-Rust unified CLI driver for danaSeq\n\n\
         USAGE:\n\
           danaseq-rs doctor        [--root <DIR>] [--json <FILE>]\n\
           danaseq-rs install-shims (--bin-dir <DIR> | --outdir <DIR>) [--root <DIR>]\n\
           danaseq-rs mag-run       --fasta <CONTIGS.FA> (--depths <DEPTHS.TXT> | --bams <BAMS...>) --outdir <DIR> [OPTIONS]\n\n\
         DOCTOR OPTIONS:\n\
           --root <DIR>             Crates workspace root [default: $DANASEQ_RUST_ROOT or auto-detected]\n\
           --json <FILE>            Optional JSON report output path\n\n\
         INSTALL-SHIMS OPTIONS:\n\
           --bin-dir, --outdir, -o <DIR>\n\
                                    Target bin/ directory for symlinks & POSIX shims (required)\n\
           --root <DIR>             Crates workspace root [default: $DANASEQ_RUST_ROOT or auto-detected]\n\n\
         MAG-RUN OPTIONS:\n\
           --fasta <FILE>           Input assembly contigs FASTA (required)\n\
           --depths <FILE>          MetaBAT2 JGI depths.txt or contig-depth TSV\n\
           --bams <FILE[,FILE...]>  Optional BAM/SAM/PAF files; repeatable (runs covdepth-rs if --depths omitted)\n\
           --outdir <DIR>           Output directory for all 8 stages & pipeline_trace.json (required)\n\
           --threads, -t <INT>      Worker threads per stage [default: 4]\n\
           --hmm-db <FILE>          CheckM1 207-marker HMM DB [default: $DANASEQ_HMM_DB]\n\
           --markers <FILE>         Optional precomputed markers.json (skips hmmscan-rs)\n\
           --min-len <INT>          Minimum contig length for gene calling / star metrics [default: 1000]\n\
           --auto-code              Ask orfcall-rs to infer translation tables per contig (experimental)\n\
                                    Short contigs may share a fallback. See transl_table in 02_orfcall/genes.gff3.\n\
           --fast4                  Fast 4-binner preset (metabat-rs + semibin-rs + comebin-rs + maxbin-rs --markers -> nclb-peel-rs -> magscot-rs & binette-rs)\n\
           --filter-euk             Feed eukscreen-rs prok.fa instead of full assembly into downstream stages\n\
           --euk-threshold <FLOAT>  eukscreen-rs non-prokaryotic probability cutoff [default: 0.50]\n\
           --seed <INT>             Deterministic RNG seed [default: 42]\n\
           --root <DIR>             Crates workspace root [default: $DANASEQ_RUST_ROOT or auto-detected]\n\
           -h, --help               Print this help message\n\
           -V, --version            Print version",
        env!("CARGO_PKG_VERSION")
    );
}

fn next_arg(args: &[String], idx: &mut usize, flag: &str) -> Result<String, String> {
    *idx += 1;
    args.get(*idx)
        .cloned()
        .ok_or_else(|| format!("missing value for {}", flag))
}

/// Appends one or more BAM/SAM/PAF paths from a `--bams` argument.
/// If the raw value names an existing path (even if it contains `,` or `=`), it is kept intact;
/// otherwise comma-separated entries are split for backwards compatibility.
fn parse_bams_arg(val: &str, out: &mut Vec<PathBuf>) {
    let trimmed = val.trim();
    if trimmed.is_empty() {
        return;
    }
    if Path::new(trimmed).exists() {
        out.push(PathBuf::from(trimmed));
        return;
    }
    for part in trimmed.split(',') {
        let p = part.trim();
        if !p.is_empty() {
            out.push(PathBuf::from(p));
        }
    }
}

fn run_cli() -> Result<(), String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args[0] == "-h" || args[0] == "--help" {
        print_usage();
        return Ok(());
    }
    if args[0] == "-V" || args[0] == "--version" {
        println!("danaseq-rs {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    let sub = args[0].as_str();
    let rest = &args[1..];

    match sub {
        "doctor" => {
            let mut root = default_crates_root();
            let mut json_out: Option<PathBuf> = None;
            let mut i = 0;
            while i < rest.len() {
                match rest[i].as_str() {
                    "-h" | "--help" => {
                        print_usage();
                        return Ok(());
                    }
                    "--root" => root = PathBuf::from(next_arg(rest, &mut i, "--root")?),
                    "--json" => json_out = Some(PathBuf::from(next_arg(rest, &mut i, "--json")?)),
                    other => return Err(format!("unknown argument for doctor: {}", other)),
                }
                i += 1;
            }
            let reports = doctor::run_doctor(&root, json_out.as_deref())?;
            if reports.is_empty() {
                return Err(format!("no compiled binaries found under {}", root.display()));
            }
            Ok(())
        }
        "install-shims" => {
            let mut root = default_crates_root();
            let mut outdir: Option<PathBuf> = None;
            let mut i = 0;
            while i < rest.len() {
                match rest[i].as_str() {
                    "-h" | "--help" => {
                        print_usage();
                        return Ok(());
                    }
                    "--outdir" | "--bin-dir" | "-o" => {
                        outdir = Some(PathBuf::from(next_arg(rest, &mut i, "--bin-dir")?))
                    }
                    "--root" => root = PathBuf::from(next_arg(rest, &mut i, "--root")?),
                    other => return Err(format!("unknown argument for install-shims: {}", other)),
                }
                i += 1;
            }
            let outdir = outdir
                .ok_or_else(|| "install-shims requires --bin-dir <DIR> (or --outdir <DIR>)".to_string())?;
            let report = shims::install_shims(&root, &outdir)?;
            println!(
                "{:<34} {:<14} {:<16} {}",
                "SHIM", "KIND", "CRATE", "TARGET"
            );
            println!("{}", "-".repeat(96));
            for item in &report.installed {
                println!(
                    "{:<34} {:<14} {:<16} {}",
                    item.name,
                    item.kind,
                    item.target_crate,
                    item.target_bin.display()
                );
            }
            if !report.skipped.is_empty() {
                eprintln!("\nSkipped {} shims (binary not found):", report.skipped.len());
                for (name, reason) in &report.skipped {
                    eprintln!("  - {}: {}", name, reason);
                }
            }
            println!(
                "\nInstalled {} shims/symlinks into {}. Prepend to PATH:\n  export PATH=\"{}:$PATH\"",
                report.installed.len(),
                outdir.display(),
                outdir.display()
            );
            Ok(())
        }
        "mag-run" => {
            let mut fasta: Option<PathBuf> = None;
            let mut depths: Option<PathBuf> = None;
            let mut bams: Vec<PathBuf> = Vec::new();
            let mut outdir: Option<PathBuf> = None;
            let mut threads: usize = 4;
            let mut root = default_crates_root();
            let mut hmm_db: Option<PathBuf> = None;
            let mut precomputed_markers: Option<PathBuf> = None;
            let mut min_contig_len: usize = 1000;
            let mut auto_code = false;
            let mut filter_euk = false;
            let mut euk_threshold: f64 = 0.50;
            let mut fast4 = false;
            let mut seed: u64 = 42;

            let mut i = 0;
            while i < rest.len() {
                match rest[i].as_str() {
                    "-h" | "--help" => {
                        print_usage();
                        return Ok(());
                    }
                    "--fasta" | "-i" => {
                        fasta = Some(PathBuf::from(next_arg(rest, &mut i, "--fasta")?))
                    }
                    "--depths" | "-a" => {
                        depths = Some(PathBuf::from(next_arg(rest, &mut i, "--depths")?))
                    }
                    "--bams" | "--bam" => {
                        let val = next_arg(rest, &mut i, "--bams")?;
                        parse_bams_arg(&val, &mut bams);
                    }
                    "--outdir" | "-o" => {
                        outdir = Some(PathBuf::from(next_arg(rest, &mut i, "--outdir")?))
                    }
                    "--threads" | "-t" => {
                        let v = next_arg(rest, &mut i, "--threads")?;
                        threads = v
                            .parse::<usize>()
                            .map_err(|_| format!("invalid --threads value: {}", v))?;
                    }
                    "--root" => root = PathBuf::from(next_arg(rest, &mut i, "--root")?),
                    "--hmm-db" => {
                        hmm_db = Some(PathBuf::from(next_arg(rest, &mut i, "--hmm-db")?))
                    }
                    "--markers" => {
                        precomputed_markers =
                            Some(PathBuf::from(next_arg(rest, &mut i, "--markers")?))
                    }
                    "--min-len" => {
                        let v = next_arg(rest, &mut i, "--min-len")?;
                        min_contig_len = v
                            .parse::<usize>()
                            .map_err(|_| format!("invalid --min-len value: {}", v))?;
                    }
                    "--auto-code" => auto_code = true,
                    "--filter-euk" => filter_euk = true,
                    "--no-filter-euk" => filter_euk = false,
                    "--fast4" => fast4 = true,
                    "--no-fast4" => fast4 = false,
                    "--euk-threshold" => {
                        let v = next_arg(rest, &mut i, "--euk-threshold")?;
                        euk_threshold = v
                            .parse::<f64>()
                            .map_err(|_| format!("invalid --euk-threshold value: {}", v))?;
                    }
                    "--seed" => {
                        let v = next_arg(rest, &mut i, "--seed")?;
                        seed = v
                            .parse::<u64>()
                            .map_err(|_| format!("invalid --seed value: {}", v))?;
                    }
                    other => return Err(format!("unknown argument for mag-run: {}", other)),
                }
                i += 1;
            }

            let fasta = fasta.ok_or_else(|| "mag-run requires --fasta <CONTIGS.FA>".to_string())?;
            let outdir = outdir.ok_or_else(|| "mag-run requires --outdir <DIR>".to_string())?;
            let cfg = MagRunConfig {
                fasta,
                depths,
                bams,
                outdir,
                threads: threads.max(1),
                root,
                hmm_db,
                precomputed_markers,
                min_contig_len,
                auto_code,
                filter_euk,
                euk_threshold,
                fast4,
                seed,
            };
            run_mag_pipeline(&cfg)
        }
        other => Err(format!("unknown subcommand '{}' (try --help)", other)),
    }
}

fn main() {
    if let Err(err) = run_cli() {
        eprintln!("danaseq-rs error: {}", err);
        std_process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::os::unix::fs::PermissionsExt;
    use std::path::Path;
    use std::process::Command;

    fn temp_test_dir(tag: &str) -> PathBuf {
        let dir = env::temp_dir().join(format!("danaseq_rs_test_{}_{}", tag, std_process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_sha256_known_vectors() {
        assert_eq!(
            sha256::sha256_bytes(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            sha256::sha256_bytes(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(
            sha256::sha256_bytes(
                b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"
            ),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
    }

    #[test]
    fn test_embedded_marker_sets_207_unique() {
        let ids = markers::embedded_marker_id_set();
        assert_eq!(ids.len(), 207);
        assert!(ids.contains("PF00181"));
        assert!(ids.contains("TIGR01080"));
    }

    #[test]
    fn test_tblout_to_markers_json_best_bitscore() {
        let dir = temp_test_dir("tblout");
        let tbl = dir.join("test.tbl");
        let out = dir.join("markers.json");
        // Protein NODE_1_1 hits two markers; higher bitscore (122.2) wins.
        // Protein NODE_1_2 hits a non-CheckM marker and is ignored.
        // Protein NODE_2_1 hits TIGR01080 with valid E-value.
        let sample = "\
# target name        accession  query name           accession    E-value  score  bias
NODE_1_1             -          Ribosomal_L2         PF00181.18   5.3e-35  122.2   1.9
NODE_1_1             -          Ribosomal_S5         PF00333.15   1.0e-10   55.0   0.1
NODE_1_2             -          Unknown_Dom          PF99999.1    1.0e-50  200.0   0.0
NODE_2_1             -          TIGR01080            TIGR01080    2.0e-20   91.5   0.5
NODE_2_2             -          Ribosomal_S7         PF00177.16   0.5       12.0   0.0
";
        fs::write(&tbl, sample).unwrap();
        let stats = markers::tblout_to_markers_json(&tbl, &out, 1e-5).unwrap();
        assert_eq!(stats.total_rows, 5);
        assert_eq!(stats.matched_proteins, 2);
        assert_eq!(stats.contigs_with_markers, 2);
        let text = fs::read_to_string(&out).unwrap();
        assert!(text.contains("\"NODE_1\": [\"PF00181\"]"));
        assert!(text.contains("\"NODE_2\": [\"TIGR01080\"]"));
        assert!(!text.contains("PF00333"));
        assert!(!text.contains("PF00177"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_fasta_filter_extract_and_star_metrics() {
        let dir = temp_test_dir("fasta");
        let fa = dir.join("contigs.fa");
        let filt = dir.join("contigs_1kb.fa");
        let depths = dir.join("depths.txt");
        let c2b = dir.join("bins.tsv");
        let bins_dir = dir.join("bins");

        let seq_a = "A".repeat(1500);
        let seq_b = "C".repeat(1000);
        let seq_s = "G".repeat(500);
        fs::write(&fa, format!(">c1\n{}\n>c2\n{}\n>c_short\n{}\n", seq_a, seq_b, seq_s)).unwrap();

        let (kept_n, kept_bp, tot_n, tot_bp) = fasta::filter_fasta_min_len(&fa, &filt, 1000).unwrap();
        assert_eq!((kept_n, kept_bp, tot_n, tot_bp), (2, 2500, 3, 3000));

        fs::write(
            &depths,
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\n\
             c1\t1500\t10.0\t10.0\t1.0\n\
             c2\t1000\t5.0\t5.0\t0.5\n\
             c_short\t500\t20.0\t20.0\t2.0\n",
        )
        .unwrap();
        fs::write(&c2b, "c1\tbin_001\n").unwrap();

        let (nb, nc, bp) = fasta::extract_bins_fasta(&fa, &c2b, &bins_dir).unwrap();
        assert_eq!((nb, nc, bp), (1, 1, 1500));
        assert!(bins_dir.join("bin_001.fa").is_file());

        let sm = fasta::compute_star_metrics(&fa, Some(&depths), &c2b, 1000).unwrap();
        assert_eq!(sm.n_bins, 1);
        assert_eq!(sm.contigs_total, 2);
        assert_eq!(sm.contigs_binned, 1);
        assert!((sm.ctg_out_pct - 50.0).abs() < 1e-6);
        assert!((sm.bp_out_pct - 40.0).abs() < 1e-6);
        // depth_proxy: c1 = 1500*10 = 15000, c2 = 1000*5 = 5000, out = 5000/20000 = 25%
        assert!((sm.depth_proxy_out_pct - 25.0).abs() < 1e-6);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_process_wait4_telemetry() {
        let dir = temp_test_dir("wait4");
        let log = dir.join("true.log");
        let rec = process::run_stage(
            "echo_test",
            "sh",
            Path::new("/bin/sh"),
            &["-c".to_string(), "echo hello_danaseq".to_string()],
            &log,
        )
        .unwrap();
        assert_eq!(rec.exit_code, 0);
        assert_eq!(rec.status, "ok");
        assert!(rec.peak_rss_kb > 0);
        let logged = fs::read_to_string(&log).unwrap();
        assert!(logged.contains("hello_danaseq"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_in_process_timer_measures_real_rusage_cpu_and_single_vmhwm() {
        let timer = process::InProcessTimer::start();
        std::thread::sleep(std::time::Duration::from_millis(60));
        let rec = timer.finish("sleep_step", "danaseq-rs", Some("sleep check".to_string()));
        assert_eq!(rec.status, "ok");
        assert_eq!(rec.exit_code, 0);
        assert!(rec.wall_sec >= 0.05, "wall_sec too small: {}", rec.wall_sec);
        // Sleeping does not consume user CPU time, so user_sec must be far below wall_sec.
        assert!(
            rec.user_sec < rec.wall_sec * 0.5,
            "user_sec ({:.4}) should reflect getrusage CPU delta, not wall_sec ({:.4})",
            rec.user_sec,
            rec.wall_sec
        );
        assert!(rec.sys_sec >= 0.0);
        assert!(rec.peak_rss_kb > 0);
        assert!((rec.peak_rss_mb - (rec.peak_rss_kb as f64) / 1024.0).abs() < 1e-9);
    }

    #[test]
    fn test_parse_bams_arg_preserves_existing_comma_and_equals_paths() {
        let dir = temp_test_dir("bams_special");
        let special = dir.join("sample,1=lane2.bam");
        fs::write(&special, b"BAM").unwrap();

        let mut bams = Vec::new();
        parse_bams_arg(special.to_str().unwrap(), &mut bams);
        assert_eq!(bams, vec![special.clone()]);

        // Non-existent comma-separated list still splits cleanly.
        let mut split_bams = Vec::new();
        parse_bams_arg("a.bam, b.bam ,c=1.bam", &mut split_bams);
        assert_eq!(
            split_bams,
            vec![
                PathBuf::from("a.bam"),
                PathBuf::from("b.bam"),
                PathBuf::from("c=1.bam"),
            ]
        );
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_doctor_and_install_shims_synthetic() {
        let dir = temp_test_dir("shims");
        let root = dir.join("crates");
        let outdir = dir.join("bin");

        // Create synthetic executable crates for bbduk-rs, orfcall-rs, bbnorm-rs, rrna-sort-rs.
        let fake_bins = [
            root.join("bbtools-rs/bbduk-rs/target/release/bbduk-rs"),
            root.join("bbtools-rs/bbnorm-rs/target/release/bbnorm-rs"),
            root.join("orfcall-rs/target/release/orfcall-rs"),
            root.join("rrna-sort-rs/target/release/rrna-sort-rs"),
        ];
        for p in &fake_bins {
            fs::create_dir_all(p.parent().unwrap()).unwrap();
            let name = p.file_name().unwrap().to_str().unwrap();
            let script = format!(
                "#!/bin/sh\nif [ \"$1\" = \"--help\" ]; then echo \"{} 0.1.0 usage\"; exit 0; fi\necho \"$0:$*\"\n",
                name
            );
            fs::write(p, script).unwrap();
            fs::set_permissions(p, fs::Permissions::from_mode(0o755)).unwrap();
        }

        let found = doctor::discover_binaries(&root);
        assert_eq!(found.len(), 4);
        let chk = doctor::check_binary("orfcall-rs", found.get("orfcall-rs").unwrap());
        assert!(chk.executable && chk.help_ok);
        assert_eq!(chk.version, "0.1.0");
        assert_eq!(chk.sha8.len(), 8);

        let report = shims::install_shims(&root, &outdir).unwrap();
        assert!(outdir.join("bbduk.sh").exists());
        assert!(outdir.join("prodigal").exists());
        assert!(outdir.join("tadpole.sh").exists());
        assert!(outdir.join("barrnap").exists());
        assert!(report.installed.len() >= 10);

        // Verify prodigal shim strips `-p meta -f gff` and forwards `-i in.fa -a out.faa`.
        let out = Command::new(outdir.join("prodigal"))
            .args(["-p", "meta", "-f", "gff", "-i", "in.fa", "-a", "out.faa"])
            .output()
            .unwrap();
        assert!(out.status.success());
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(stdout.contains("-i in.fa -a out.faa"));
        assert!(!stdout.contains("-p"));
        assert!(!stdout.contains("meta"));

        let auto = Command::new(outdir.join("prodigal"))
            .args(["-p", "meta", "-m", "--auto-code", "-i", "in.fa"])
            .output()
            .unwrap();
        assert!(auto.status.success());
        assert!(String::from_utf8_lossy(&auto.stdout).ends_with(":-m --auto-code -i in.fa\n"));

        // Verify tadpole.sh routes mode=correct to `correct` subcommand.
        let out_t = Command::new(outdir.join("tadpole.sh"))
            .args(["mode=correct", "in=reads.fq"])
            .output()
            .unwrap();
        assert!(out_t.status.success());
        let stdout_t = String::from_utf8_lossy(&out_t.stdout);
        assert!(stdout_t.contains("correct mode=correct in=reads.fq"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_registry_72_crates_unique_and_staged() {
        use std::collections::BTreeSet;

        assert_eq!(registry::STAGES.len(), 7);
        assert_eq!(registry::TOOL_REGISTRY.len(), 72);

        let stage_set: BTreeSet<&str> = registry::STAGES.iter().copied().collect();
        let mut names = BTreeSet::new();
        let mut counted = 0usize;

        for stage in registry::STAGES {
            let sc = registry::stage_crates(stage);
            assert!(!sc.is_empty(), "stage '{}' must not be empty", stage);
            counted += sc.len();
        }
        assert_eq!(counted, 72);

        for spec in registry::TOOL_REGISTRY {
            assert!(
                names.insert(spec.name),
                "duplicate crate in registry: {}",
                spec.name
            );
            assert!(
                stage_set.contains(spec.stage),
                "unknown stage '{}' for {}",
                spec.stage,
                spec.name
            );
            assert!(
                spec.rel_dir.ends_with(spec.name),
                "rel_dir '{}' must end with '{}'",
                spec.rel_dir,
                spec.name
            );
            assert!(!spec.role.is_empty());
            assert_eq!(registry::lookup_crate(spec.name), Some(spec));
        }
    }

    #[test]
    fn test_dropin_shims_complete_and_unique() {
        use std::collections::BTreeSet;

        let mut shim_names = BTreeSet::new();
        let crate_names: BTreeSet<&str> = registry::TOOL_REGISTRY.iter().map(|c| c.name).collect();

        for spec in shims::DROPIN_SHIMS {
            assert!(
                shim_names.insert(spec.shim_name),
                "duplicate shim '{}'",
                spec.shim_name
            );
            assert!(
                !crate_names.contains(spec.shim_name),
                "shim '{}' collides with a primary crate name",
                spec.shim_name
            );
            assert!(
                registry::lookup_crate(spec.crate_name).is_some(),
                "shim '{}' targets unregistered crate '{}'",
                spec.shim_name,
                spec.crate_name
            );
        }

        let required_shims = [
            // BBTools multi-call `.sh` shims
            "bbduk.sh", "clumpify.sh", "filterbytile.sh", "bbmerge.sh", "bbmap.sh",
            "removehuman.sh", "bbnorm.sh", "tadpole.sh", "dedupe.sh", "reformat.sh",
            "statswrapper.sh", "sendsketch.sh", "comparesketch.sh", "bbsplit.sh", "seal.sh",
            "bloomfilter.sh", "kmercountexact.sh", "khist.sh", "bbcountunique.sh", "loglog.sh",
            "randomreads.sh", "mutate.sh", "shred.sh", "pileup.sh", "callvariants.sh",
            "bbcms.sh", "bbmask.sh", "repair.sh", "filterbyname.sh", "demuxbyname.sh",
            "poretrim", "quickclade.sh",
            // Bioinformatics drop-in shims
            "samtools", "bedtools", "bcftools", "seqkit", "skani", "coverm", "quast",
            "metaquast", "bandage", "fastqc", "multiqc", "filtlong", "minimap2",
            "strobealign", "prodigal", "hmmsearch", "diamond", "checkm2", "busco",
            "metabat2", "maxbin2", "semibin2", "vamb", "binette", "magscot", "galah",
            "kraken2", "kaiju", "gtdbtk", "mafft", "featureCounts", "salmon", "mmseqs",
            "roary", "sortmerna", "barrnap", "tiara", "genomad", "amrfinder", "bakta",
            "jgi_summarize_bam_contig_depths",
        ];

        for req in required_shims {
            assert!(
                shim_names.contains(req),
                "required drop-in shim '{}' missing from DROPIN_SHIMS",
                req
            );
        }
    }

    #[test]
    fn test_default_subcommand_and_gtdbtk_shims_plus_doctor_json() {
        let dir = temp_test_dir("subcmd_shims");
        let root = dir.join("crates");
        let outdir = dir.join("bin");
        let json_path = dir.join("doctor.json");

        let fake_bins = [
            root.join("taxkmer-rs/target/release/taxkmer-rs"),
            root.join("magscot-rs/target/release/magscot-rs"),
            root.join("gtdb-place-rs/target/release/gtdb-place-rs"),
            root.join("bbtools-rs/sketch-rs/target/release/sketch-rs"),
            root.join("quickclade-rs/target/release/quickclade-rs"),
        ];
        for p in &fake_bins {
            fs::create_dir_all(p.parent().unwrap()).unwrap();
            let name = p.file_name().unwrap().to_str().unwrap();
            let script = format!(
                "#!/bin/sh\nif [ \"$1\" = \"--help\" ]; then echo \"{} 0.2.0 usage\"; exit 0; fi\necho \"$*\"\n",
                name
            );
            fs::write(p, script).unwrap();
            fs::set_permissions(p, fs::Permissions::from_mode(0o755)).unwrap();
        }

        let report = shims::install_shims(&root, &outdir).unwrap();
        assert!(report.installed.iter().any(|s| s.name == "kraken2"));
        assert!(report.installed.iter().any(|s| s.name == "galah"));
        assert!(report.installed.iter().any(|s| s.name == "gtdbtk"));
        assert!(report.installed.iter().any(|s| s.name == "comparesketch.sh"));
        assert!(report.installed.iter().any(|s| s.name == "quickclade.sh"));

        let out_k = Command::new(outdir.join("kraken2"))
            .args(["--db", "db.tkdb", "reads.fq"])
            .output()
            .unwrap();
        assert_eq!(String::from_utf8_lossy(&out_k.stdout).trim(), "classify --db db.tkdb reads.fq");

        let out_g = Command::new(outdir.join("galah"))
            .args(["--genomes", "bins/"])
            .output()
            .unwrap();
        assert_eq!(String::from_utf8_lossy(&out_g.stdout).trim(), "derep --genomes bins/");

        let out_gt = Command::new(outdir.join("gtdbtk"))
            .args(["classify_wf", "--genome-dir", "bins/"])
            .output()
            .unwrap();
        assert_eq!(
            String::from_utf8_lossy(&out_gt.stdout).trim(),
            "classify --genome-dir bins/"
        );

        let out_cs = Command::new(outdir.join("comparesketch.sh"))
            .args(["--in-dir", "genomes/"])
            .output()
            .unwrap();
        assert_eq!(String::from_utf8_lossy(&out_cs.stdout).trim(), "dist --in-dir genomes/");

        let out_qc = Command::new(outdir.join("quickclade.sh"))
            .args(["--help"])
            .output()
            .unwrap();
        assert!(String::from_utf8_lossy(&out_qc.stdout).contains("quickclade-rs 0.2.0"));

        let doc = doctor::run_doctor(&root, Some(&json_path)).unwrap();
        assert_eq!(doc.len(), 72);
        let jtxt = fs::read_to_string(&json_path).unwrap();
        assert!(jtxt.contains("\"registered_crates\": 72"));
        assert!(jtxt.contains("\"verified_ok\": 5"));
        assert!(jtxt.contains("\"illumina_qc_bbtools\""));
        assert!(jtxt.contains("\"mge_ecology_viz_live\""));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_doctor_discovers_flat_bin_dir_69_binaries() {
        let dir = temp_test_dir("flat_bin_dir");
        let flat_bin = dir.join("opt_bin");
        fs::create_dir_all(&flat_bin).unwrap();
        let json_path = dir.join("doctor_flat.json");

        let experimental = ["dbg-asm-rs", "lr-asm-rs", "myloasm-rs"];
        let mut expected = 0usize;
        for spec in registry::TOOL_REGISTRY {
            if experimental.contains(&spec.name) {
                continue;
            }
            let p = flat_bin.join(spec.name);
            let script = format!("#!/bin/sh\necho \"{} 0.2.0 usage\"\n", spec.name);
            fs::write(&p, script).unwrap();
            fs::set_permissions(&p, fs::Permissions::from_mode(0o755)).unwrap();
            expected += 1;
        }
        assert_eq!(expected, 69);

        let found = doctor::discover_binaries(&flat_bin);
        assert_eq!(found.len(), 69);

        let reports = doctor::run_doctor(&flat_bin, Some(&json_path)).unwrap();
        assert_eq!(reports.len(), 72);
        let ok_count = reports.iter().filter(|r| r.found && r.executable && r.help_ok).count();
        assert_eq!(ok_count, 69);
        let jtxt = fs::read_to_string(&json_path).unwrap();
        assert!(jtxt.contains("\"verified_ok\": 69"));

        let _ = fs::remove_dir_all(&dir);
    }
}
