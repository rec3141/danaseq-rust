//! Check the actual CLI argument vector without invoking any scientific tools.
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::process::Command;

#[test]
fn auto_code_is_opt_in_and_only_reaches_the_caller() {
    let root = std::env::temp_dir().join(format!("danaseq driver {}", std::process::id()));
    fs::create_dir(&root).unwrap();
    for tool in [
        "eukscreen-rs", "orfcall-rs", "hmmscan-rs", "metabat-rs", "semibin-rs",
        "comebin-rs", "nclb-peel-rs", "binette-rs", "magscot-rs", "checkm-rs",
        "rrna-sort-rs", "mge-scan-rs", "bgc-defense-rs", "vizprep-rs",
    ] {
        let path = root.join(tool).join("target/release").join(tool);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        let script = match tool {
            "eukscreen-rs" => "#!/bin/sh\nfor arg do [ \"$arg\" != --auto-code ] || exit 42; done\n",
            "orfcall-rs" => "#!/bin/sh\nprintf '%s\\n' \"$@\" > caller.args\nexit 43\n",
            _ => "#!/bin/sh\nexit 44\n",
        };
        fs::write(&path, script).unwrap();
        fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
    }
    fs::write(root.join("input.fa"), ">example\nNNNN\n").unwrap();
    fs::write(root.join("depths.tsv"), "").unwrap();
    for auto in [true, false] {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_danaseq-rs"));
        cmd.current_dir(&root).args([
            "mag-run", "--root", ".", "--fasta", "input.fa", "--depths", "depths.tsv",
            "--outdir", "output", "--min-len", "1", "--threads", "2",
        ]);
        if auto {
            cmd.arg("--auto-code");
        }
        let result = cmd.output().unwrap();
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains("exit code 43"), "{stderr}");
        let mut expected = vec![
            "-i", "input.fa", "-a", "output/02_orfcall/proteins.faa",
            "-o", "output/02_orfcall/genes.gff3", "-t", "2",
        ];
        if auto {
            expected.push("--auto-code");
        }
        let args = fs::read_to_string(root.join("caller.args")).unwrap();
        assert_eq!(args.lines().collect::<Vec<_>>(), expected);
    }
    fs::remove_dir_all(root).unwrap();
}
