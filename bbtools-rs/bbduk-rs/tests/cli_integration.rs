//! End-to-end CLI integration tests exercising every BBTools `key=value` workflow:
//! `bbduk` (`ktrim=r mink=11 hdist=1 tbo tpe`, `ref=phix outm/outu`, `entropy=0.95`,
//! `qtrim=rl trimq=10`, `stdin.fq -> stdout.fq` piping, `stats=`), `bbmerge` (merge + `ecco=t`
//! + `ihist=`), `clumpify` (SRA + native optical), and `filterbytile` (SRA passthrough + native).

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn bin_path() -> &'static str {
    env!("CARGO_BIN_EXE_bbduk-rs")
}

fn temp_dir(tag: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bbduk_rs_test_{}_{}_{}",
        std::process::id(),
        id,
        tag
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn pseudo_seq(seed: u64, len: usize) -> String {
    let bases = ['A', 'C', 'G', 'T'];
    let mut s = seed;
    let mut out = String::with_capacity(len);
    for _ in 0..len {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        out.push(bases[((s >> 62) & 3) as usize]);
    }
    out
}

fn revcomp_str(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

fn read_fastq_records(path: &PathBuf) -> Vec<(String, String, String)> {
    let txt = fs::read_to_string(path).unwrap();
    let lines: Vec<&str> = txt.lines().collect();
    let mut out = Vec::new();
    for chunk in lines.chunks_exact(4) {
        out.push((
            chunk[0].to_string(),
            chunk[1].to_string(),
            chunk[3].to_string(),
        ));
    }
    out
}

#[test]
fn test_bbduk_ktrim_mink_hdist_tbo_tpe_ftm_and_stats() {
    let dir = temp_dir("ktrim");
    let in_fq = dir.join("in.fq");
    let out_fq = dir.join("out.fq");
    let stats_tsv = dir.join("stats.tsv");

    let truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"; // in adapters.fa
    let mut truseq_1mm = truseq.as_bytes().to_vec();
    truseq_1mm[6] = b'T';
    let truseq_1mm = String::from_utf8(truseq_1mm).unwrap();

    // Pair 1: 90bp insert + 35bp TruSeq adapter with 1 mismatch on R1, clean 125bp R2 ->
    // ktrim=r trims R1 to 90bp, tpe trims R2 evenly to 90bp!
    let p1_r1 = format!("{}{}", pseudo_seq(101, 90), &truseq_1mm[..30]);
    let p1_r2 = pseudo_seq(102, 120);

    // Pair 2: Short 80bp insert read-through (both mates read 40bp past insert into random junk,
    // no adapter sequence!) -> tbo trims both mates to 80bp!
    let p2_ins = pseudo_seq(201, 80);
    let p2_r1 = format!("{}{}", p2_ins, pseudo_seq(202, 40));
    let p2_r2 = format!("{}{}", revcomp_str(&p2_ins), pseudo_seq(203, 40));

    // Pair 3: 151bp clean reads -> ftm=5 trims both to 150bp
    let p3_r1 = pseudo_seq(301, 151);
    let p3_r2 = pseudo_seq(302, 151);

    let mut content = String::new();
    for (idx, (r1, r2)) in [(p1_r1, p1_r2), (p2_r1, p2_r2), (p3_r1, p3_r2)]
        .iter()
        .enumerate()
    {
        content.push_str(&format!(
            "@SRR999.{i} length={l1}\n{r1}\n+\n{q1}\n@SRR999.{i} length={l2}\n{r2}\n+\n{q2}\n",
            i = idx + 1,
            l1 = r1.len(),
            l2 = r2.len(),
            q1 = "I".repeat(r1.len()),
            q2 = "I".repeat(r2.len())
        ));
    }
    fs::write(&in_fq, content).unwrap();

    let status = Command::new(bin_path())
        .args([
            "-Xmx2g",
            &format!("in={}", in_fq.display()),
            "interleaved=t",
            &format!("out={}", out_fq.display()),
            "ktrim=r",
            "k=23",
            "mink=11",
            "hdist=1",
            "tbo",
            "tpe",
            "ftm=5",
            "minlen=50",
            "ref=adapters",
            &format!("stats={}", stats_tsv.display()),
            "ordered",
            "--threads",
            "2",
        ])
        .output()
        .unwrap();
    assert!(
        status.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&status.stderr)
    );
    let stderr = String::from_utf8_lossy(&status.stderr);
    assert!(stderr.contains("Input:"));
    assert!(stderr.contains("Result:"));

    let recs = read_fastq_records(&out_fq);
    assert_eq!(recs.len(), 6);
    assert_eq!(recs[0].1.len(), 90);
    assert_eq!(recs[1].1.len(), 90);
    assert_eq!(recs[2].1.len(), 80);
    assert_eq!(recs[3].1.len(), 80);
    assert_eq!(recs[4].1.len(), 150);
    assert_eq!(recs[5].1.len(), 150);

    let stats_txt = fs::read_to_string(&stats_tsv).unwrap();
    assert!(stats_txt.contains("#Total\t6"));
    assert!(stats_txt.contains("#Matched\t1"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_phix_outm_outu_split_and_entropy() {
    let dir = temp_dir("phix_entropy");
    let in_fq = dir.join("in.fq");
    let outu = dir.join("unmatched.fq");
    let outm = dir.join("matched.fq");

    // Extract an exact 60bp slice of PhiX174 genome (NC_001422: GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAA)
    let phix_seq = "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTTGATAAAGCAGGAATTACTACTGCTTGTTTACGAATTAAATCGAAGTGGACTGCTGGCGGAAAATGAGAAAATTCGACC";
    let clean_r1 = pseudo_seq(401, 150);
    let clean_r2 = pseudo_seq(402, 150);
    let low_ent = "AT".repeat(75);

    let mut content = String::new();
    // Pair 1: PhiX contaminated (R1 is PhiX, R2 is clean -> entire pair must go to outm!)
    content.push_str(&format!(
        "@SRR1.1\n{phix_seq}\n+\n{q1}\n@SRR1.1\n{clean_r2}\n+\n{q2}\n",
        q1 = "I".repeat(phix_seq.len()),
        q2 = "I".repeat(clean_r2.len())
    ));
    // Pair 2: Clean high-entropy pair -> must go to outu
    content.push_str(&format!(
        "@SRR1.2\n{clean_r1}\n+\n{q}\n@SRR1.2\n{clean_r2}\n+\n{q}\n",
        q = "I".repeat(150)
    ));
    // Pair 3: Low entropy repeat -> discarded (neither outu nor outm)
    content.push_str(&format!(
        "@SRR1.3\n{low_ent}\n+\n{q}\n@SRR1.3\n{clean_r2}\n+\n{q}\n",
        q = "I".repeat(150)
    ));
    fs::write(&in_fq, content).unwrap();

    let out = Command::new(bin_path())
        .args([
            &format!("in={}", in_fq.display()),
            "interleaved=t",
            &format!("outu={}", outu.display()),
            &format!("outm={}", outm.display()),
            "ref=phix",
            "k=31",
            "entropy=0.95",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));

    let clean_recs = read_fastq_records(&outu);
    let phix_recs = read_fastq_records(&outm);
    assert_eq!(clean_recs.len(), 2);
    assert_eq!(clean_recs[0].0, "@SRR1.2");
    assert_eq!(phix_recs.len(), 2);
    assert_eq!(phix_recs[0].0, "@SRR1.1");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_qtrim_rl_and_stdin_stdout_pipe() {
    let seq = pseudo_seq(501, 100);
    let qual = format!("{}{}{}", "!".repeat(12), "I".repeat(76), "!".repeat(12));
    let input_fq = format!("@read1\n{seq}\n+\n{qual}\n");

    let mut child = Command::new(bin_path())
        .args([
            "in=stdin.fq",
            "out=stdout.fq",
            "qtrim=rl",
            "trimq=10",
            "minlen=50",
            "t=2",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(input_fq.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout_txt = String::from_utf8(output.stdout).unwrap();
    let lines: Vec<&str> = stdout_txt.lines().collect();
    assert_eq!(lines.len(), 4);
    assert_eq!(lines[1], &seq[12..88]);
    assert_eq!(lines[3].len(), 76);
}

#[test]
fn test_bbmerge_normal_and_ecco_with_ihist() {
    let dir = temp_dir("bbmerge");
    let in_fq = dir.join("pairs.fq");
    let merged_fq = dir.join("merged.fq");
    let unmerged_fq = dir.join("unmerged.fq");
    let ecco_fq = dir.join("ecco.fq");
    let ihist = dir.join("ihist.txt");

    // Pair 1: 180bp fragment with 60bp overlap and 1 low-Q sequencing error in R1 at pos 90
    let frag = pseudo_seq(601, 180);
    let mut r1_bytes = frag[..120].as_bytes().to_vec();
    let orig_b = r1_bytes[90];
    r1_bytes[90] = if orig_b == b'A' { b'C' } else { b'A' };
    let r1 = String::from_utf8(r1_bytes).unwrap();
    let mut q1_bytes = vec![b'I'; 120];
    q1_bytes[90] = b'#'; // Q2 sequencing error
    let q1 = String::from_utf8(q1_bytes).unwrap();
    let r2 = revcomp_str(&frag[60..180]);
    let q2 = "I".repeat(120);

    // Pair 2: non-overlapping unrelated pair
    let u1 = pseudo_seq(602, 120);
    let u2 = pseudo_seq(603, 120);

    let content = format!(
        "@p1\n{r1}\n+\n{q1}\n@p1\n{r2}\n+\n{q2}\n@p2\n{u1}\n+\n{q2}\n@p2\n{u2}\n+\n{q2}\n"
    );
    fs::write(&in_fq, content).unwrap();

    // 1) Normal merge mode
    let out1 = Command::new(bin_path())
        .args([
            "bbmerge",
            &format!("in={}", in_fq.display()),
            &format!("out={}", merged_fq.display()),
            &format!("outu={}", unmerged_fq.display()),
            &format!("ihist={}", ihist.display()),
            "strict",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out1.status.success(), "{}", String::from_utf8_lossy(&out1.stderr));
    let m_recs = read_fastq_records(&merged_fq);
    let u_recs = read_fastq_records(&unmerged_fq);
    assert_eq!(m_recs.len(), 1);
    assert_eq!(m_recs[0].1, frag); // Error at pos 90 corrected by higher-Q R2!
    assert_eq!(u_recs.len(), 2);
    let ihist_txt = fs::read_to_string(&ihist).unwrap();
    assert!(ihist_txt.contains("180\t1"));

    // 2) Overlap error-correction mode (ecco=t mix)
    let out2 = Command::new(bin_path())
        .args([
            "bbmerge",
            &format!("in={}", in_fq.display()),
            &format!("out={}", ecco_fq.display()),
            "ecco=t",
            "mix",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out2.status.success(), "{}", String::from_utf8_lossy(&out2.stderr));
    let e_recs = read_fastq_records(&ecco_fq);
    assert_eq!(e_recs.len(), 4); // Both pairs preserved
    assert_eq!(e_recs[0].1, &frag[..120]); // R1's Q2 error at pos 90 fixed in place!
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_clumpify_sra_and_native_headers() {
    let dir = temp_dir("clumpify");
    let sra_in = dir.join("sra.fq");
    let sra_opt_out = dir.join("sra_opt_out.fq");
    let sra_pcr_out = dir.join("sra_pcr_out.fq");
    let nat_in = dir.join("native.fq");
    let nat_out = dir.join("native_out.fq");

    let s1 = pseudo_seq(701, 100);
    let s2 = pseudo_seq(702, 100);
    let q_hi = "I".repeat(100);
    let q_lo = "5".repeat(100);

    // 1) Optical mode on non-native/SRA headers must warn and keep all reads (no silent PCR dedupe).
    let sra_txt = format!(
        "@SRR100.1\n{s1}\n+\n{q_lo}\n@SRR100.1\n{s2}\n+\n{q_lo}\n\
         @SRR100.2\n{s1}\n+\n{q_hi}\n@SRR100.2\n{s2}\n+\n{q_hi}\n"
    );
    fs::write(&sra_in, sra_txt).unwrap();

    let out_opt = Command::new(bin_path())
        .args([
            "clumpify",
            &format!("in={}", sra_in.display()),
            "interleaved=t",
            &format!("out={}", sra_opt_out.display()),
            "dedupe",
            "optical",
            "t=2",
        ])
        .output()
        .unwrap();
    let stderr_opt = String::from_utf8_lossy(&out_opt.stderr);
    assert!(out_opt.status.success(), "{stderr_opt}");
    assert!(
        stderr_opt.contains("[WARNING]"),
        "expected warning on stderr when optical mode runs on non-native headers: {stderr_opt}"
    );
    let opt_recs = read_fastq_records(&sra_opt_out);
    assert_eq!(
        opt_recs.len(),
        4,
        "optical mode on non-native headers must keep all reads instead of falling back to PCR dedupe"
    );

    // 2) Plain PCR dedupe (without `optical`) on SRA headers still collapses duplicates.
    let out_pcr = Command::new(bin_path())
        .args([
            "clumpify",
            &format!("in={}", sra_in.display()),
            "interleaved=t",
            &format!("out={}", sra_pcr_out.display()),
            "dedupe",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out_pcr.status.success(), "{}", String::from_utf8_lossy(&out_pcr.stderr));
    let pcr_recs = read_fastq_records(&sra_pcr_out);
    assert_eq!(pcr_recs.len(), 2);
    assert_eq!(pcr_recs[0].0, "@SRR100.2"); // Kept higher-Q duplicate

    // 3) Optical mode on native Illumina headers removes close optical dup while keeping distant copy.
    let nat_txt = format!(
        "@INST:1:FC1:1:1101:100:100 1:N:0:1\n{s1}\n+\n{q_lo}\n\
         @INST:1:FC1:1:1101:100:100 2:N:0:1\n{s2}\n+\n{q_lo}\n\
         @INST:1:FC1:1:1101:110:110 1:N:0:1\n{s1}\n+\n{q_hi}\n\
         @INST:1:FC1:1:1101:110:110 2:N:0:1\n{s2}\n+\n{q_hi}\n\
         @INST:1:FC1:1:1101:5000:5000 1:N:0:1\n{s1}\n+\n{q_hi}\n\
         @INST:1:FC1:1:1101:5000:5000 2:N:0:1\n{s2}\n+\n{q_hi}\n"
    );
    fs::write(&nat_in, nat_txt).unwrap();
    let out_nat = Command::new(bin_path())
        .args([
            "clumpify",
            &format!("in={}", nat_in.display()),
            "interleaved=t",
            &format!("out={}", nat_out.display()),
            "dedupe",
            "optical",
            "dupedist=40",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out_nat.status.success(), "{}", String::from_utf8_lossy(&out_nat.stderr));
    let nat_recs = read_fastq_records(&nat_out);
    assert_eq!(nat_recs.len(), 4, "must drop close optical dup and keep distant copy");
    assert!(nat_recs[0].0.contains(":110:110"));
    assert!(nat_recs[2].0.contains(":5000:5000"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_filterbytile_sra_passthrough_and_native_outlier() {
    let dir = temp_dir("filterbytile");
    let sra_in = dir.join("sra.fq");
    let sra_out = dir.join("sra_out.fq");
    let seq = pseudo_seq(801, 80);
    let q_hi = "I".repeat(80);
    let q_bad = "#".repeat(80);

    // 1) SRA headers -> instant passthrough preserves everything
    let sra_txt = format!("@SRR55.1\n{seq}\n+\n{q_bad}\n@SRR55.2\n{seq}\n+\n{q_hi}\n");
    fs::write(&sra_in, &sra_txt).unwrap();
    let out1 = Command::new(bin_path())
        .args([
            "filterbytile",
            &format!("in={}", sra_in.display()),
            &format!("out={}", sra_out.display()),
        ])
        .output()
        .unwrap();
    assert!(out1.status.success());
    assert_eq!(fs::read_to_string(&sra_out).unwrap(), sra_txt);

    // 2) Native Illumina headers: 3 healthy tiles (Q40) + 1 bad tile (Q2) -> bad tile filtered out
    let nat_in = dir.join("native.fq");
    let nat_out = dir.join("native_out.fq");
    let mut nat_txt = String::new();
    for tile in [1101, 1102, 1103, 1104] {
        let qual = if tile == 1104 { &q_bad } else { &q_hi };
        for i in 0..15 {
            nat_txt.push_str(&format!(
                "@INST:1:FC1:1:{tile}:{x}:{y} 1:N:0:1\n{seq}\n+\n{qual}\n",
                x = 100 + i * 10,
                y = 200 + i * 10
            ));
        }
    }
    fs::write(&nat_in, &nat_txt).unwrap();
    let out2 = Command::new(bin_path())
        .args([
            "filterbytile",
            &format!("in={}", nat_in.display()),
            &format!("out={}", nat_out.display()),
            "minreads=10",
        ])
        .output()
        .unwrap();
    assert!(out2.status.success(), "{}", String::from_utf8_lossy(&out2.stderr));
    let kept = read_fastq_records(&nat_out);
    assert_eq!(kept.len(), 45);
    assert!(kept.iter().all(|(h, _, _)| !h.contains(":1104:")));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_two_stage_unix_pipe_and_gz_roundtrip() {
    let dir = temp_dir("pipe_gz");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let final_gz = dir.join("final.qc.fq.gz");
    let final_plain = dir.join("final.plain.fq");

    let truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
    let phix = "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTTGATAAAGCAGGAATTACTACTGCTTGTTTACGAATTAAATCGAAGTGGACTGCTGGCGGAAAATGAGAAAATTCGACC";
    let mut s_r1 = String::new();
    let mut s_r2 = String::new();

    // Pair 1: clean genomic with adapter tail on R1 (should survive stage 1 trimmed + stage 2)
    let p1a = format!("{}{}", pseudo_seq(901, 100), &truseq[..25]);
    let p1b = pseudo_seq(902, 125);
    s_r1.push_str(&format!("@SRR2.1\n{p1a}\n+\n{}\n", "I".repeat(p1a.len())));
    s_r2.push_str(&format!("@SRR2.1\n{p1b}\n+\n{}\n", "I".repeat(p1b.len())));

    // Pair 2: PhiX (should survive stage 1, removed in stage 2)
    s_r1.push_str(&format!("@SRR2.2\n{phix}\n+\n{}\n", "I".repeat(phix.len())));
    s_r2.push_str(&format!("@SRR2.2\n{}\n+\n{}\n", pseudo_seq(903, 150), "I".repeat(150)));

    fs::write(&r1, s_r1).unwrap();
    fs::write(&r2, s_r2).unwrap();

    // Stage 1: in1/in2 -> stdout.fq (interleaved)
    let mut stage1 = Command::new(bin_path())
        .args([
            &format!("in1={}", r1.display()),
            &format!("in2={}", r2.display()),
            "out=stdout.fq",
            "ktrim=r",
            "k=23",
            "mink=11",
            "hdist=1",
            "tbo",
            "tpe",
            "minlen=50",
            "ref=adapters",
            "ftm=5",
            "ordered",
            "t=2",
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

    // Stage 2: stdin.fq interleaved=t -> final.qc.fq.gz
    let stage2 = Command::new(bin_path())
        .args([
            "in=stdin.fq",
            "interleaved=t",
            &format!("out={}", final_gz.display()),
            "k=31",
            "ref=artifacts,phix",
            "entropy=0.95",
            "ordered",
            "t=2",
        ])
        .stdin(stage1.stdout.take().unwrap())
        .stderr(Stdio::piped())
        .output()
        .unwrap();

    let s1_out = stage1.wait_with_output().unwrap();
    assert!(s1_out.status.success(), "s1: {}", String::from_utf8_lossy(&s1_out.stderr));
    assert!(stage2.status.success(), "s2: {}", String::from_utf8_lossy(&stage2.stderr));

    // Read back the gzipped output via bbduk passthrough to verify valid gzip & trimmed content
    let dec = Command::new(bin_path())
        .args([
            &format!("in={}", final_gz.display()),
            "interleaved=t",
            &format!("out={}", final_plain.display()),
            "minlen=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(dec.status.success(), "{}", String::from_utf8_lossy(&dec.stderr));
    let recs = read_fastq_records(&final_plain);
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].0, "@SRR2.1");
    assert_eq!(recs[0].1.len(), 100);
    assert_eq!(recs[1].1.len(), 100);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multithreaded_ordered_determinism_and_filters() {
    let dir = temp_dir("determinism");
    let in_fq = dir.join("in.fq");
    let out_t1 = dir.join("out_t1.fq");
    let out_t2 = dir.join("out_t2.fq");

    let mut content = String::new();
    for i in 0..5000u64 {
        let mut seq = pseudo_seq(1000 + i, 120);
        if i % 10 == 0 {
            seq.replace_range(50..55, "NNNNN"); // fails maxns=2
        }
        let qual = if i % 7 == 0 {
            "#".repeat(120) // fails maq=20
        } else {
            "I".repeat(120)
        };
        content.push_str(&format!("@r{i}\n{seq}\n+\n{qual}\n"));
    }
    fs::write(&in_fq, content).unwrap();

    for (t, out_p) in [(1, &out_t1), (2, &out_t2)] {
        let out = Command::new(bin_path())
            .args([
                &format!("in={}", in_fq.display()),
                &format!("out={}", out_p.display()),
                "maq=20",
                "maxns=2",
                "minlen=50",
                "maxlen=150",
                "ordered",
                "--threads",
                &t.to_string(),
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    }

    let b1 = fs::read(&out_t1).unwrap();
    let b2 = fs::read(&out_t2).unwrap();
    assert_eq!(b1, b2, "t=1 and --threads 2 outputs must match byte-for-byte");
    let recs = read_fastq_records(&out_t1);
    assert!(recs.len() > 3500 && recs.len() < 4200);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_entropy_single_n_kept_all_n_dropped() {
    let dir = temp_dir("entropy_n");
    let in_fq = dir.join("in.fq");
    let out_fq = dir.join("out.fq");

    let mut content = String::new();
    let qual = "I".repeat(150);
    for i in 0..10u64 {
        let mut s = pseudo_seq(2000 + i, 150).into_bytes();
        s[75] = b'N';
        let seq = String::from_utf8(s).unwrap();
        content.push_str(&format!("@single_n_{i}\n{seq}\n+\n{qual}\n"));
    }
    content.push_str(&format!("@all_n\n{}\n+\n{qual}\n", "N".repeat(150)));
    content.push_str(&format!("@homopolymer\n{}\n+\n{qual}\n", "A".repeat(150)));
    fs::write(&in_fq, content).unwrap();

    let out = Command::new(bin_path())
        .args([
            &format!("in={}", in_fq.display()),
            &format!("out={}", out_fq.display()),
            "entropy=0.95",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));

    let recs = read_fastq_records(&out_fq);
    assert_eq!(recs.len(), 10, "all 10 single-N reads must pass while all-N/homopolymer drop");
    assert!(recs.iter().all(|(h, _, _)| h.starts_with("@single_n_")));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_truncated_gzip_qual_mismatch_and_unequal_pairs_fail() {
    let dir = temp_dir("io_errors");

    // 1) Create a valid .fq.gz using bbduk, then truncate 4 trailer bytes.
    let plain_fq = dir.join("good.fq");
    let valid_gz = dir.join("good.fq.gz");
    let trunc_gz = dir.join("trunc.fq.gz");
    let out_fq = dir.join("out.fq");
    let mut content = String::new();
    for i in 0..50u64 {
        let s = pseudo_seq(3000 + i, 100);
        content.push_str(&format!("@r{i}\n{s}\n+\n{}\n", "F".repeat(100)));
    }
    fs::write(&plain_fq, &content).unwrap();

    let mk_gz = Command::new(bin_path())
        .args([
            &format!("in={}", plain_fq.display()),
            &format!("out={}", valid_gz.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(mk_gz.status.success());

    let gz_bytes = fs::read(&valid_gz).unwrap();
    fs::write(&trunc_gz, &gz_bytes[..gz_bytes.len() - 4]).unwrap();

    let trunc_run = Command::new(bin_path())
        .args([
            &format!("in={}", trunc_gz.display()),
            &format!("out={}", out_fq.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(
        !trunc_run.status.success(),
        "truncated .fq.gz must fail instead of exiting 0"
    );

    // 2) FASTQ quality shorter than sequence must fail instead of padding with 'I'.
    let bad_qual = dir.join("bad_qual.fq");
    fs::write(
        &bad_qual,
        format!("@r0\n{}\n+\n{}\n", pseudo_seq(4000, 100), "F".repeat(50)),
    )
    .unwrap();
    let qual_run = Command::new(bin_path())
        .args([
            &format!("in={}", bad_qual.display()),
            &format!("out={}", out_fq.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(
        !qual_run.status.success(),
        "mismatched seq/qual length must fail"
    );

    // 3) Unequal R1/R2 counts must fail in both directions (R1 > R2 and R2 > R1).
    let fq_short = dir.join("short.fq");
    let fq_long = dir.join("long.fq");
    let s = pseudo_seq(5000, 80);
    let q = "I".repeat(80);
    fs::write(&fq_short, format!("@p1\n{s}\n+\n{q}\n")).unwrap();
    fs::write(
        &fq_long,
        format!("@p1\n{s}\n+\n{q}\n@p2\n{s}\n+\n{q}\n@p3\n{s}\n+\n{q}\n"),
    )
    .unwrap();

    let r1_longer = Command::new(bin_path())
        .args([
            &format!("in1={}", fq_long.display()),
            &format!("in2={}", fq_short.display()),
            &format!("out={}", out_fq.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(!r1_longer.status.success(), "in1 > in2 must fail");

    let r2_longer = Command::new(bin_path())
        .args([
            &format!("in1={}", fq_short.display()),
            &format!("in2={}", fq_long.display()),
            &format!("out={}", out_fq.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(!r2_longer.status.success(), "in2 > in1 must fail");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbmerge_low_complexity_non_merge_and_mix_ecco_routing() {
    let dir = temp_dir("bbmerge_p1");
    let lc_in = dir.join("low_complex.fq");
    let lc_out = dir.join("lc_merged.fq");
    let lc_unmerged = dir.join("lc_unmerged.fq");

    // 1) Low-complexity pairs ((AC)_75 / (GT)_75 and poly-A / poly-T) must NOT merge under strict.
    let ac = "AC".repeat(75);
    let gt = "GT".repeat(75);
    let pa = "A".repeat(150);
    let pt = "T".repeat(150);
    let q150 = "I".repeat(150);
    let mut lc_txt = String::new();
    for i in 0..5 {
        lc_txt.push_str(&format!(
            "@ac{i}\n{ac}\n+\n{q150}\n@ac{i}\n{gt}\n+\n{q150}\n\
             @pa{i}\n{pa}\n+\n{q150}\n@pa{i}\n{pt}\n+\n{q150}\n"
        ));
    }
    fs::write(&lc_in, lc_txt).unwrap();

    let lc_run = Command::new(bin_path())
        .args([
            "bbmerge",
            &format!("in={}", lc_in.display()),
            &format!("out={}", lc_out.display()),
            &format!("outu={}", lc_unmerged.display()),
            "strict",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(lc_run.status.success(), "{}", String::from_utf8_lossy(&lc_run.stderr));
    assert_eq!(read_fastq_records(&lc_out).len(), 0, "low-complexity pairs must not merge");
    assert_eq!(read_fastq_records(&lc_unmerged).len(), 20, "all 10 pairs must remain unmerged");

    // 2) Routing & ecco quality/accuracy: 1 overlapping pair (with 8 Q2 errors in R1 + Q30 bases)
    //    + 1 non-overlapping pair.
    let pairs_in = dir.join("mix_pairs.fq");
    let frag = pseudo_seq(7701, 200);
    let mut r1_bytes = frag[..150].as_bytes().to_vec();
    let mut q1_bytes = vec![b'?'; 150]; // Q30
    for k in 0..8 {
        let pos = 55 + k * 10;
        r1_bytes[pos] = if r1_bytes[pos] == b'A' { b'C' } else { b'A' };
        q1_bytes[pos] = b'#'; // Q2 sequencing error
    }
    let r1 = String::from_utf8(r1_bytes).unwrap();
    let q1 = String::from_utf8(q1_bytes).unwrap();
    let r2 = revcomp_str(&frag[50..200]);
    let q2 = "?".repeat(150); // Q30
    let u1 = pseudo_seq(7702, 150);
    let u2 = pseudo_seq(7703, 150);
    fs::write(
        &pairs_in,
        format!("@ov\n{r1}\n+\n{q1}\n@ov\n{r2}\n+\n{q2}\n@un\n{u1}\n+\n{q2}\n@un\n{u2}\n+\n{q2}\n"),
    )
    .unwrap();

    // 2a) Non-ecco mix=t (no outu): retains both merged (1) and unmerged pair (2) = 3 records.
    let mix_out = dir.join("non_ecco_mix.fq");
    let run_mix = Command::new(bin_path())
        .args([
            "bbmerge",
            &format!("in={}", pairs_in.display()),
            &format!("out={}", mix_out.display()),
            "mix=t",
            "vstrict",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(run_mix.status.success(), "{}", String::from_utf8_lossy(&run_mix.stderr));
    let mix_recs = read_fastq_records(&mix_out);
    assert_eq!(mix_recs.len(), 3, "non-ecco mix=t must output 1 merged + 2 unmerged records");
    assert_eq!(mix_recs[0].1, frag);
    assert_eq!(mix_recs[1].0, "@un");
    assert_eq!(mix_recs[2].0, "@un");

    // 2b) ecco=t mix=f: only overlapping corrected pair goes to out (2 records),
    //     unmerged pair goes to outu (2 records), and concordant Q30 bases are boosted to 'F' (Q37).
    let ecco_mf_out = dir.join("ecco_mixf.fq");
    let ecco_mf_outu = dir.join("ecco_mixf_u.fq");
    let run_ecco_mf = Command::new(bin_path())
        .args([
            "bbmerge",
            &format!("in={}", pairs_in.display()),
            &format!("out={}", ecco_mf_out.display()),
            &format!("outu={}", ecco_mf_outu.display()),
            "ecco=t",
            "mix=f",
            "vstrict",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(
        run_ecco_mf.status.success(),
        "{}",
        String::from_utf8_lossy(&run_ecco_mf.stderr)
    );
    let mf_out_recs = read_fastq_records(&ecco_mf_out);
    let mf_outu_recs = read_fastq_records(&ecco_mf_outu);
    assert_eq!(mf_out_recs.len(), 2, "ecco mix=f must write only overlapping pair to out");
    assert_eq!(mf_outu_recs.len(), 2, "ecco mix=f must route unmerged pair to outu");
    assert_eq!(mf_out_recs[0].1, &frag[..150], "all 8 Q2 errors in R1 must be fixed under vstrict");
    // Concordant overlap position (e.g. pos 60) must be boosted from '?' (Q30) to 'F' (Q37) even with mix=f!
    assert_eq!(mf_out_recs[0].2.as_bytes()[60], b'F');

    // 2c) ecco=t (mix omitted -> defaults to mix=t): all 4 records written to out.
    let ecco_def_out = dir.join("ecco_default.fq");
    let run_ecco_def = Command::new(bin_path())
        .args([
            "bbmerge",
            &format!("in={}", pairs_in.display()),
            &format!("out={}", ecco_def_out.display()),
            "ecco=t",
            "vstrict",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(
        run_ecco_def.status.success(),
        "{}",
        String::from_utf8_lossy(&run_ecco_def.stderr)
    );
    let def_recs = read_fastq_records(&ecco_def_out);
    assert_eq!(def_recs.len(), 4, "ecco without mix= must default to mix=t (all 4 records)");
    assert_eq!(def_recs[0].1, &frag[..150]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_clumpify_default_dupesubs_2_cli() {
    let dir = temp_dir("clumpify_subs2");
    let in_fq = dir.join("in.fq");
    let out_fq = dir.join("out.fq");

    let s1 = pseudo_seq(8801, 100);
    let s2 = pseudo_seq(8802, 100);
    let mut s1_1mm = s1.as_bytes().to_vec();
    s1_1mm[15] = if s1_1mm[15] == b'A' { b'T' } else { b'A' };
    let mut s2_1mm = s2.as_bytes().to_vec();
    s2_1mm[75] = if s2_1mm[75] == b'C' { b'G' } else { b'C' };
    let s1_1mm = String::from_utf8(s1_1mm).unwrap();
    let s2_1mm = String::from_utf8(s2_1mm).unwrap();

    // Distinct pair with 3 substitutions from both p1 and p2.
    let mut s1_3mm = s1.as_bytes().to_vec();
    for pos in [5, 30, 60] {
        s1_3mm[pos] = if s1_3mm[pos] == b'A' { b'G' } else { b'A' };
    }
    let s1_3mm = String::from_utf8(s1_3mm).unwrap();

    let q_lo = "5".repeat(100);
    let q_hi = "I".repeat(100);
    let txt = format!(
        "@p1\n{s1}\n+\n{q_lo}\n@p1\n{s2}\n+\n{q_lo}\n\
         @p2\n{s1_1mm}\n+\n{q_hi}\n@p2\n{s2_1mm}\n+\n{q_hi}\n\
         @p3\n{s1_3mm}\n+\n{q_hi}\n@p3\n{s2}\n+\n{q_hi}\n"
    );
    fs::write(&in_fq, txt).unwrap();

    // Default clumpify dedupe uses dupesubs=2 (no explicit dupesubs flag).
    let out = Command::new(bin_path())
        .args([
            "clumpify",
            &format!("in={}", in_fq.display()),
            "interleaved=t",
            &format!("out={}", out_fq.display()),
            "dedupe",
            "t=2",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let recs = read_fastq_records(&out_fq);
    assert_eq!(recs.len(), 4, "default dupesubs=2 must collapse 2-sub pair and retain 3-sub pair");
    assert_eq!(recs[0].0, "@p2");
    assert_eq!(recs[2].0, "@p3");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_mink_internal_adapter_not_trimmed_cli() {
    let dir = temp_dir("mink_internal");
    let in_fq = dir.join("in.fq");
    let out_fq = dir.join("out.fq");

    // Built-in TruSeq adapter sequence in adapters.fa.
    let truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
    let base = pseudo_seq(9901, 138);
    // Read 1 ends with internal 12-mer truseq[20..32] -> must NOT be trimmed.
    let read_internal = format!("{}{}", base, &truseq[20..32]);
    // Read 2 ends with prefix tip 12-mer truseq[0..12] -> MUST be trimmed to 138 bp.
    let read_tip = format!("{}{}", base, &truseq[..12]);
    let q = "I".repeat(150);

    fs::write(
        &in_fq,
        format!("@internal\n{read_internal}\n+\n{q}\n@tip\n{read_tip}\n+\n{q}\n"),
    )
    .unwrap();

    let out = Command::new(bin_path())
        .args([
            &format!("in={}", in_fq.display()),
            &format!("out={}", out_fq.display()),
            "ref=adapters",
            "ktrim=r",
            "k=23",
            "mink=11",
            "hdist=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let recs = read_fastq_records(&out_fq);
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].1.len(), 150, "internal adapter L-mer at read tip must not be trimmed");
    assert_eq!(recs[1].1.len(), 138, "true adapter prefix tip must be trimmed");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_multiline_fasta_in_and_fasta_out_extensions() {
    let dir = temp_dir("fasta_io");
    let in_fa = dir.join("wrapped.fa");
    let s1 = pseudo_seq(1101, 120);
    let s2 = pseudo_seq(1102, 90);
    let wrapped = format!(
        ">ctg1 desc\n{}\n{}\n>ctg2\n{}\n{}\n",
        &s1[..60],
        &s1[60..],
        &s2[..45],
        &s2[45..]
    );
    fs::write(&in_fa, wrapped).unwrap();

    // Test plain FASTA extensions (.fa, .fna, .fasta).
    for ext in ["fa", "fna", "fasta"] {
        let out_p = dir.join(format!("out.{ext}"));
        let run = Command::new(bin_path())
            .args([
                &format!("in={}", in_fa.display()),
                &format!("out={}", out_p.display()),
                "t=2",
            ])
            .output()
            .unwrap();
        assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
        let txt = fs::read_to_string(&out_p).unwrap();
        assert_eq!(txt, format!(">ctg1 desc\n{s1}\n>ctg2\n{s2}\n"));
    }

    // Test gzipped FASTA extensions (.fa.gz, .fna.gz, .fasta.gz) via round-trip read back.
    for ext in ["fa.gz", "fna.gz", "fasta.gz"] {
        let out_gz = dir.join(format!("out.{ext}"));
        let roundtrip = dir.join(format!("rt_{ext}.fa"));
        let run = Command::new(bin_path())
            .args([
                &format!("in={}", in_fa.display()),
                &format!("out={}", out_gz.display()),
                "t=1",
            ])
            .output()
            .unwrap();
        assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
        let gz_bytes = fs::read(&out_gz).unwrap();
        assert_eq!(&gz_bytes[..2], &[0x1f, 0x8b], "must write gzipped {ext}");

        let dec = Command::new(bin_path())
            .args([
                &format!("in={}", out_gz.display()),
                &format!("out={}", roundtrip.display()),
                "t=1",
            ])
            .output()
            .unwrap();
        assert!(dec.status.success(), "{}", String::from_utf8_lossy(&dec.stderr));
        assert_eq!(
            fs::read_to_string(&roundtrip).unwrap(),
            format!(">ctg1 desc\n{s1}\n>ctg2\n{s2}\n")
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbmerge_auto_unsupported_extension_flags_warn_and_help() {
    let dir = temp_dir("bbmerge_auto_warn");
    let in_fq = dir.join("pairs.fq");
    let out_fq = dir.join("merged.fq");

    let frag = pseudo_seq(1201, 180);
    let r1 = &frag[..120];
    let r2 = revcomp_str(&frag[60..180]);
    let q = "I".repeat(120);
    fs::write(&in_fq, format!("@p1\n{r1}\n+\n{q}\n@p1\n{r2}\n+\n{q}\n")).unwrap();

    // --help documents that extend2=, rem, k=, prefilter= are not implemented.
    let help = Command::new(bin_path())
        .args(["bbmerge-auto", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    let help_txt = String::from_utf8_lossy(&help.stderr);
    for flag in ["extend2=", "rem", "k=", "prefilter="] {
        assert!(
            help_txt.contains(flag),
            "bbmerge --help must mention {flag}: {help_txt}"
        );
    }

    // Passing extension flags emits a clear [WARNING] on stderr while overlap-merging cleanly.
    let run = Command::new(bin_path())
        .args([
            "bbmerge-auto",
            &format!("in={}", in_fq.display()),
            &format!("out={}", out_fq.display()),
            "rem",
            "k=62",
            "extend2=50",
            "prefilter=2",
            "strict",
            "t=1",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{stderr}");
    assert!(stderr.contains("[WARNING]"), "expected warning on stderr: {stderr}");
    for flag in ["extend2", "rem", "k", "prefilter"] {
        assert!(stderr.contains(flag), "warning must name '{flag}': {stderr}");
    }
    let recs = read_fastq_records(&out_fq);
    assert_eq!(recs.len(), 1);
    assert_eq!(recs[0].1, frag);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_qin_auto_phred64_qtrim_and_n_base_q0_cli() {
    let dir = temp_dir("qin64_nq0");
    let in_p64 = dir.join("phred64.fq");
    let out_auto = dir.join("out_auto.fq");
    let out_implicit = dir.join("out_implicit.fq");

    // 70 bp Q40 ('h' = 104) with one N at pos 20 + 30 bp Q2 ('B' = 66) tail.
    let mut seq = pseudo_seq(1301, 100).into_bytes();
    seq[20] = b'N';
    let seq = String::from_utf8(seq).unwrap();
    let qual_p64 = format!("{}{}", "h".repeat(70), "B".repeat(30));
    fs::write(&in_p64, format!("@r1\n{seq}\n+\n{qual_p64}\n")).unwrap();

    for (out_path, extra) in [(&out_auto, Some("qin=auto")), (&out_implicit, None)] {
        let mut args = vec![
            format!("in={}", in_p64.display()),
            format!("out={}", out_path.display()),
            "qtrim=r".to_string(),
            "trimq=10".to_string(),
            "t=1".to_string(),
        ];
        if let Some(flag) = extra {
            args.push(flag.to_string());
        }
        let run = Command::new(bin_path()).args(&args).output().unwrap();
        assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
        let recs = read_fastq_records(out_path);
        assert_eq!(recs.len(), 1);
        assert_eq!(
            recs[0].1.len(),
            70,
            "Phred+64 Q2 ('B') tail must be trimmed under qtrim=r trimq=10"
        );
        let qbytes = recs[0].2.as_bytes();
        assert_eq!(qbytes[0], b'I', "Phred+64 'h' must convert to Phred+33 'I'");
        assert_eq!(qbytes[20], b'!', "N base quality must be normalized to Q0 ('!')");
    }

    // Phred+33 read with N/n at Q2 ('#') and Q40 ('I') -> both normalized to '!' (Q0).
    let in_n = dir.join("n_q0.fq");
    let out_n = dir.join("n_q0_out.fq");
    let mut s = pseudo_seq(1302, 80).into_bytes();
    s[10] = b'N';
    s[40] = b'n';
    let s = String::from_utf8(s).unwrap();
    let mut q = vec![b'I'; 80];
    q[10] = b'#';
    q[40] = b'I';
    let q = String::from_utf8(q).unwrap();
    fs::write(&in_n, format!("@rn\n{s}\n+\n{q}\n")).unwrap();

    let run_n = Command::new(bin_path())
        .args([
            &format!("in={}", in_n.display()),
            &format!("out={}", out_n.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(run_n.status.success(), "{}", String::from_utf8_lossy(&run_n.stderr));
    let n_recs = read_fastq_records(&out_n);
    assert_eq!(n_recs.len(), 1);
    assert_eq!(n_recs[0].2.as_bytes()[10], b'!');
    assert_eq!(n_recs[0].2.as_bytes()[40], b'!');
    assert_eq!(n_recs[0].2.as_bytes()[0], b'I');

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_qin_auto_split_matches_interleaved_and_explicit_33() {
    let dir = temp_dir("qin_auto_split_vs_inter");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let inter = dir.join("inter.fq");
    fs::write(&r1, "@p1/1\nAC\n+\nKK\n").unwrap();
    fs::write(&r2, "@p1/2\nGT\n+\n!!\n").unwrap();
    fs::write(&inter, "@p1/1\nAC\n+\nKK\n@p1/2\nGT\n+\n!!\n").unwrap();

    // Split with qin=auto, omitted qin, and explicit qin=33 must all emit KK and !!.
    for (label, extra) in [
        ("split_auto", Some("qin=auto")),
        ("split_omitted", None),
        ("split_explicit33", Some("qin=33")),
    ] {
        let o1 = dir.join(format!("{label}_1.fq"));
        let o2 = dir.join(format!("{label}_2.fq"));
        let mut args = vec![
            format!("in={}", r1.display()),
            format!("in2={}", r2.display()),
            format!("out={}", o1.display()),
            format!("out2={}", o2.display()),
            "minlen=1".to_string(),
            "t=1".to_string(),
        ];
        if let Some(f) = extra {
            args.push(f.to_string());
        }
        let run = Command::new(bin_path()).args(&args).output().unwrap();
        assert!(run.status.success(), "{label}: {}", String::from_utf8_lossy(&run.stderr));
        let recs1 = read_fastq_records(&o1);
        let recs2 = read_fastq_records(&o2);
        assert_eq!(recs1[0].2, "KK", "{label} corrupted R1 quality");
        assert_eq!(recs2[0].2, "!!", "{label} corrupted R2 quality");
    }

    // Reversed split (low byte in R1, high byte in R2) produces the same +33 decision.
    let rev_o1 = dir.join("rev_1.fq");
    let rev_o2 = dir.join("rev_2.fq");
    let run_rev = Command::new(bin_path())
        .args([
            &format!("in={}", r2.display()),
            &format!("in2={}", r1.display()),
            &format!("out={}", rev_o1.display()),
            &format!("out2={}", rev_o2.display()),
            "qin=auto",
            "minlen=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(run_rev.status.success(), "{}", String::from_utf8_lossy(&run_rev.stderr));
    assert_eq!(read_fastq_records(&rev_o1)[0].2, "!!");
    assert_eq!(read_fastq_records(&rev_o2)[0].2, "KK");

    // Interleaved matches split.
    let inter_out = dir.join("inter_out.fq");
    let run_inter = Command::new(bin_path())
        .args([
            &format!("in={}", inter.display()),
            &format!("out={}", inter_out.display()),
            "qin=auto",
            "minlen=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(run_inter.status.success(), "{}", String::from_utf8_lossy(&run_inter.stderr));
    let inter_recs = read_fastq_records(&inter_out);
    assert_eq!(inter_recs.len(), 2);
    assert_eq!(inter_recs[0].2, "KK");
    assert_eq!(inter_recs[1].2, "!!");

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn test_bbduk_gzip_finish_failure_exits_nonzero() {
    let dir = temp_dir("gz_finish_fail");
    let in_fq = dir.join("in.fq");
    fs::write(&in_fq, "@r1\nACGT\n+\nIIII\n").unwrap();

    if std::path::Path::new("/dev/full").exists() {
        let full_gz = dir.join("full.fq.gz");
        std::os::unix::fs::symlink("/dev/full", &full_gz).unwrap();
        let run = Command::new(bin_path())
            .args([
                &format!("in={}", in_fq.display()),
                &format!("out={}", full_gz.display()),
                "minlen=1",
                "t=1",
            ])
            .output()
            .unwrap();
        assert!(
            !run.status.success(),
            "bbduk must exit non-zero when gzip finalization fails on /dev/full"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_overwrite_false_preserves_existing_outputs() {
    let dir = temp_dir("ow_false");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    fs::write(&r1, "@r1/1\nACGT\n+\nIIII\n").unwrap();
    fs::write(&r2, "@r1/2\nTGCA\n+\nIIII\n").unwrap();

    // Single-file protection with both ow=f and overwrite=f.
    for flag in ["ow=f", "overwrite=f"] {
        let existing = dir.join(format!("existing_{}.fq", flag.replace('=', "_")));
        fs::write(&existing, "KEEP").unwrap();
        let run = Command::new(bin_path())
            .args([
                &format!("in={}", r1.display()),
                &format!("out={}", existing.display()),
                flag,
                "minlen=1",
                "t=1",
            ])
            .output()
            .unwrap();
        assert!(!run.status.success(), "{flag} must reject existing output");
        assert_eq!(fs::read_to_string(&existing).unwrap(), "KEEP");
    }

    // Paired output where out1 is fresh and out2 already exists: must fail without creating out1.
    let fresh_out1 = dir.join("fresh_out1.fq");
    let existing_out2 = dir.join("existing_out2.fq");
    fs::write(&existing_out2, "KEEP_MATE2").unwrap();
    let run_pair = Command::new(bin_path())
        .args([
            &format!("in={}", r1.display()),
            &format!("in2={}", r2.display()),
            &format!("out={}", fresh_out1.display()),
            &format!("out2={}", existing_out2.display()),
            "ow=f",
            "minlen=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(!run_pair.status.success(), "ow=f must reject existing out2");
    assert_eq!(fs::read_to_string(&existing_out2).unwrap(), "KEEP_MATE2");
    assert!(!fresh_out1.exists(), "out1 must not be created when out2 exists");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_null_out1_writes_out2_and_outm2() {
    let dir = temp_dir("null_out1_out2");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let ref_fa = dir.join("ref.fa");
    // Pair 1 matches ref; Pair 2 passes.
    fs::write(
        &r1,
        "@hit/1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n@pass/1\nTTTTTTTTTTTTTTTTTTTT\n+\nIIIIIIIIIIIIIIIIIIII\n",
    )
    .unwrap();
    fs::write(
        &r2,
        "@hit/2\nCCCCCCCCCCCCCCCCCCCC\n+\nJJJJJJJJJJJJJJJJJJJJ\n@pass/2\nGGGGGGGGGGGGGGGGGGGG\n+\nKKKKKKKKKKKKKKKKKKKK\n",
    )
    .unwrap();
    fs::write(&ref_fa, ">target\nACGTACGTACGTACGTACGT\n").unwrap();

    // out=null out2=pass2.fq and outm=null outm2=match2.fq.
    let pass2 = dir.join("pass2.fq");
    let match2 = dir.join("match2.fq");
    let run = Command::new(bin_path())
        .args([
            &format!("in={}", r1.display()),
            &format!("in2={}", r2.display()),
            &format!("ref={}", ref_fa.display()),
            "k=15",
            "out=null",
            &format!("out2={}", pass2.display()),
            "outm=null",
            &format!("outm2={}", match2.display()),
            "minlen=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let p2 = read_fastq_records(&pass2);
    let m2 = read_fastq_records(&match2);
    assert_eq!(p2.len(), 1);
    assert_eq!(p2[0].0, "@pass/2");
    assert_eq!(p2[0].1, "GGGGGGGGGGGGGGGGGGGG");
    assert_eq!(m2.len(), 1);
    assert_eq!(m2[0].0, "@hit/2");
    assert_eq!(m2[0].1, "CCCCCCCCCCCCCCCCCCCC");

    // Also verify out1=pass1.fq out2=null and outm1=match1.fq outm2=null.
    let pass1 = dir.join("pass1.fq");
    let match1 = dir.join("match1.fq");
    let run2 = Command::new(bin_path())
        .args([
            &format!("in={}", r1.display()),
            &format!("in2={}", r2.display()),
            &format!("ref={}", ref_fa.display()),
            "k=15",
            &format!("out={}", pass1.display()),
            "out2=null",
            &format!("outm={}", match1.display()),
            "outm2=null",
            "minlen=1",
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(run2.status.success(), "{}", String::from_utf8_lossy(&run2.stderr));
    // With out2=null, out= receives interleaved pairs (R1 + R2).
    assert_eq!(read_fastq_records(&pass1).len(), 2);
    assert_eq!(read_fastq_records(&match1).len(), 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bbduk_path_collision_preserves_inputs() {
    let dir = temp_dir("bbduk_collision");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let r1_bytes = b"@r1/1\nACGT\n+\nIIII\n";
    let r2_bytes = b"@r1/2\nTGCA\n+\nJJJJ\n";
    fs::write(&r1, r1_bytes).unwrap();
    fs::write(&r2, r2_bytes).unwrap();

    // Same-path, crossed-mate, and duplicate-output collisions.
    let cases = vec![
        vec![format!("in={}", r1.display()), format!("out={}", r1.display()), "minlen=1".into(), "t=1".into()],
        vec![
            format!("in={}", r1.display()),
            format!("in2={}", r2.display()),
            format!("out={}", r2.display()),
            format!("out2={}", r1.display()),
            "minlen=1".into(),
            "t=1".into(),
        ],
        vec![
            format!("in={}", r1.display()),
            format!("in2={}", r2.display()),
            format!("out={}", dir.join("dup.fq").display()),
            format!("out2={}", dir.join("dup.fq").display()),
            "minlen=1".into(),
            "t=1".into(),
        ],
    ];
    for args in cases {
        let run = Command::new(bin_path()).args(&args).output().unwrap();
        assert!(!run.status.success(), "collision must fail for {:?}", args);
        assert_eq!(fs::read(&r1).unwrap(), r1_bytes);
        assert_eq!(fs::read(&r2).unwrap(), r2_bytes);
    }

    #[cfg(unix)]
    {
        let hard = dir.join("hard.fq");
        let sym = dir.join("sym.fq");
        fs::hard_link(&r1, &hard).unwrap();
        std::os::unix::fs::symlink(&r1, &sym).unwrap();
        for alias in [&hard, &sym] {
            let run = Command::new(bin_path())
                .args([
                    &format!("in={}", r1.display()),
                    &format!("out={}", alias.display()),
                    "minlen=1",
                    "t=1",
                ])
                .output()
                .unwrap();
            assert!(!run.status.success(), "alias collision must fail for {}", alias.display());
            assert_eq!(fs::read(&r1).unwrap(), r1_bytes);
        }
    }

    let _ = fs::remove_dir_all(&dir);
}
