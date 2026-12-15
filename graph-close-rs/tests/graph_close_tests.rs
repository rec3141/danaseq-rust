use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;

use graph_close_rs::align::{
    collect_bam_evidence, collect_paf_evidence, collect_sam_evidence, AlignmentEvidence,
    VerifyConfig,
};
use graph_close_rs::close::{close_graph, write_close_outputs, CloseConfig, ClosureKind, ClosureStatus};
use graph_close_rs::detangle::{detangle_bins, write_detangle_outputs, DetangleConfig};
use graph_close_rs::gfa::{parse_gfa_cigar, revcomp, GfaGraph};
use graph_close_rs::zlib::compress_bgzf;

fn make_pseudo_dna(len: usize, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xBF58_476D_1CE4_E5B9;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x ^= x >> 30;
        x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x ^= x >> 27;
        x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^= x >> 31;
        out.push(BASES[(x & 3) as usize]);
    }
    out
}

/// Checks if `cand` equals any circular rotation of `truth` (on either strand).
fn is_circular_match(cand: &[u8], truth: &[u8]) -> bool {
    if cand.len() != truth.len() {
        return false;
    }
    let doubled: Vec<u8> = truth.iter().chain(truth.iter()).copied().collect();
    if doubled.windows(cand.len()).any(|w| w == cand) {
        return true;
    }
    let rc = revcomp(cand);
    doubled.windows(rc.len()).any(|w| w == rc.as_slice())
}

fn temp_test_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "graph_close_rs_test_{}_{}",
        tag,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Builds a minimal valid BGZF-compressed BAM file from a list of `(ref_id, pos0, flag, mapq, qname, cigar_ops)`.
fn build_test_bam(
    refs: &[(&str, usize)],
    records: &[(i32, i32, u16, u8, &str, Vec<(u32, u32)>)],
) -> Vec<u8> {
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let header_txt = b"@HD\tVN:1.6\tSO:unsorted\n";
    raw.extend_from_slice(&(header_txt.len() as u32).to_le_bytes());
    raw.extend_from_slice(header_txt);
    raw.extend_from_slice(&(refs.len() as u32).to_le_bytes());
    for (name, len) in refs {
        let nlen = name.len() + 1;
        raw.extend_from_slice(&(nlen as u32).to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.push(0);
        raw.extend_from_slice(&(*len as u32).to_le_bytes());
    }
    for (ref_id, pos, flag, mapq, qname, ops) in records {
        let mut rec = Vec::new();
        rec.extend_from_slice(&ref_id.to_le_bytes());
        rec.extend_from_slice(&pos.to_le_bytes());
        let l_read_name = (qname.len() + 1) as u8;
        rec.push(l_read_name);
        rec.push(*mapq);
        rec.extend_from_slice(&0u16.to_le_bytes()); // bin
        rec.extend_from_slice(&(ops.len() as u16).to_le_bytes());
        rec.extend_from_slice(&flag.to_le_bytes());
        rec.extend_from_slice(&0u32.to_le_bytes()); // l_seq = 0 (CIGAR carries lengths)
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        rec.extend_from_slice(&0i32.to_le_bytes()); // tlen
        rec.extend_from_slice(qname.as_bytes());
        rec.push(0);
        for &(op, len) in ops {
            let word = (len << 4) | (op & 0xF);
            rec.extend_from_slice(&word.to_le_bytes());
        }
        raw.extend_from_slice(&(rec.len() as u32).to_le_bytes());
        raw.extend_from_slice(&rec);
    }
    compress_bgzf(&raw).unwrap()
}

#[test]
fn test_gfa_cigar_overlap_trimming_self_loop() {
    assert_eq!(parse_gfa_cigar("77M"), (77, 77));
    assert_eq!(parse_gfa_cigar("50M2D25M"), (77, 75));
    assert_eq!(parse_gfa_cigar("*"), (0, 0));

    let true_circ = make_pseudo_dna(5000, 11);
    let ov = 77usize;
    let mut seg_seq = true_circ.clone();
    seg_seq.extend_from_slice(&true_circ[..ov]);

    let gfa_txt = format!(
        "H\tVN:Z:1.0\nS\tutg1\t{}\tLN:i:{}\tdp:f:42.5\nL\tutg1\t+\tutg1\t+\t{}M\tRC:i:18\n",
        String::from_utf8(seg_seq).unwrap(),
        true_circ.len() + ov,
        ov
    );
    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    let ev = AlignmentEvidence::empty(graph.segments.len());
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 1], &CloseConfig::default());

    assert_eq!(summary.n_closed_verified, 1);
    assert_eq!(reps.len(), 1);
    assert_eq!(reps[0].status, ClosureStatus::ClosedVerified);
    assert_eq!(reps[0].kind, ClosureKind::SelfLoop);
    assert_eq!(reps[0].length_bp, 5000);
    assert_eq!(reps[0].overlap_trimmed_bp, 77);
    assert_eq!(reps[0].sequence, true_circ);
}

#[test]
fn test_c4_multicopy_small_plasmid_full_circle_hifi_reads() {
    // 8 kb multi-copy plasmid at 300x depth spanned by 12 kb HiFi reads (longer than plasmid).
    let dir = temp_test_dir("c4_plasmid");
    let true_plasmid = make_pseudo_dna(8000, 29);
    let ov = 55usize;
    let mut seg_seq = true_plasmid.clone();
    seg_seq.extend_from_slice(&true_plasmid[..ov]);

    let gfa_path = dir.join("plasmid.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(
        gf,
        "S\tplasmid_1\t{}\tLN:i:{}\tdp:f:300.0",
        String::from_utf8(seg_seq).unwrap(),
        8000 + ov
    )
    .unwrap();
    writeln!(gf, "L\tplasmid_1\t+\tplasmid_1\t+\t{}M\tRC:i:0", ov).unwrap();

    // Simulate 5 HiFi reads of length 12 kb wrapping around the 8 kb plasmid origin in PAF.
    // Each read aligns [0..8000] on query [0..8000], then wraps to [0..4000] on query [8000..12000].
    let paf_path = dir.join("hifi.paf");
    let mut pf = File::create(&paf_path).unwrap();
    let slen = 8000 + ov;
    for r in 0..5 {
        writeln!(
            pf,
            "hifi_read_{r}\t12000\t0\t8055\t+\tplasmid_1\t{slen}\t0\t{slen}\t8055\t8055\t60\ttp:A:P"
        )
        .unwrap();
        writeln!(
            pf,
            "hifi_read_{r}\t12000\t8000\t12000\t+\tplasmid_1\t{slen}\t0\t4000\t4000\t4000\t60\ttp:A:P"
        )
        .unwrap();
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let ev = collect_paf_evidence(&paf_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 1], &CloseConfig::default());

    assert_eq!(summary.n_closed_verified, 1);
    assert_eq!(reps[0].status, ClosureStatus::ClosedVerified);
    assert_eq!(reps[0].kind, ClosureKind::SelfLoop);
    assert_eq!(reps[0].length_bp, 8000);
    assert_eq!(reps[0].min_link_spanning, 5);
    assert_eq!(reps[0].evidence, "full_circle_read");
    assert!(is_circular_match(&reps[0].sequence, &true_plasmid));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_two_copy_direct_repeat_bridged_chromosome_exact_sequence() {
    // True circular chromosome: Arm1 (12 kb) + Rep (2 kb) + Arm2 (10 kb) + Rep (2 kb) = 26 kb.
    let dir = temp_test_dir("repeat_direct");
    let k = 55usize;
    let arm1_core = make_pseudo_dna(12_000, 101);
    let rep_core = make_pseudo_dna(2_000, 202);
    let arm2_core = make_pseudo_dna(10_000, 303);

    let mut true_chrom = Vec::new();
    true_chrom.extend_from_slice(&arm1_core);
    true_chrom.extend_from_slice(&rep_core);
    true_chrom.extend_from_slice(&arm2_core);
    true_chrom.extend_from_slice(&rep_core);
    assert_eq!(true_chrom.len(), 26_000);

    // Construct exact k-overlap GFA segments:
    // Arm1 = rep_suffix(k) + arm1_core + rep_prefix(k) -> Wait: simpler exact convention:
    // Each segment carries its core + k-bp prefix of the following segment so every link has kM!
    let mut seg_arm1 = arm1_core.clone();
    seg_arm1.extend_from_slice(&rep_core[..k]);
    let mut seg_arm2 = arm2_core.clone();
    seg_arm2.extend_from_slice(&rep_core[..k]);
    // Because Rep enters Arm1 AND Arm2 which have distinct prefixes, use 0M after Rep and kM into Rep!
    let gfa_path = dir.join("repeat.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(
        gf,
        "S\tarm1\t{}\tLN:i:{}\tdp:f:50.0",
        String::from_utf8(seg_arm1.clone()).unwrap(),
        seg_arm1.len()
    )
    .unwrap();
    writeln!(
        gf,
        "S\trep\t{}\tLN:i:{}\tdp:f:100.0",
        String::from_utf8(rep_core.clone()).unwrap(),
        rep_core.len()
    )
    .unwrap();
    writeln!(
        gf,
        "S\tarm2\t{}\tLN:i:{}\tdp:f:50.0",
        String::from_utf8(seg_arm2.clone()).unwrap(),
        seg_arm2.len()
    )
    .unwrap();
    writeln!(gf, "L\tarm1\t+\trep\t+\t{}M", k).unwrap();
    writeln!(gf, "L\trep\t+\tarm2\t+\t0M").unwrap();
    writeln!(gf, "L\tarm2\t+\trep\t+\t{}M", k).unwrap();
    writeln!(gf, "L\trep\t+\tarm1\t+\t0M").unwrap();

    // Generate spanning long reads in PAF crossing BOTH copies of Rep:
    // 4 reads crossing arm1+ -> rep+ -> arm2+, and 4 reads crossing arm2+ -> rep+ -> arm1+.
    let paf_path = dir.join("spans.paf");
    let mut pf = File::create(&paf_path).unwrap();
    let l1 = seg_arm1.len();
    let lr = rep_core.len();
    let l2 = seg_arm2.len();
    for i in 0..4 {
        // Read length 5000: 1500 bp arm1 end -> 2000 bp rep -> 1500 bp arm2 start.
        writeln!(
            pf,
            "bridge_12_{i}\t5000\t0\t1555\t+\tarm1\t{l1}\t{}\t{l1}\t1555\t1555\t60\ttp:A:P",
            l1 - 1555
        )
        .unwrap();
        writeln!(
            pf,
            "bridge_12_{i}\t5000\t1500\t3500\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P"
        )
        .unwrap();
        writeln!(
            pf,
            "bridge_12_{i}\t5000\t3500\t5000\t+\tarm2\t{l2}\t0\t1500\t1500\t1500\t60\ttp:A:P"
        )
        .unwrap();

        // Cross copy 2: arm2 end -> rep -> arm1 start.
        writeln!(
            pf,
            "bridge_21_{i}\t5000\t0\t1555\t+\tarm2\t{l2}\t{}\t{l2}\t1555\t1555\t60\ttp:A:P",
            l2 - 1555
        )
        .unwrap();
        writeln!(
            pf,
            "bridge_21_{i}\t5000\t1500\t3500\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P"
        )
        .unwrap();
        writeln!(
            pf,
            "bridge_21_{i}\t5000\t3500\t5000\t+\tarm1\t{l1}\t0\t1500\t1500\t1500\t60\ttp:A:P"
        )
        .unwrap();
    }
    // Add background depth reads covering full arms so flank depths are balanced.
    for i in 0..10 {
        writeln!(pf, "bg1_{i}\t{l1}\t0\t{l1}\t+\tarm1\t{l1}\t0\t{l1}\t{l1}\t{l1}\t60\ttp:A:P").unwrap();
        writeln!(pf, "bg2_{i}\t{l2}\t0\t{l2}\t+\tarm2\t{l2}\t0\t{l2}\t{l2}\t{l2}\t60\ttp:A:P").unwrap();
        writeln!(pf, "bgr_{i}\t{lr}\t0\t{lr}\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P").unwrap();
        writeln!(pf, "bgr2_{i}\t{lr}\t0\t{lr}\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P").unwrap();
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let ev = collect_paf_evidence(&paf_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 3], &CloseConfig::default());

    assert_eq!(summary.n_closed_verified, 1);
    assert_eq!(summary.n_repeat_bridged, 1);
    assert_eq!(reps[0].status, ClosureStatus::ClosedVerified);
    assert_eq!(reps[0].kind, ClosureKind::RepeatBridgedDirect);
    assert_eq!(reps[0].length_bp, 26_000);
    assert_eq!(reps[0].overlap_trimmed_bp, 2 * k);
    assert_eq!(reps[0].min_bridge_spanning, Some(4));
    assert!(is_circular_match(&reps[0].sequence, &true_chrom));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_two_copy_inverted_repeat_bridged_chromosome() {
    let dir = temp_test_dir("repeat_inverted");
    let arm1 = make_pseudo_dna(8000, 401);
    let rep = make_pseudo_dna(1500, 402);
    let arm2 = make_pseudo_dna(7000, 403);

    let mut true_chrom = Vec::new();
    true_chrom.extend_from_slice(&arm1);
    true_chrom.extend_from_slice(&rep);
    true_chrom.extend_from_slice(&arm2);
    true_chrom.extend_from_slice(&revcomp(&rep));

    let gfa_path = dir.join("inv.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(gf, "S\tarm1\t{}\tLN:i:8000\tdp:f:40.0", String::from_utf8(arm1).unwrap()).unwrap();
    writeln!(gf, "S\trep\t{}\tLN:i:1500\tdp:f:80.0", String::from_utf8(rep).unwrap()).unwrap();
    writeln!(gf, "S\tarm2\t{}\tLN:i:7000\tdp:f:40.0", String::from_utf8(arm2).unwrap()).unwrap();
    writeln!(gf, "L\tarm1\t+\trep\t+\t0M").unwrap();
    writeln!(gf, "L\trep\t+\tarm2\t+\t0M").unwrap();
    writeln!(gf, "L\tarm2\t+\trep\t-\t0M").unwrap();
    writeln!(gf, "L\trep\t-\tarm1\t+\t0M").unwrap();

    let paf_path = dir.join("inv.paf");
    let mut pf = File::create(&paf_path).unwrap();
    for i in 0..3 {
        // arm1+ -> rep+ -> arm2+
        writeln!(pf, "inv_a_{i}\t4000\t0\t1200\t+\tarm1\t8000\t6800\t8000\t1200\t1200\t60\ttp:A:P").unwrap();
        writeln!(pf, "inv_a_{i}\t4000\t1200\t2700\t+\trep\t1500\t0\t1500\t1500\t1500\t0\ttp:A:P").unwrap();
        writeln!(pf, "inv_a_{i}\t4000\t2700\t4000\t+\tarm2\t7000\t0\t1300\t1300\t1300\t60\ttp:A:P").unwrap();
        // arm2+ -> rep- -> arm1+
        writeln!(pf, "inv_b_{i}\t4000\t0\t1200\t+\tarm2\t7000\t5800\t7000\t1200\t1200\t60\ttp:A:P").unwrap();
        writeln!(pf, "inv_b_{i}\t4000\t1200\t2700\t-\trep\t1500\t0\t1500\t1500\t1500\t0\ttp:A:P").unwrap();
        writeln!(pf, "inv_b_{i}\t4000\t2700\t4000\t+\tarm1\t8000\t0\t1300\t1300\t1300\t60\ttp:A:P").unwrap();
    }
    for i in 0..8 {
        writeln!(pf, "bg1_{i}\t8000\t0\t8000\t+\tarm1\t8000\t0\t8000\t8000\t8000\t60\ttp:A:P").unwrap();
        writeln!(pf, "bg2_{i}\t7000\t0\t7000\t+\tarm2\t7000\t0\t7000\t7000\t7000\t60\ttp:A:P").unwrap();
        writeln!(pf, "bgr1_{i}\t1500\t0\t1500\t+\trep\t1500\t0\t1500\t1500\t1500\t0\ttp:A:P").unwrap();
        writeln!(pf, "bgr2_{i}\t1500\t0\t1500\t+\trep\t1500\t0\t1500\t1500\t1500\t0\ttp:A:P").unwrap();
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let ev = collect_paf_evidence(&paf_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, _) = close_graph(&graph, &ev, &vec![None; 3], &CloseConfig::default());

    assert_eq!(reps.len(), 1);
    assert_eq!(reps[0].status, ClosureStatus::ClosedVerified);
    assert_eq!(reps[0].kind, ClosureKind::RepeatBridgedInverted);
    assert_eq!(reps[0].length_bp, true_chrom.len());
    assert!(is_circular_match(&reps[0].sequence, &true_chrom));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_false_circle_rejected_with_zero_spanning_reads_and_bam_verification() {
    // 202 kb false self-loop (0 spanning reads, interior reads only) vs 20 kb genuine self-loop (3 spanning reads in BGZF BAM).
    let dir = temp_test_dir("false_circle_bam");
    let false_seq = make_pseudo_dna(202_000, 501);
    let true_seq = make_pseudo_dna(20_000, 502);

    let gfa_path = dir.join("mixed.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(gf, "S\tfalse_202k\t{}\tLN:i:202000\tdp:f:35.0", String::from_utf8(false_seq).unwrap()).unwrap();
    writeln!(gf, "S\ttrue_20k\t{}\tLN:i:20000\tdp:f:60.0", String::from_utf8(true_seq).unwrap()).unwrap();
    writeln!(gf, "L\tfalse_202k\t+\tfalse_202k\t+\t0M\tRC:i:5").unwrap();
    writeln!(gf, "L\ttrue_20k\t+\ttrue_20k\t+\t0M\tRC:i:0").unwrap();

    // Build genuine BGZF BAM:
    // - false_202k: interior reads only (0 reads crossing the 202000->0 seam).
    // - true_20k: 3 split reads crossing 18500..20000 (1500M1500S) + 0..1500 (1500H1500M) + uniform depth.
    let mut records = Vec::new();
    for i in 0..5 {
        records.push((0, 50000 + i * 10000, 0, 60, "interior_false", vec![(0, 8000)]));
    }
    records.push((0, 0, 0, 60, "left_only_false", vec![(0, 4000)]));
    records.push((0, 198_000, 0, 60, "right_only_false", vec![(0, 4000)]));

    // True 20k plasmid: 3 distinct split reads spanning the seam.
    let names = ["span_r0", "span_r1", "span_r2"];
    for name in names {
        // Primary: 1500M + 1500S ending at 20000 (pos 18500).
        records.push((1, 18_500, 0, 60, name, vec![(0, 1500), (4, 1500)]));
        // Supplementary (0x800): 1500H + 1500M starting at 0.
        records.push((1, 0, 0x800, 60, name, vec![(5, 1500), (0, 1500)]));
    }
    // Depth coverage on left & right flanks of true_20k.
    records.push((1, 0, 0, 60, "cov_left", vec![(0, 5000)]));
    records.push((1, 15_000, 0, 60, "cov_right", vec![(0, 5000)]));

    let bam_bytes = build_test_bam(&[("false_202k", 202_000), ("true_20k", 20_000)], &records);
    let bam_path = dir.join("reads.bam");
    fs::write(&bam_path, bam_bytes).unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let cfg_v = VerifyConfig {
        threads: 2,
        ..VerifyConfig::default()
    };
    let ev = collect_bam_evidence(&bam_path, &graph, &cfg_v).unwrap();
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 2], &CloseConfig::default());

    assert_eq!(summary.n_closed_verified, 1);
    assert_eq!(summary.n_candidate_only, 1);

    let true_rep = reps.iter().find(|r| r.path_str == "true_20k+").unwrap();
    assert_eq!(true_rep.status, ClosureStatus::ClosedVerified);
    assert_eq!(true_rep.min_link_spanning, 3);

    let false_rep = reps.iter().find(|r| r.path_str == "false_202k+").unwrap();
    assert_eq!(false_rep.status, ClosureStatus::CandidateOnly);
    assert_eq!(false_rep.min_link_spanning, 0);
    assert_eq!(false_rep.evidence, "insufficient_spanning_reads");

    write_close_outputs(dir.join("out"), &reps, &CloseConfig::default()).unwrap();
    assert!(dir.join("out/closed_replicons.fa").exists());
    assert!(dir.join("out/closure_report.tsv").exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_sam_paired_end_bridge_and_simple_cycle() {
    let dir = temp_test_dir("sam_pe_cycle");
    let seq_a = make_pseudo_dna(6000, 601);
    let seq_b = make_pseudo_dna(6000, 602);
    let gfa_path = dir.join("cycle.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(gf, "S\tsegA\t{}\tLN:i:6000\tdp:f:30.0", String::from_utf8(seq_a).unwrap()).unwrap();
    writeln!(gf, "S\tsegB\t{}\tLN:i:6000\tdp:f:30.0", String::from_utf8(seq_b).unwrap()).unwrap();
    writeln!(gf, "L\tsegA\t+\tsegB\t+\t0M").unwrap();
    writeln!(gf, "L\tsegB\t+\tsegA\t+\t0M").unwrap();

    // SAM with FR paired-end reads bridging segA+ -> segB+ and segB+ -> segA+.
    let sam_path = dir.join("pe.sam");
    let mut sf = File::create(&sam_path).unwrap();
    writeln!(sf, "@HD\tVN:1.6").unwrap();
    writeln!(sf, "@SQ\tSN:segA\tLN:6000").unwrap();
    writeln!(sf, "@SQ\tSN:segB\tLN:6000").unwrap();
    let seq150 = "A".repeat(150);
    let qual150 = "I".repeat(150);
    for i in 0..3 {
        // R1 forward near end of segA (5751..5900), R2 reverse near start of segB (101..250).
        writeln!(sf, "ab_{i}\t99\tsegA\t5751\t60\t150M\tsegB\t101\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "ab_{i}\t147\tsegB\t101\t60\t150M\tsegA\t5751\t0\t{seq150}\t{qual150}").unwrap();
        // R1 forward near end of segB (5751..5900), R2 reverse near start of segA (101..250).
        writeln!(sf, "ba_{i}\t99\tsegB\t5751\t60\t150M\tsegA\t101\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "ba_{i}\t147\tsegA\t101\t60\t150M\tsegB\t5751\t0\t{seq150}\t{qual150}").unwrap();
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let ev = collect_sam_evidence(&sam_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, _) = close_graph(&graph, &ev, &vec![None; 2], &CloseConfig::default());

    assert_eq!(reps.len(), 1);
    assert_eq!(reps[0].status, ClosureStatus::ClosedVerified);
    assert_eq!(reps[0].kind, ClosureKind::SimpleCycle);
    assert_eq!(reps[0].length_bp, 12_000);
    assert_eq!(reps[0].min_link_spanning, 3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_detangle_splits_chimeric_bin_and_counts_bubbles() {
    // Component 1 (species A, ~30x): a1 -> a2 -> a3, with external link a3 -> ext1.
    // Component 2 (species B, ~120x): b1 -> b2.
    // Separate strain-bubble bin: s0 -> {s1, s2} -> s3.
    let gfa_txt = "\
H\tVN:Z:1.0
S\ta1\t*\tLN:i:10000\tdp:f:30.0
S\ta2\t*\tLN:i:12000\tdp:f:31.0
S\ta3\t*\tLN:i:8000\tdp:f:29.0
S\text1\t*\tLN:i:5000\tdp:f:30.0
S\tb1\t*\tLN:i:15000\tdp:f:120.0
S\tb2\t*\tLN:i:11000\tdp:f:118.0
S\ts0\t*\tLN:i:8000\tdp:f:60.0
S\ts1\t*\tLN:i:4000\tdp:f:30.0
S\ts2\t*\tLN:i:4000\tdp:f:30.0
S\ts3\t*\tLN:i:8000\tdp:f:60.0
L\ta1\t+\ta2\t+\t0M\tRC:i:25
L\ta2\t+\ta3\t+\t0M\tRC:i:24
L\ta3\t+\text1\t+\t0M\tRC:i:20
L\tb1\t+\tb2\t+\t0M\tRC:i:110
L\ts0\t+\ts1\t+\t0M\tRC:i:28
L\ts0\t+\ts2\t+\t0M\tRC:i:29
L\ts1\t+\ts3\t+\t0M\tRC:i:27
L\ts2\t+\ts3\t+\t0M\tRC:i:30
";
    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    let mut bins: BTreeMap<String, Vec<String>> = BTreeMap::new();
    bins.insert(
        "chimeric_bin".to_string(),
        vec!["a1", "a2", "a3", "b1", "b2"]
            .into_iter()
            .map(String::from)
            .collect(),
    );
    bins.insert(
        "bubble_bin".to_string(),
        vec!["s0", "s1", "s2", "s3"]
            .into_iter()
            .map(String::from)
            .collect(),
    );
    bins.insert("ext_bin".to_string(), vec!["ext1".to_string()]);

    let cfg = DetangleConfig {
        write_subgraphs: true,
        ..DetangleConfig::default()
    };
    let res = detangle_bins(
        &graph,
        &bins,
        &vec![None; graph.segments.len()],
        &HashMap::new(),
        &cfg,
    );

    let chim = res.reports.iter().find(|r| r.bin == "chimeric_bin").unwrap();
    assert_eq!(chim.n_components, 2);
    assert_eq!(chim.n_sub_bins, 2);
    assert_eq!(chim.n_bubbles, 0);
    assert_eq!(chim.n_internal_links, 3);
    assert_eq!(chim.n_external_links, 1);
    assert_eq!(chim.n_external_neighbors, 1);
    assert_eq!(chim.topology_class, "multi_component_depth_divergent");
    assert_eq!(chim.external_bins, vec!["ext_bin".to_string()]);

    // Verify 100% pure component separation in assignments.
    let a_bins: Vec<&str> = res
        .assignments
        .iter()
        .filter(|a| a.original_bin == "chimeric_bin" && a.contig.starts_with('a'))
        .map(|a| a.detangled_bin.as_str())
        .collect();
    let b_bins: Vec<&str> = res
        .assignments
        .iter()
        .filter(|a| a.original_bin == "chimeric_bin" && a.contig.starts_with('b'))
        .map(|a| a.detangled_bin.as_str())
        .collect();
    assert_eq!(a_bins.len(), 3);
    assert_eq!(b_bins.len(), 2);
    assert!(a_bins.iter().all(|&x| x == a_bins[0]));
    assert!(b_bins.iter().all(|&x| x == b_bins[0]));
    assert_ne!(a_bins[0], b_bins[0]);

    let bub = res.reports.iter().find(|r| r.bin == "bubble_bin").unwrap();
    assert_eq!(bub.n_components, 1);
    assert_eq!(bub.n_bubbles, 1);
    assert_eq!(bub.n_dead_ends, 2);
    assert_eq!(bub.topology_class, "strain_bubble_tangle");

    let dir = temp_test_dir("detangle_out");
    write_detangle_outputs(&dir, &graph, &res, &cfg).unwrap();
    assert!(dir.join("detangled_bins.tsv").exists());
    assert!(dir.join("detangle_report.tsv").exists());
    assert!(dir.join("subgraphs/chimeric_bin.gfa").exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_dbg_asm_rs_gfa_interoperability() {
    // Exact dbg-asm-rs GFA v1.0 schema: `LN:i:`, `KC:i:`, `dp:f:`, `76M` overlaps (k=77).
    let k_ov = 76usize;
    let true_circ = make_pseudo_dna(6000, 707);
    let mut u1 = true_circ[..3000].to_vec();
    u1.extend_from_slice(&true_circ[3000..3000 + k_ov]);
    let mut u2 = true_circ[3000..].to_vec();
    u2.extend_from_slice(&true_circ[..k_ov]);

    let gfa_txt = format!(
        "H\tVN:Z:1.0\n\
         S\tutg1\t{}\tLN:i:{}\tKC:i:{}\tdp:f:25.00\n\
         S\tutg2\t{}\tLN:i:{}\tKC:i:{}\tdp:f:24.80\n\
         L\tutg1\t+\tutg2\t+\t{}M\n\
         L\tutg2\t+\tutg1\t+\t{}M\n",
        String::from_utf8(u1.clone()).unwrap(),
        u1.len(),
        u1.len() * 25,
        String::from_utf8(u2.clone()).unwrap(),
        u2.len(),
        u2.len() * 25,
        k_ov,
        k_ov
    );

    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    assert_eq!(graph.segments.len(), 2);
    assert_eq!(graph.canonical_link_count(), 2);

    // Without reads, dbg-asm-rs GFA emits no RC tags so seam guard marks it `candidate_only`,
    // while still trimming exact 76M overlaps to recover the 100% exact 6000 bp sequence.
    let ev = AlignmentEvidence::empty(2);
    let (reps, _) = close_graph(&graph, &ev, &vec![None; 2], &CloseConfig::default());
    assert_eq!(reps.len(), 1);
    assert_eq!(reps[0].status, ClosureStatus::CandidateOnly);
    assert_eq!(reps[0].kind, ClosureKind::SimpleCycle);
    assert_eq!(reps[0].length_bp, 6000);
    assert_eq!(reps[0].overlap_trimmed_bp, 2 * k_ov);
    assert!(is_circular_match(&reps[0].sequence, &true_circ));
}

#[test]
fn test_seam_depth_mismatch_downgrades_to_candidate_only() {
    let dir = temp_test_dir("seam_depth_mismatch");
    let seq = make_pseudo_dna(30_000, 801);
    let gfa_path = dir.join("mismatch.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(gf, "S\ts1\t{}\tLN:i:30000\tdp:f:50.0", String::from_utf8(seq).unwrap()).unwrap();
    writeln!(gf, "L\ts1\t+\ts1\t+\t0M").unwrap();

    // 3 spanning reads across seam, BUT 50x depth at left flank [0..5000] and only 1x depth at right flank [25000..30000].
    let paf_path = dir.join("mismatch.paf");
    let mut pf = File::create(&paf_path).unwrap();
    for i in 0..3 {
        writeln!(pf, "sp_{i}\t2000\t0\t1000\t+\ts1\t30000\t29000\t30000\t1000\t1000\t60\ttp:A:P").unwrap();
        writeln!(pf, "sp_{i}\t2000\t1000\t2000\t+\ts1\t30000\t0\t1000\t1000\t1000\t60\ttp:A:P").unwrap();
    }
    for i in 0..50 {
        writeln!(pf, "left_{i}\t5000\t0\t5000\t+\ts1\t30000\t0\t5000\t5000\t5000\t60\ttp:A:P").unwrap();
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let ev = collect_paf_evidence(&paf_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 1], &CloseConfig::default());

    assert_eq!(summary.n_closed_verified, 0);
    assert_eq!(summary.n_candidate_only, 1);
    assert_eq!(reps[0].status, ClosureStatus::CandidateOnly);
    assert_eq!(reps[0].evidence, "seam_depth_mismatch");
    assert!(reps[0].seam_depth_ratio > 3.0);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_detangle_splits_depth_divergent_connected_component_and_p_paths() {
    // Two P-path contigs linked across a chimeric/repeat bridge with 10x depth divergence (15x vs 150x).
    let gfa_txt = "\
H\tVN:Z:1.0
S\tedge_1\t*\tLN:i:50000\tdp:i:15
S\tedge_2\t*\tLN:i:45000\tdp:i:150
L\tedge_1\t+\tedge_2\t+\t0M\tRC:i:5
P\tcontig_1\tedge_1+\t*
P\tcontig_2\tedge_2+\t*
";
    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    let mut bins: BTreeMap<String, Vec<String>> = BTreeMap::new();
    bins.insert(
        "bin_mixed".to_string(),
        vec!["contig_1".to_string(), "contig_2".to_string()],
    );
    let mut raw_depths = HashMap::new();
    raw_depths.insert("contig_1".to_string(), 15.0);
    raw_depths.insert("contig_2".to_string(), 150.0);

    let res = detangle_bins(
        &graph,
        &bins,
        &vec![Some(15.0), Some(150.0)],
        &raw_depths,
        &DetangleConfig::default(),
    );

    assert_eq!(res.reports.len(), 1);
    let r = &res.reports[0];
    assert_eq!(r.n_components, 1);
    assert_eq!(r.n_sub_bins, 2);
    assert_eq!(r.topology_class, "multi_component_depth_divergent");
    assert!((r.comp_depth_ratio - 10.0).abs() < 1e-6);
}

#[test]
fn test_p_path_bam_projection_and_walk_parsing() {
    // Verify GFA v1.1 W-line parsing and BAM alignment projection from a P-path contig to segments.
    let dir = temp_test_dir("p_path_proj");
    let s1 = make_pseudo_dna(5000, 901);
    let s2 = make_pseudo_dna(5000, 902);
    let gfa_path = dir.join("walk.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.1").unwrap();
    writeln!(gf, "S\te1\t{}\tLN:i:5000\tdp:i:40", String::from_utf8(s1).unwrap()).unwrap();
    writeln!(gf, "S\te2\t{}\tLN:i:5000\tdp:i:40", String::from_utf8(s2).unwrap()).unwrap();
    writeln!(gf, "L\te1\t+\te2\t+\t0M").unwrap();
    writeln!(gf, "L\te2\t+\te1\t+\t0M").unwrap();
    writeln!(gf, "W\tsample\t0\tcontig_1\t0\t10000\t>e1>e2").unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    assert_eq!(graph.paths.len(), 1);
    assert_eq!(graph.paths[0].name, "contig_1");
    assert_eq!(graph.paths[0].total_len, 10_000);

    // BAM reads mapped to `contig_1`: 3 continuous reads crossing 4000..6000 (spanning e1+ -> e2+)
    // and 3 split reads wrapping 9000..10000 + 0..1000 (spanning e2+ -> e1+).
    let mut records = Vec::new();
    let mid_names = ["mid_0", "mid_1", "mid_2"];
    let wrap_names = ["wrap_0", "wrap_1", "wrap_2"];
    for n in mid_names {
        records.push((0, 4000, 0, 60, n, vec![(0, 2000)]));
    }
    for n in wrap_names {
        records.push((0, 9000, 0, 60, n, vec![(0, 1000), (4, 1000)]));
        records.push((0, 0, 0x800, 60, n, vec![(5, 1000), (0, 1000)]));
    }
    records.push((0, 0, 0, 60, "bg_full", vec![(0, 10_000)]));

    let bam_path = dir.join("pproj.bam");
    fs::write(&bam_path, build_test_bam(&[("contig_1", 10_000)], &records)).unwrap();

    let ev = collect_bam_evidence(&bam_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 2], &CloseConfig::default());

    assert_eq!(summary.n_closed_verified, 1);
    assert_eq!(reps[0].status, ClosureStatus::ClosedVerified);
    assert_eq!(reps[0].kind, ClosureKind::SimpleCycle);
    assert_eq!(reps[0].length_bp, 10_000);
    assert_eq!(reps[0].min_link_spanning, 3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_shared_repeat_two_circles_long_reads_equal_and_unequal_depth() {
    // Two distinct circular replicons sharing a 2 kb direct repeat:
    // circle 1 = arm1 (12 kb) + rep (2 kb) = 14 kb
    // circle 2 = arm2 (10 kb) + rep (2 kb) = 12 kb
    let dir = temp_test_dir("shared_repeat_lr");
    let arm1_core = make_pseudo_dna(12_000, 1101);
    let rep_core = make_pseudo_dna(2_000, 1102);
    let arm2_core = make_pseudo_dna(10_000, 1103);

    let mut truth1 = arm1_core.clone();
    truth1.extend_from_slice(&rep_core);
    let mut truth2 = arm2_core.clone();
    truth2.extend_from_slice(&rep_core);

    let l1 = arm1_core.len();
    let lr = rep_core.len();
    let l2 = arm2_core.len();

    for (tag, dp1, dp2, bg1, bg2) in [("equal", 25.0, 25.0, 10, 10), ("unequal", 25.0, 70.0, 10, 28)]
    {
        let gfa_path = dir.join(format!("shared_{tag}.gfa"));
        let mut gf = File::create(&gfa_path).unwrap();
        writeln!(gf, "H\tVN:Z:1.0").unwrap();
        writeln!(
            gf,
            "S\tarm1\t{}\tLN:i:{l1}\tdp:f:{dp1:.1}",
            String::from_utf8(arm1_core.clone()).unwrap()
        )
        .unwrap();
        writeln!(
            gf,
            "S\trep\t{}\tLN:i:{lr}\tdp:f:{:.1}",
            String::from_utf8(rep_core.clone()).unwrap(),
            dp1 + dp2
        )
        .unwrap();
        writeln!(
            gf,
            "S\tarm2\t{}\tLN:i:{l2}\tdp:f:{dp2:.1}",
            String::from_utf8(arm2_core.clone()).unwrap()
        )
        .unwrap();
        writeln!(gf, "L\tarm1\t+\trep\t+\t0M").unwrap();
        writeln!(gf, "L\trep\t+\tarm1\t+\t0M").unwrap();
        writeln!(gf, "L\tarm2\t+\trep\t+\t0M").unwrap();
        writeln!(gf, "L\trep\t+\tarm2\t+\t0M").unwrap();

        let paf_path = dir.join(format!("shared_{tag}.paf"));
        let mut pf = File::create(&paf_path).unwrap();
        // Self-bridging long reads: arm1+ -> rep+ -> arm1+ and arm2+ -> rep+ -> arm2+ (plus reverse strand).
        for i in 0..5 {
            writeln!(
                pf,
                "self1_fwd_{i}\t5000\t0\t1500\t+\tarm1\t{l1}\t{}\t{l1}\t1500\t1500\t60\ttp:A:P",
                l1 - 1500
            )
            .unwrap();
            writeln!(
                pf,
                "self1_fwd_{i}\t5000\t1500\t3500\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P"
            )
            .unwrap();
            writeln!(
                pf,
                "self1_fwd_{i}\t5000\t3500\t5000\t+\tarm1\t{l1}\t0\t1500\t1500\t1500\t60\ttp:A:P"
            )
            .unwrap();

            writeln!(
                pf,
                "self2_rev_{i}\t5000\t0\t1500\t-\tarm2\t{l2}\t0\t1500\t1500\t1500\t60\ttp:A:P"
            )
            .unwrap();
            writeln!(
                pf,
                "self2_rev_{i}\t5000\t1500\t3500\t-\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P"
            )
            .unwrap();
            writeln!(
                pf,
                "self2_rev_{i}\t5000\t3500\t5000\t-\tarm2\t{l2}\t{}\t{l2}\t1500\t1500\t60\ttp:A:P",
                l2 - 1500
            )
            .unwrap();
        }
        // Background coverage reads matching arm depths and combined repeat depth.
        for i in 0..bg1 {
            writeln!(pf, "bg1_{i}\t{l1}\t0\t{l1}\t+\tarm1\t{l1}\t0\t{l1}\t{l1}\t{l1}\t60\ttp:A:P")
                .unwrap();
            writeln!(pf, "bgr1_{i}\t{lr}\t0\t{lr}\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P")
                .unwrap();
        }
        for i in 0..bg2 {
            writeln!(pf, "bg2_{i}\t{l2}\t0\t{l2}\t+\tarm2\t{l2}\t0\t{l2}\t{l2}\t{l2}\t60\ttp:A:P")
                .unwrap();
            writeln!(pf, "bgr2_{i}\t{lr}\t0\t{lr}\t+\trep\t{lr}\t0\t{lr}\t{lr}\t{lr}\t0\ttp:A:P")
                .unwrap();
        }

        let graph = GfaGraph::from_file(&gfa_path).unwrap();
        let ev = collect_paf_evidence(&paf_path, &graph, &VerifyConfig::default()).unwrap();
        let (reps, summary) = close_graph(&graph, &ev, &vec![None; 3], &CloseConfig::default());

        assert_eq!(reps.len(), 2, "tag={tag} expected two circles");
        assert_eq!(summary.n_closed_verified, 2, "tag={tag}");
        for r in &reps {
            assert_eq!(r.status, ClosureStatus::ClosedVerified, "tag={tag}");
            assert_eq!(r.kind, ClosureKind::SharedRepeatCircle, "tag={tag}");
            assert_eq!(r.evidence, "repeat_bridge_read", "tag={tag}");
            assert_eq!(r.min_bridge_spanning, Some(5), "tag={tag}");
        }
        let has_t1 = reps
            .iter()
            .any(|r| r.length_bp == 14_000 && is_circular_match(&r.sequence, &truth1));
        let has_t2 = reps
            .iter()
            .any(|r| r.length_bp == 12_000 && is_circular_match(&r.sequence, &truth2));
        assert!(has_t1 && has_t2, "tag={tag} missing expected truth circles");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_shared_repeat_pe_self_bridge_and_interior_fr_exclusion() {
    // Two circles sharing a short 250 bp repeat bridged by paired-end FR reads.
    let dir = temp_test_dir("shared_repeat_pe");
    let arm1 = make_pseudo_dna(5_000, 1201);
    let rep = make_pseudo_dna(250, 1202);
    let arm2 = make_pseudo_dna(4_000, 1203);

    let gfa_path = dir.join("pe_shared.gfa");
    let mut gf = File::create(&gfa_path).unwrap();
    writeln!(gf, "H\tVN:Z:1.0").unwrap();
    writeln!(gf, "S\tarm1\t{}\tdp:f:30.0", String::from_utf8(arm1).unwrap()).unwrap();
    writeln!(gf, "S\trep\t{}\tdp:f:60.0", String::from_utf8(rep).unwrap()).unwrap();
    writeln!(gf, "S\tarm2\t{}\tdp:f:30.0", String::from_utf8(arm2).unwrap()).unwrap();
    writeln!(gf, "L\tarm1\t+\trep\t+\t0M").unwrap();
    writeln!(gf, "L\trep\t+\tarm1\t+\t0M").unwrap();
    writeln!(gf, "L\tarm2\t+\trep\t+\t0M").unwrap();
    writeln!(gf, "L\trep\t+\tarm2\t+\t0M").unwrap();

    let sam_path = dir.join("pe_shared.sam");
    let mut sf = File::create(&sam_path).unwrap();
    writeln!(sf, "@HD\tVN:1.6").unwrap();
    writeln!(sf, "@SQ\tSN:arm1\tLN:5000").unwrap();
    writeln!(sf, "@SQ\tSN:rep\tLN:250").unwrap();
    writeln!(sf, "@SQ\tSN:arm2\tLN:4000").unwrap();
    let seq150 = "A".repeat(150);
    let qual150 = "I".repeat(150);
    for i in 0..4 {
        // Outward-facing FR pair across arm1+ -> rep+ -> arm1+ (span = 100 + 250 + 100 + 300 = 750).
        writeln!(sf, "p1_{i}\t99\tarm1\t4751\t60\t150M\tarm1\t101\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "p1_{i}\t147\tarm1\t101\t60\t150M\tarm1\t4751\t0\t{seq150}\t{qual150}").unwrap();
        // Direct link mates across arm1 -> rep and rep -> arm1.
        writeln!(sf, "l1a_{i}\t99\tarm1\t4801\t60\t150M\trep\t51\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l1a_{i}\t147\trep\t51\t60\t150M\tarm1\t4801\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l1b_{i}\t99\trep\t51\t60\t150M\tarm1\t51\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l1b_{i}\t147\tarm1\t51\t60\t150M\trep\t51\t0\t{seq150}\t{qual150}").unwrap();

        // Outward-facing FR pair across arm2+ -> rep+ -> arm2+.
        writeln!(sf, "p2_{i}\t99\tarm2\t3751\t60\t150M\tarm2\t101\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "p2_{i}\t147\tarm2\t101\t60\t150M\tarm2\t3751\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l2a_{i}\t99\tarm2\t3801\t60\t150M\trep\t51\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l2a_{i}\t147\trep\t51\t60\t150M\tarm2\t3801\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l2b_{i}\t99\trep\t51\t60\t150M\tarm2\t51\t0\t{seq150}\t{qual150}").unwrap();
        writeln!(sf, "l2b_{i}\t147\tarm2\t51\t60\t150M\trep\t51\t0\t{seq150}\t{qual150}").unwrap();
    }
    // Add uniform interior coverage on arm1 and arm2 so alignment depth matches ~2:1 repeat ratio.
    let seq1000 = "A".repeat(1000);
    let qual1000 = "I".repeat(1000);
    for i in 0..4 {
        for pos in [1, 1001, 2001, 3001, 4001] {
            writeln!(sf, "bg1_{i}_{pos}\t0\tarm1\t{pos}\t60\t1000M\t*\t0\t0\t{seq1000}\t{qual1000}").unwrap();
        }
        for pos in [1, 1001, 2001, 3001] {
            writeln!(sf, "bg2_{i}_{pos}\t0\tarm2\t{pos}\t60\t1000M\t*\t0\t0\t{seq1000}\t{qual1000}").unwrap();
        }
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let ev = collect_sam_evidence(&sam_path, &graph, &VerifyConfig::default()).unwrap();
    let (reps, summary) = close_graph(&graph, &ev, &vec![None; 3], &CloseConfig::default());

    assert_eq!(reps.len(), 2);
    assert_eq!(summary.n_closed_verified, 2);
    assert!(reps.iter().all(|r| r.kind == ClosureKind::SharedRepeatCircle));
    assert!(reps.iter().all(|r| r.min_bridge_spanning == Some(4)));

    // Verify normal inward-facing FR pairs inside a short arm do not create a false PE self-bridge.
    let short_gfa = format!(
        "H\tVN:Z:1.0\nS\ts_arm\t{}\tdp:f:30.0\nS\ts_rep\t{}\tdp:f:60.0\nL\ts_arm\t+\ts_rep\t+\t0M\nL\ts_rep\t+\ts_arm\t+\t0M\n",
        String::from_utf8(make_pseudo_dna(500, 1204)).unwrap(),
        String::from_utf8(make_pseudo_dna(200, 1205)).unwrap(),
    );
    let short_sam = dir.join("interior.sam");
    let mut isf = File::create(&short_sam).unwrap();
    writeln!(isf, "@HD\tVN:1.6").unwrap();
    writeln!(isf, "@SQ\tSN:s_arm\tLN:500").unwrap();
    writeln!(isf, "@SQ\tSN:s_rep\tLN:200").unwrap();
    writeln!(isf, "in_0\t99\ts_arm\t51\t60\t150M\ts_arm\t251\t350\t{seq150}\t{qual150}").unwrap();
    writeln!(isf, "in_0\t147\ts_arm\t251\t60\t150M\ts_arm\t51\t-350\t{seq150}\t{qual150}").unwrap();
    let sg = GfaGraph::from_reader(short_gfa.as_bytes()).unwrap();
    let sev = collect_sam_evidence(&short_sam, &sg, &VerifyConfig::default()).unwrap();
    assert!(sev.repeat_bridges.is_empty());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gfa_sequence_length_takes_precedence_over_mismatched_ln_tag() {
    let seq = make_pseudo_dna(4_000, 1301);
    let gfa_txt = format!(
        "H\tVN:Z:1.0\nS\tq\t{}\tLN:i:5000\nL\tq\t+\tq\t+\t0M\tRC:i:5\n",
        String::from_utf8(seq.clone()).unwrap()
    );
    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    assert_eq!(graph.segments[0].len, 4_000);

    let ev = AlignmentEvidence::empty(graph.segments.len());
    let (reps, _) = close_graph(&graph, &ev, &vec![None; 1], &CloseConfig::default());
    assert_eq!(reps.len(), 1);
    assert_eq!(reps[0].length_bp, 4_000);
    assert_eq!(reps[0].sequence.len(), 4_000);
    assert_eq!(reps[0].sequence, seq);
}

#[test]
fn test_detangle_subgraph_filenames_do_not_collide() {
    let dir = temp_test_dir("subgraph_no_collision");
    let gfa_txt = "H\tVN:Z:1.0\nS\ta\tACGT\nS\tb\tTGCA\n";
    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    let mut bins = BTreeMap::new();
    bins.insert("bin+1".to_string(), vec!["a".to_string()]);
    bins.insert("bin_1".to_string(), vec!["b".to_string()]);

    let cfg = DetangleConfig {
        write_subgraphs: true,
        ..Default::default()
    };
    let result = detangle_bins(&graph, &bins, &vec![None; 2], &HashMap::new(), &cfg);
    assert_eq!(result.reports.len(), 2);
    write_detangle_outputs(&dir, &graph, &result, &cfg).unwrap();

    let sg_plus = dir.join("subgraphs/bin%2B1.gfa");
    let sg_under = dir.join("subgraphs/bin_1.gfa");
    assert!(sg_plus.exists(), "expected distinct subgraph for bin+1");
    assert!(sg_under.exists(), "expected distinct subgraph for bin_1");

    let g_plus = GfaGraph::from_file(&sg_plus).unwrap();
    let g_under = GfaGraph::from_file(&sg_under).unwrap();
    assert_eq!(g_plus.segments.len(), 1);
    assert_eq!(g_plus.segments[0].name, "a");
    assert_eq!(g_under.segments.len(), 1);
    assert_eq!(g_under.segments[0].name, "b");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_detangle_subgraph_preserves_gapped_link_cigar_geometry() {
    use graph_close_rs::gfa::{Orient, OrientedSeg};

    let dir = temp_test_dir("subgraph_link_cigar");
    let gfa_txt = "H\tVN:Z:1.0\nS\ta\tACGT\nS\tb\tCGTA\nL\ta\t+\tb\t+\t1M1I\tRC:i:7\n";
    let graph = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
    let mut bins = BTreeMap::new();
    bins.insert("binA".to_string(), vec!["a".to_string(), "b".to_string()]);

    let cfg = DetangleConfig {
        write_subgraphs: true,
        ..Default::default()
    };
    let result = detangle_bins(&graph, &bins, &vec![None; 2], &HashMap::new(), &cfg);
    write_detangle_outputs(&dir, &graph, &result, &cfg).unwrap();

    let sg_path = dir.join("subgraphs/binA.gfa");
    let text = fs::read_to_string(&sg_path).unwrap();
    assert!(
        text.contains("L\ta\t+\tb\t+\t1M1I\tRC:i:7"),
        "subgraph must preserve exact CIGAR and tags, got:\n{text}"
    );
    let reparsed = GfaGraph::from_file(&sg_path).unwrap();
    let a = reparsed.seg_by_name["a"];
    let b = reparsed.seg_by_name["b"];
    let fwd = reparsed
        .find_link(OrientedSeg::new(a, Orient::Plus), OrientedSeg::new(b, Orient::Plus))
        .expect("forward link must exist");
    assert_eq!((fwd.ov_from, fwd.ov_to), (1, 2));
    assert_eq!(fwd.gfa_rc, Some(7));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ambiguous_walk_names_are_rejected_and_qualified_names_resolve_order_independently() {
    let gfa_ab = concat!(
        "H\tVN:Z:1.1\n",
        "S\ta\tACGT\n",
        "S\tb\tTGCA\n",
        "W\talpha\t0\tx\t*\t*\t>a\n",
        "W\tbeta\t0\tx\t*\t*\t>b\n",
    );
    let gfa_ba = concat!(
        "H\tVN:Z:1.1\n",
        "S\ta\tACGT\n",
        "S\tb\tTGCA\n",
        "W\tbeta\t0\tx\t*\t*\t>b\n",
        "W\talpha\t0\tx\t*\t*\t>a\n",
    );

    for gfa_txt in [gfa_ab, gfa_ba] {
        let g = GfaGraph::from_reader(gfa_txt.as_bytes()).unwrap();
        assert!(g.is_ambiguous_path_name("x"));
        assert!(!g.path_by_name.contains_key("x"));
        assert!(g.resolve_name_to_segments("x").is_empty());
        assert_eq!(
            g.resolve_name_to_segments("alpha#0#x"),
            vec![g.seg_by_name["a"]]
        );
        assert_eq!(
            g.resolve_name_to_segments("beta#0#x"),
            vec![g.seg_by_name["b"]]
        );
    }
}

#[test]
fn test_bgzip_reader_rejects_corrupted_crc32_single_and_multi_thread() {
    use graph_close_rs::zlib::BgzipReader;
    use std::io::Read;

    let dir = temp_test_dir("bgzf_bad_crc");
    let bam_bytes = build_test_bam(
        &[("c1", 100)],
        &[(0, 0, 0, 60, "r1", vec![(0, 10)])],
    );
    let bsize = u16::from_le_bytes([bam_bytes[16], bam_bytes[17]]) as usize;
    let block0_len = bsize + 1;
    let mut bad_crc = bam_bytes.clone();
    bad_crc[block0_len - 8] ^= 0x01;

    let bad_path = dir.join("badcrc.bam");
    fs::write(&bad_path, &bad_crc).unwrap();

    for threads in [1usize, 2usize] {
        let mut reader = BgzipReader::open(&bad_path, threads).unwrap();
        let mut buf = Vec::new();
        let res = reader.read_to_end(&mut buf);
        assert!(
            res.is_err(),
            "BgzipReader (threads={threads}) must reject corrupted CRC32"
        );
        let msg = res.unwrap_err().to_string();
        assert!(
            msg.contains("CRC32"),
            "expected CRC32 mismatch error, got: {msg}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}
