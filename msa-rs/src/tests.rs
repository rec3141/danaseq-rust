//! Comprehensive unit test suite verifying exact scoring, known-indel DNA & protein recovery,
//! iterative refinement SP improvement, PartTree scaling, concat supermatrix, and gzip I/O.

use std::collections::HashSet;
use std::fs;

use crate::concat::{run_concat, ConcatConfig};
use crate::dp::{align_profiles_banded, align_profiles_full, BandConfig};
use crate::io::{detect_alphabet, read_fasta, write_aligned_fasta, FastaRecord};
use crate::kmer::build_sketches;
use crate::profile::Profile;
use crate::progressive::progressive_align;
use crate::refine::{refine_alignment, refine_alignment_parallel};
use crate::scoring::{
    compute_sp_score, Alphabet, ScoringParams, BLOSUM62, GAP_CODE,
};
use crate::tree::{GuideTree, GuideTreeMethod};
use crate::{align_records, AlignConfig, AlignMode};

/// Deterministic xorshift64 PRNG for reproducible synthetic alignment benchmarks.
struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
}

/// Brute-force O(N^2 * L) reference Sum-of-Pairs scorer to validate the bit-parallel SP scorer.
fn brute_force_sp_score(aligned_codes: &[Vec<u8>], scoring: &ScoringParams) -> f64 {
    let n = aligned_codes.len();
    if n < 2 {
        return 0.0;
    }
    let len = aligned_codes[0].len();
    let mut first_res = vec![len; n];
    let mut last_res = vec![0usize; n];
    for (s, seq) in aligned_codes.iter().enumerate() {
        for (c, &code) in seq.iter().enumerate() {
            if code != GAP_CODE {
                if first_res[s] == len {
                    first_res[s] = c;
                }
                last_res[s] = c;
            }
        }
    }

    let g_open = scoring.gap_open as f64;
    let g_ext = scoring.gap_extend as f64;
    let t_open = g_open * scoring.terminal_open_scale as f64;
    let t_ext = g_ext * scoring.terminal_extend_scale as f64;

    let mut total = 0.0f64;
    for s in 0..n {
        for t in (s + 1)..n {
            // Pairwise state: 0 = match, 1 = gap in t (res in s), 2 = gap in s (res in t)
            let mut state = 0u8;
            for c in 0..len {
                let cs = aligned_codes[s][c];
                let ct = aligned_codes[t][c];
                if cs == GAP_CODE && ct == GAP_CODE {
                    continue;
                }
                if cs != GAP_CODE && ct != GAP_CODE {
                    total += scoring.sub(cs, ct) as f64;
                    state = 0;
                } else if cs != GAP_CODE && ct == GAP_CODE {
                    let is_term = c < first_res[t] || c > last_res[t];
                    total += if is_term { t_ext } else { g_ext };
                    if state != 1 {
                        total += if is_term { t_open } else { g_open };
                    }
                    state = 1;
                } else {
                    let is_term = c < first_res[s] || c > last_res[s];
                    total += if is_term { t_ext } else { g_ext };
                    if state != 2 {
                        total += if is_term { t_open } else { g_open };
                    }
                    state = 2;
                }
            }
        }
    }
    total
}

/// Computes BAliBASE-style Sum-of-Pairs (SP) accuracy and Total-Column (TC) accuracy against a ground-truth MSA.
/// Both `pred` and `truth` are aligned ASCII byte strings for the same `N` sequences in the same order.
fn msa_sp_and_tc_accuracy(pred: &[Vec<u8>], truth: &[Vec<u8>]) -> (f64, f64) {
    let n = truth.len();
    assert_eq!(pred.len(), n);

    // Map each residue `(seq_idx, ungapped_pos)` to its aligned column index in `pred`.
    let mut pred_col_of: Vec<Vec<usize>> = Vec::with_capacity(n);
    for seq in pred {
        let mut map = Vec::new();
        for (col, &b) in seq.iter().enumerate() {
            if b != b'-' {
                map.push(col);
            }
        }
        pred_col_of.push(map);
    }

    // Track ungapped residue index in each sequence while scanning truth columns.
    let mut truth_pos = vec![0usize; n];
    let mut truth_pairs_total: u64 = 0;
    let mut truth_pairs_matched: u64 = 0;
    let mut truth_cols_total: u64 = 0;
    let mut truth_cols_exact: u64 = 0;

    let truth_len = truth[0].len();
    for c in 0..truth_len {
        let mut present: Vec<(usize, usize)> = Vec::new();
        for s in 0..n {
            if truth[s][c] != b'-' {
                present.push((s, truth_pos[s]));
                truth_pos[s] += 1;
            }
        }
        if present.len() < 2 {
            continue;
        }
        truth_cols_total += 1;

        let mut col_all_match = true;
        let first_pred_col = pred_col_of[present[0].0][present[0].1];
        for i in 0..present.len() {
            let ci = pred_col_of[present[i].0][present[i].1];
            if ci != first_pred_col {
                col_all_match = false;
            }
            for j in (i + 1)..present.len() {
                let cj = pred_col_of[present[j].0][present[j].1];
                truth_pairs_total += 1;
                if ci == cj {
                    truth_pairs_matched += 1;
                }
            }
        }
        if col_all_match {
            truth_cols_exact += 1;
        }
    }

    let sp_acc = truth_pairs_matched as f64 / truth_pairs_total.max(1) as f64;
    let tc_acc = truth_cols_exact as f64 / truth_cols_total.max(1) as f64;
    (sp_acc, tc_acc)
}

fn verify_invariants(aligned: &[Vec<u8>], orig_records: &[FastaRecord]) {
    assert_eq!(aligned.len(), orig_records.len());
    let expected_len = aligned[0].len();
    for (row, rec) in aligned.iter().zip(orig_records.iter()) {
        assert_eq!(row.len(), expected_len, "aligned sequence lengths differ");
        let ungapped: Vec<u8> = row.iter().copied().filter(|&b| b != b'-').collect();
        assert_eq!(
            ungapped, rec.seq,
            "ungapped sequence for {} is not byte-identical to input",
            rec.id
        );
    }
}

#[test]
fn blosum62_symmetry_and_alphabet_detection() {
    for i in 0..21 {
        for j in 0..21 {
            assert_eq!(
                BLOSUM62[i][j], BLOSUM62[j][i],
                "BLOSUM62 asymmetric at ({}, {})",
                i, j
            );
        }
    }
    let dna_recs = vec![FastaRecord {
        id: "d1".into(),
        header: "d1".into(),
        seq: b"ACGTACGTUUNNACGTACGT".to_vec(),
    }];
    assert_eq!(detect_alphabet(&dna_recs), Alphabet::Dna);

    let prot_recs = vec![FastaRecord {
        id: "p1".into(),
        header: "p1".into(),
        seq: b"MKVLYEFQWPDRHIKLMNPSTVY".to_vec(),
    }];
    assert_eq!(detect_alphabet(&prot_recs), Alphabet::Protein);
}

#[test]
fn bit_parallel_sp_matches_bruteforce_exact() {
    for alphabet in [Alphabet::Dna, Alphabet::Protein] {
        let scoring = ScoringParams::default_for(alphabet);
        let k = alphabet.size();
        let mut rng = Rng(if alphabet == Alphabet::Dna { 12345 } else { 67890 });

        // Test both small (N=9) and multi-word (N=70 > 64 bits) alignments with terminal, interior, and (-,-) gaps.
        for &n in &[9usize, 70usize] {
            let len = 45;
            let mut aln = vec![vec![GAP_CODE; len]; n];
            for s in 0..n {
                let lead = rng.next_usize(6);
                let trail = rng.next_usize(6);
                for c in lead..(len - trail) {
                    if rng.next_f64() < 0.22 {
                        aln[s][c] = GAP_CODE;
                    } else {
                        aln[s][c] = rng.next_usize(k) as u8;
                    }
                }
            }
            // Insert an all-gap column to verify invariance.
            for s in 0..n {
                aln[s][20] = GAP_CODE;
            }

            let fast = compute_sp_score(&aln, &scoring);
            let brute = brute_force_sp_score(&aln, &scoring);
            assert!(
                (fast - brute).abs() < 1e-4,
                "SP mismatch for {:?} N={}: fast={} vs brute={}",
                alphabet,
                n,
                fast,
                brute
            );
        }
    }
}

#[test]
fn dna_known_indel_recovery_sp_and_tc_ge_98pct() {
    let mut rng = Rng(0xDEAD_BEEF_1650);
    let bases = *b"ACGT";
    let base_len = 240;
    let ancestor: Vec<u8> = (0..base_len).map(|_| bases[rng.next_usize(4)]).collect();

    // Generate 12 sequences across 3 clades with known shared clade indels and point substitutions.
    let mut truth: Vec<Vec<u8>> = Vec::new();
    let mut records: Vec<FastaRecord> = Vec::new();

    for i in 0..12 {
        let clade = i / 4;
        let mut seq = ancestor.clone();
        // Apply ~4% clade-level substitutions and ~3% leaf substitutions.
        let mut clade_rng = Rng(1000 + clade as u64 * 997);
        for p in 0..base_len {
            if clade_rng.next_f64() < 0.04 {
                seq[p] = bases[clade_rng.next_usize(4)];
            }
            if rng.next_f64() < 0.03 {
                seq[p] = bases[rng.next_usize(4)];
            }
        }
        // Apply known non-overlapping clade-specific deletions (well-separated from ends and each other).
        if clade == 0 {
            for p in 50..62 {
                seq[p] = b'-';
            }
        } else if clade == 1 {
            for p in 115..128 {
                seq[p] = b'-';
            }
        } else {
            for p in 175..187 {
                seq[p] = b'-';
            }
        }
        // Plus one single-taxon deletion in sequence 5.
        if i == 5 {
            for p in 205..211 {
                seq[p] = b'-';
            }
        }
        let ungapped: Vec<u8> = seq.iter().copied().filter(|&b| b != b'-').collect();
        truth.push(seq);
        records.push(FastaRecord {
            id: format!("dna_seq_{:02}", i),
            header: format!("dna_seq_{:02}", i),
            seq: ungapped,
        });
    }

    let cfg = AlignConfig {
        alphabet: Some(Alphabet::Dna),
        mode: AlignMode::Iterative,
        refine_iters: 2,
        threads: 2,
        ..AlignConfig::default()
    };
    let out = align_records(&records, &cfg);
    verify_invariants(&out.aligned_ascii, &records);

    let (sp_acc, tc_acc) = msa_sp_and_tc_accuracy(&out.aligned_ascii, &truth);
    assert!(
        sp_acc >= 0.98 && tc_acc >= 0.98,
        "DNA known-indel recovery below 98%: SP={:.4}, TC={:.4}",
        sp_acc,
        tc_acc
    );
}

#[test]
fn protein_known_indel_recovery_sp_and_tc_ge_98pct() {
    let mut rng = Rng(0xC0FF_EE42_9911);
    let aas = *b"ARNDCQEGHILKMFPSTWYV";
    let base_len = 200;
    let ancestor: Vec<u8> = (0..base_len).map(|_| aas[rng.next_usize(20)]).collect();

    // Helper: pick a biologically plausible BLOSUM62-compatible substitution (score >= -1)
    // to model realistic homologous protein evolution without destroying true indel boundaries.
    let sample_homolog_aa = |orig: u8, r: &mut Rng| -> u8 {
        let oi = Alphabet::Protein.encode(orig) as usize;
        let mut cands = Vec::new();
        for (j, &aa) in aas.iter().enumerate() {
            if j != oi && BLOSUM62[oi][j] >= -1 {
                cands.push(aa);
            }
        }
        if cands.is_empty() {
            orig
        } else {
            cands[r.next_usize(cands.len())]
        }
    };

    let mut truth: Vec<Vec<u8>> = Vec::new();
    let mut records: Vec<FastaRecord> = Vec::new();

    for i in 0..12 {
        let clade = i / 4;
        let mut seq = ancestor.clone();
        let mut clade_rng = Rng(7777 + clade as u64 * 1231);
        for p in 0..base_len {
            if clade_rng.next_f64() < 0.10 {
                seq[p] = sample_homolog_aa(seq[p], &mut clade_rng);
            }
            if rng.next_f64() < 0.05 {
                seq[p] = sample_homolog_aa(seq[p], &mut rng);
            }
        }
        if clade == 0 {
            for p in 35..44 {
                seq[p] = b'-';
            }
        } else if clade == 1 {
            for p in 95..105 {
                seq[p] = b'-';
            }
        } else {
            for p in 150..158 {
                seq[p] = b'-';
            }
        }
        let ungapped: Vec<u8> = seq.iter().copied().filter(|&b| b != b'-').collect();
        truth.push(seq);
        records.push(FastaRecord {
            id: format!("prot_seq_{:02}", i),
            header: format!("prot_seq_{:02}", i),
            seq: ungapped,
        });
    }

    let cfg = AlignConfig {
        alphabet: Some(Alphabet::Protein),
        mode: AlignMode::Iterative,
        refine_iters: 2,
        threads: 2,
        ..AlignConfig::default()
    };
    let out = align_records(&records, &cfg);
    verify_invariants(&out.aligned_ascii, &records);

    let (sp_acc, tc_acc) = msa_sp_and_tc_accuracy(&out.aligned_ascii, &truth);
    assert!(
        sp_acc >= 0.98 && tc_acc >= 0.98,
        "Protein known-indel recovery below 98%: SP={:.4}, TC={:.4}",
        sp_acc,
        tc_acc
    );
}

#[test]
fn iterative_refinement_strictly_improves_sp_over_progressive() {
    // Classic progressive-alignment indel-shift scenario:
    // Sequence 0 and 1 have a tandem repeat where pairwise alignment of a divergent pair places an
    // ambiguous gap differently from the consensus of the remaining sequences.
    // Build a realistic multi-sequence case and also verify directly against an intentionally shifted
    // progressive starting alignment along the guide tree.
    let scoring = ScoringParams::default_for(Alphabet::Dna);
    let raw_seqs: Vec<&[u8]> = vec![
        b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT",
        b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT",
        b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT",
        b"ACGTACGTAAAA----GGGGTTTTACGTACGT",
        b"ACGTACGT----CCCCGGGGTTTTACGTACGT",
        b"ACGTACGTTTTTGGGGAAAACCCCACGTACGT",
    ];
    let ungapped: Vec<Vec<u8>> = raw_seqs
        .iter()
        .map(|s| s.iter().copied().filter(|&b| b != b'-').collect())
        .collect();
    let encoded: Vec<Vec<u8>> = ungapped
        .iter()
        .map(|s| s.iter().map(|&b| Alphabet::Dna.encode(b)).collect())
        .collect();

    let sketches = build_sketches(&encoded, Alphabet::Dna, 1);
    let tree = GuideTree::build(&sketches, 1);

    // Start from a suboptimally gap-shifted initial MSA (simulating a classic greedy progressive error
    // where sequence 3 had its 4-base gap split into two shifted 2-base gaps).
    let shifted_ascii: Vec<&[u8]> = vec![
        b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT",
        b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT",
        b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT",
        b"ACGTACGTAA--AAGG--GGTTTTACGTACGT",
        b"ACGTACGT----CCCCGGGGTTTTACGTACGT",
        b"ACGTACGTTTTTGGGGAAAACCCCACGTACGT",
    ];
    let mut shifted_codes: Vec<Vec<u8>> = shifted_ascii
        .iter()
        .map(|s| {
            s.iter()
                .map(|&b| {
                    if b == b'-' {
                        GAP_CODE
                    } else {
                        Alphabet::Dna.encode(b)
                    }
                })
                .collect()
        })
        .collect();

    let sp_before = compute_sp_score(&shifted_codes, &scoring);
    let stats = refine_alignment(&mut shifted_codes, &tree, &scoring, 2, BandConfig::Full);
    let sp_after = compute_sp_score(&shifted_codes, &scoring);

    assert!(
        sp_after > sp_before + 1.0 && stats.splits_accepted >= 1,
        "Expected iterative refinement to strictly improve SP: before={:.2}, after={:.2}, accepted={}",
        sp_before,
        sp_after,
        stats.splits_accepted
    );

    // Also test end-to-end progressive vs iterative on a divergent indel-rich DNA family where
    // progressive makes suboptimal early gap choices and iterative refinement improves SP.
    let mut rng = Rng(424242);
    let bases = *b"ACGT";
    let mut records = Vec::new();
    let anchor_l = b"GCTAGCTAGGCTAGCTAG";
    let anchor_r = b"CGATCGATCGATCGATCG";
    for idx in 0..16 {
        let mut s = Vec::new();
        s.extend_from_slice(anchor_l);
        // Divergent repeat-rich middle region with staggered deletions.
        let mid_len = 40 + (idx % 5) * 6;
        for j in 0..mid_len {
            let b = if j % 4 < 2 {
                bases[(j + idx / 4) % 4]
            } else {
                bases[rng.next_usize(4)]
            };
            s.push(b);
        }
        s.extend_from_slice(anchor_r);
        records.push(FastaRecord {
            id: format!("s{}", idx),
            header: format!("s{}", idx),
            seq: s,
        });
    }

    let prog_out = align_records(
        &records,
        &AlignConfig {
            alphabet: Some(Alphabet::Dna),
            mode: AlignMode::Progressive,
            refine_iters: 0,
            threads: 2,
            ..AlignConfig::default()
        },
    );
    let iter_out = align_records(
        &records,
        &AlignConfig {
            alphabet: Some(Alphabet::Dna),
            mode: AlignMode::Iterative,
            refine_iters: 3,
            threads: 2,
            ..AlignConfig::default()
        },
    );
    verify_invariants(&prog_out.aligned_ascii, &records);
    verify_invariants(&iter_out.aligned_ascii, &records);
    assert!(
        iter_out.metrics.sp_score > prog_out.metrics.sp_score,
        "Expected iterative refinement SP ({:.2}) > progressive SP ({:.2})",
        iter_out.metrics.sp_score,
        prog_out.metrics.sp_score
    );
}

#[test]
fn banded_dp_matches_full_dp_and_falls_back_cleanly() {
    let scoring = ScoringParams::default_for(Alphabet::Dna);
    let seq_a: Vec<u8> = b"ACGTACGTACGTACGTGGGGCCCCAAAATTTTACGTACGTACGTACGT"
        .iter()
        .map(|&b| Alphabet::Dna.encode(b))
        .collect();
    let seq_b: Vec<u8> = b"ACGTACGTACGTACGTGGGGAAAATTTTACGTACGTACGTACGT"
        .iter()
        .map(|&b| Alphabet::Dna.encode(b))
        .collect();

    let pa = Profile::from_alignment(&[seq_a.clone()], &scoring, true);
    let pb = Profile::from_alignment(&[seq_b.clone()], &scoring, false);

    let full_ops = align_profiles_full(&pa, &pb, &scoring);
    let banded_ops = align_profiles_banded(&pa, &pb, &scoring, 12).expect("band should contain path");
    assert_eq!(full_ops, banded_ops);

    // Narrow band of 1 with a 4-bp indel must hit the boundary and signal fallback (None).
    let narrow = align_profiles_banded(&pa, &pb, &scoring, 1);
    assert!(narrow.is_none(), "expected narrow band to detect wall contact");
}

#[test]
fn parttree_builds_valid_tree_for_n_gt_1000() {
    let mut rng = Rng(987654321);
    let n = 1050;
    let mut seqs = Vec::with_capacity(n);
    // Create 10 clusters of 105 sequences each.
    let bases = [0u8, 1, 2, 3];
    let mut centers = Vec::new();
    for _ in 0..10 {
        let c: Vec<u8> = (0..80).map(|_| bases[rng.next_usize(4)]).collect();
        centers.push(c);
    }
    for i in 0..n {
        let mut s = centers[i % 10].clone();
        for p in 0..s.len() {
            if rng.next_f64() < 0.05 {
                s[p] = bases[rng.next_usize(4)];
            }
        }
        seqs.push(s);
    }

    let sketches = build_sketches(&seqs, Alphabet::Dna, 2);
    let tree = GuideTree::build(&sketches, 2);

    assert_eq!(tree.method, GuideTreeMethod::PartTree);
    assert_eq!(tree.n_seqs, n);
    assert_eq!(tree.nodes.len(), 2 * n - 1);
    assert_eq!(tree.nodes[tree.root].size, n);

    // Traverse from root and verify every leaf `0..n` is reachable exactly once.
    let mut visited_leaves = HashSet::new();
    let mut stack = vec![tree.root];
    while let Some(u) = stack.pop() {
        match (tree.nodes[u].left, tree.nodes[u].right) {
            (None, None) => {
                assert!(u < n);
                assert!(visited_leaves.insert(u), "duplicate leaf {}", u);
            }
            (Some(l), Some(r)) => {
                assert_eq!(tree.nodes[l].parent, Some(u));
                assert_eq!(tree.nodes[r].parent, Some(u));
                assert_eq!(tree.nodes[u].size, tree.nodes[l].size + tree.nodes[r].size);
                stack.push(l);
                stack.push(r);
            }
            _ => panic!("invalid half-populated tree node {}", u),
        }
    }
    assert_eq!(visited_leaves.len(), n);
}

#[test]
fn parallel_progressive_matches_serial_deterministically() {
    let mut rng = Rng(31415926);
    let aas = *b"ARNDCQEGHILKMFPSTWYV";
    let base: Vec<u8> = (0..90).map(|_| aas[rng.next_usize(20)]).collect();
    let mut encoded = Vec::new();
    for i in 0..20 {
        let mut s = base.clone();
        for p in 0..s.len() {
            if rng.next_f64() < 0.12 {
                s[p] = aas[rng.next_usize(20)];
            }
        }
        if i % 3 == 0 {
            s.drain(20..25);
        }
        encoded.push(s.iter().map(|&b| Alphabet::Protein.encode(b)).collect());
    }

    let scoring = ScoringParams::default_for(Alphabet::Protein);
    let sketches = build_sketches(&encoded, Alphabet::Protein, 2);
    let tree = GuideTree::build(&sketches, 2);

    let serial = progressive_align(&encoded, &tree, &scoring, 1, BandConfig::Auto);
    let parallel = progressive_align(&encoded, &tree, &scoring, 2, BandConfig::Auto);
    assert_eq!(serial, parallel, "parallel progressive alignment differed from serial");

    // Verify deterministic parallel refinement matches serial refinement bit-for-bit.
    let mut ref_serial = serial.clone();
    let mut ref_parallel = parallel.clone();
    let st_s = refine_alignment_parallel(&mut ref_serial, &tree, &scoring, 2, BandConfig::Auto, 1);
    let st_p = refine_alignment_parallel(&mut ref_parallel, &tree, &scoring, 2, BandConfig::Auto, 4);
    assert_eq!(ref_serial, ref_parallel, "parallel refinement differed from serial");
    assert_eq!(st_s.splits_evaluated, st_p.splits_evaluated);
    assert_eq!(st_s.splits_accepted, st_p.splits_accepted);
    assert!((st_s.final_sp - st_p.final_sp).abs() < 1e-6);
}

#[test]
fn banded_protein_profile_dp_matches_full_dp() {
    let mut rng = Rng(0x5150_7777_1234);
    let aas = *b"ARNDCQEGHILKMFPSTWYV";
    let base: Vec<u8> = (0..180).map(|_| Alphabet::Protein.encode(aas[rng.next_usize(20)])).collect();

    // Build two multi-sequence sub-alignments with internal gaps and a 6-aa indel between groups.
    let mut group_a = Vec::new();
    for i in 0..5 {
        let mut s = base.clone();
        for p in 0..s.len() {
            if rng.next_f64() < 0.15 {
                s[p] = Alphabet::Protein.encode(aas[rng.next_usize(20)]);
            }
        }
        if i == 0 {
            for p in 30..34 {
                s[p] = GAP_CODE;
            }
        }
        group_a.push(s);
    }
    let mut group_b = Vec::new();
    for i in 0..4 {
        let mut s = base.clone();
        for p in 0..s.len() {
            if rng.next_f64() < 0.15 {
                s[p] = Alphabet::Protein.encode(aas[rng.next_usize(20)]);
            }
        }
        s.drain(90..96);
        if i == 1 {
            for p in 120..123 {
                s[p] = GAP_CODE;
            }
        }
        group_b.push(s);
    }

    let scoring = ScoringParams::default_for(Alphabet::Protein);
    let pa = Profile::from_alignment(&group_a, &scoring, true);
    let pb = Profile::from_alignment(&group_b, &scoring, false);
    let full_ops = align_profiles_full(&pa, &pb, &scoring);
    let banded_ops = align_profiles_banded(&pa, &pb, &scoring, 32)
        .expect("protein profile band should contain optimal path");
    assert_eq!(full_ops, banded_ops);

    // Also verify single-sequence profile fast path matches full DP.
    let single_b = Profile::from_alignment(&[group_b[0].clone()], &scoring, false);
    assert!(single_b.single_seq.is_some());
    let full_single = align_profiles_full(&pa, &single_b, &scoring);
    let banded_single = align_profiles_banded(&pa, &single_b, &scoring, 32)
        .expect("profile-vs-single band should contain optimal path");
    assert_eq!(full_single, banded_single);
}

#[test]
fn concat_multi_marker_supermatrix_and_missing_marker_padding() {
    let tmp_dir = std::env::temp_dir().join(format!("msa_rs_test_concat_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();

    // Marker 1: genomes G1, G2, G3, G4 (G5 missing).
    let m1 = "\
>G1
MKVLYEFQWPDRHIKLMNPSTVY
>G2
MKVLYEFQWPDRHIKLMNPSTVY
>G3
MKVLYEFQ---RHIKLMNPSTVY
>G4
MKVLYEFQWPDRHIKLMNPSTVY
";
    // Marker 2: genomes G1, G2, G4, G5 (G3 missing; G1 has a duplicate shorter copy to test deduplication).
    let m2 = "\
>G1__short
ACDEFGHIK
>G1__long
ACDEFGHIKLMNPQRSTVWYACDEF
>G2__copy1
ACDEFGHIKLMNPQRSTVWYACDEF
>G4__copy1
ACDEFGHIKLMNPQRSTVWYACDEF
>G5__copy1
ACDEFGHIKLMNPQ---VWYACDEF
";
    // Marker 3: gzipped marker present in all 5 genomes with a gappy insertion in G5 only (should be trimmed at 0.5).
    let m3_headers = vec![
        "G1".to_string(),
        "G2".to_string(),
        "G3".to_string(),
        "G4".to_string(),
        "G5".to_string(),
    ];
    let m3_seqs = vec![
        b"LLLLVVVVIIIIAAAA".to_vec(),
        b"LLLLVVVVIIIIAAAA".to_vec(),
        b"LLLLVVVVIIIIAAAA".to_vec(),
        b"LLLLVVVVIIIIAAAA".to_vec(),
        b"LLLLVVVVWWWWWWWWIIIIAAAA".to_vec(),
    ];

    fs::write(tmp_dir.join("marker1.faa"), m1).unwrap();
    fs::write(tmp_dir.join("marker2.faa"), m2).unwrap();
    write_aligned_fasta(&tmp_dir.join("marker3.faa.gz"), &m3_headers, &m3_seqs, 80).unwrap();

    let cfg = ConcatConfig {
        align_cfg: AlignConfig {
            alphabet: Some(Alphabet::Protein),
            mode: AlignMode::Iterative,
            refine_iters: 2,
            threads: 2,
            ..AlignConfig::default()
        },
        trim_gap: 0.5,
        min_markers: 1,
        id_delim: Some("__".to_string()),
        exclude_path: None,
    };

    let out = run_concat(&tmp_dir, &cfg).unwrap();
    let _ = fs::remove_dir_all(&tmp_dir);

    assert_eq!(out.markers.len(), 3);
    assert_eq!(out.genome_ids, vec!["G1", "G2", "G3", "G4", "G5"]);
    assert_eq!(out.supermatrix_seqs.len(), 5);
    for seq in &out.supermatrix_seqs {
        assert_eq!(seq.len(), out.total_cols);
    }
    // Verify G5's marker1 slice is all gaps (`-`).
    let m1_len = out.markers[0].trimmed_len;
    let m2_len = out.markers[1].trimmed_len;
    let m3_len = out.markers[2].trimmed_len;
    assert!(m1_len > 0 && m2_len > 0 && m3_len == 16, "unexpected marker lengths: {}, {}, {}", m1_len, m2_len, m3_len);

    // G5 is index 4; missing marker1 -> first m1_len bytes are '-'.
    assert!(out.supermatrix_seqs[4][..m1_len].iter().all(|&b| b == b'-'));
    // G3 is index 2; missing marker2 -> slice m1_len..(m1_len+m2_len) is all '-'.
    assert!(out.supermatrix_seqs[2][m1_len..(m1_len + m2_len)]
        .iter()
        .all(|&b| b == b'-'));
    // G1 has all 3 markers -> ungapped marker2 segment matches the longer copy.
    let g1_m2: Vec<u8> = out.supermatrix_seqs[0][m1_len..(m1_len + m2_len)]
        .iter()
        .copied()
        .filter(|&b| b != b'-')
        .collect();
    assert_eq!(g1_m2, b"ACDEFGHIKLMNPQRSTVWYACDEF");
    assert_eq!(out.markers[1].dropped_duplicates, 1);
}

#[test]
fn concat_id_delim_splits_at_last_delimiter_preserving_prodigal_ids() {
    let tmp_dir = std::env::temp_dir().join(format!(
        "msa_rs_test_rsplit_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();

    // Prodigal-style IDs contain underscores inside the genome accession (`GCF_000001.1_12`).
    let m1 = "\
>GCF_000001.1_12
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV
>GCF_000002.1_7
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRK
>GCF_000003.1_3
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRD
";
    let m2 = "\
>GCF_000001.1_99
ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY
>GCF_000002.1_44
ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWF
>GCF_000003.1_18
ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWA
";
    fs::write(tmp_dir.join("m1.faa"), m1).unwrap();
    fs::write(tmp_dir.join("m2.faa"), m2).unwrap();

    let cfg = ConcatConfig {
        align_cfg: AlignConfig {
            alphabet: Some(Alphabet::Protein),
            mode: AlignMode::Iterative,
            refine_iters: 1,
            threads: 1,
            ..AlignConfig::default()
        },
        trim_gap: 0.5,
        min_markers: 1,
        id_delim: Some("_".to_string()),
        exclude_path: None,
    };

    let out = run_concat(&tmp_dir, &cfg).unwrap();
    let _ = fs::remove_dir_all(&tmp_dir);

    assert_eq!(
        out.genome_ids,
        vec!["GCF_000001.1", "GCF_000002.1", "GCF_000003.1"]
    );
    assert_eq!(out.markers[0].dropped_duplicates, 0);
    assert_eq!(out.markers[1].dropped_duplicates, 0);
    assert_eq!(out.total_missing_cells, 0);
}

#[test]
fn gzip_roundtrip_fasta_io() {
    let tmp_dir = std::env::temp_dir().join(format!("msa_rs_test_gz_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();

    let in_gz = tmp_dir.join("input.fa.gz");
    let out_gz = tmp_dir.join("aligned.fa.gz");

    let headers = vec![
        "seq1 desc one".to_string(),
        "seq2 desc two".to_string(),
        "seq3 desc three".to_string(),
    ];
    let seqs = vec![
        b"ACGTacgtTTTTGGGGCCCC".to_vec(),
        b"ACGTacgtGGGGCCCC".to_vec(),
        b"ACGTacgtTTTTAAAAGGGGCCCC".to_vec(),
    ];
    write_aligned_fasta(&in_gz, &headers, &seqs, 60).unwrap();

    let loaded = read_fasta(&in_gz).unwrap();
    assert_eq!(loaded.len(), 3);
    assert_eq!(loaded[0].seq, seqs[0]);

    let aln = align_records(&loaded, &AlignConfig::default());
    verify_invariants(&aln.aligned_ascii, &loaded);
    write_aligned_fasta(&out_gz, &aln.headers, &aln.aligned_ascii, 80).unwrap();

    // Verify reading back the gzipped alignment preserves original ungapped sequences verbatim.
    let reloaded = read_fasta(&out_gz).unwrap();
    assert_eq!(reloaded.len(), 3);
    for (a, b) in reloaded.iter().zip(loaded.iter()) {
        assert_eq!(a.header, b.header);
        assert_eq!(a.seq, b.seq);
    }

    let _ = fs::remove_dir_all(&tmp_dir);
}

#[test]
fn concat_excludes_output_path_across_repeated_runs() {
    let tmp_dir = std::env::temp_dir().join(format!("msa_rs_test_self_excl_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();

    fs::write(tmp_dir.join("m1.fa"), ">G1\nACGT\n>G2\nACGT\n").unwrap();
    let out_path = tmp_dir.join("merged.fa");

    let cfg = ConcatConfig {
        align_cfg: AlignConfig {
            alphabet: Some(Alphabet::Dna),
            mode: AlignMode::Iterative,
            refine_iters: 1,
            threads: 1,
            ..AlignConfig::default()
        },
        trim_gap: 0.5,
        min_markers: 1,
        id_delim: None,
        exclude_path: Some(out_path.clone()),
    };

    for run in 0..3 {
        let res = run_concat(&tmp_dir, &cfg).unwrap();
        assert_eq!(res.markers.len(), 1, "run {run} should only discover m1.fa");
        assert_eq!(res.total_cols, 4, "run {run} supermatrix width must remain 4");
        write_aligned_fasta(&out_path, &res.genome_ids, &res.supermatrix_seqs, 80).unwrap();
    }

    let _ = fs::remove_dir_all(&tmp_dir);
}
