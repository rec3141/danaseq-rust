pub mod bam;
pub mod fasta;
pub mod pileup;
pub mod poa;
pub mod polish;
pub mod zlib;

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;

    use crate::bam::encode_bam_bytes;
    use crate::fasta::Contig;
    use crate::poa::poa_consensus_sequences;
    use crate::polish::{polish_assembly, AlignInput, PolishConfig, PolishMode};

    struct Lcg(u64);
    impl Lcg {
        fn new(seed: u64) -> Self {
            Self(seed)
        }
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0
        }
        fn next_f64(&mut self) -> f64 {
            ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
        }
        fn next_base(&mut self) -> u8 {
            b"ACGT"[(self.next_u64() >> 62) as usize]
        }
    }

    fn random_dna_with_homopolymers(len: usize, seed: u64) -> Vec<u8> {
        let mut rng = Lcg::new(seed);
        let mut seq = Vec::with_capacity(len);
        while seq.len() < len {
            let b = rng.next_base();
            // Inject occasional 4-7 bp homopolymer runs to test ONT homopolymer polishing.
            if rng.next_f64() < 0.04 {
                let run = 4 + (rng.next_u64() % 4) as usize;
                for _ in 0..run {
                    if seq.len() < len {
                        seq.push(b);
                    }
                }
            } else {
                seq.push(b);
            }
        }
        seq
    }

    fn mutate_base(b: u8, rng: &mut Lcg) -> u8 {
        let alts = match b {
            b'A' => [b'C', b'G', b'T'],
            b'C' => [b'A', b'G', b'T'],
            b'G' => [b'A', b'C', b'T'],
            _ => [b'A', b'C', b'G'],
        };
        alts[(rng.next_u64() % 3) as usize]
    }

    /// Global Levenshtein edit distance via banded Myers/DP for test QV verification.
    fn edit_distance(a: &[u8], b: &[u8]) -> usize {
        let n = a.len();
        let m = b.len();
        let band = (n.abs_diff(m) + 128).min(m.max(n));
        let inf = n + m + 1;
        let mut prev = vec![inf; m + 1];
        let mut curr = vec![inf; m + 1];
        for j in 0..=m.min(band) {
            prev[j] = j;
        }
        for i in 1..=n {
            let j_lo = i.saturating_sub(band);
            let j_hi = (i + band).min(m);
            for j in j_lo..=j_hi {
                curr[j] = inf;
            }
            if j_lo == 0 {
                curr[0] = i;
            }
            for j in j_lo.max(1)..=j_hi {
                let cost = if a[i - 1] == b[j - 1] { 0 } else { 1 };
                let sub = prev[j - 1] + cost;
                let del = prev[j] + 1;
                let ins = curr[j - 1] + 1;
                curr[j] = sub.min(del).min(ins);
            }
            std::mem::swap(&mut prev, &mut curr);
        }
        prev[m]
    }

    /// Computes Phred QV = -10 * log10(error_rate), capped at 60 for 0 errors.
    fn phred_qv(truth: &[u8], query: &[u8]) -> f64 {
        let ed = edit_distance(truth, query);
        if ed == 0 {
            return 60.0;
        }
        let rate = ed as f64 / truth.len().max(query.len()) as f64;
        -10.0 * rate.log10()
    }

    /// Builds exact CIGAR aligning `read` to `draft` from known mutation events or simple pairwise DP.
    fn pairwise_align_cigar(draft: &[u8], read: &[u8]) -> String {
        let n = draft.len();
        let m = read.len();
        let band = (n.abs_diff(m) + 160).min(n.max(m));
        let neg_inf = i32::MIN / 4;
        let w = 2 * band + 1;
        let mut dp = vec![neg_inf; (n + 1) * w];
        let mut bt = vec![0u8; (n + 1) * w];
        let idx = |i: usize, j: usize| -> Option<usize> {
            let diff = j as isize - i as isize + band as isize;
            if diff >= 0 && (diff as usize) < w {
                Some(i * w + diff as usize)
            } else {
                None
            }
        };

        dp[idx(0, 0).unwrap()] = 0;
        for j in 1..=m.min(band) {
            let k = idx(0, j).unwrap();
            dp[k] = -(j as i32) * 6;
            bt[k] = 2; // I
        }
        for i in 1..=n {
            let j_lo = i.saturating_sub(band);
            let j_hi = (i + band).min(m);
            for j in j_lo..=j_hi {
                let k = idx(i, j).unwrap();
                let mut best = neg_inf;
                let mut mv = 0u8;
                if j > 0 {
                    if let Some(pk) = idx(i - 1, j - 1) {
                        let sub = if draft[i - 1] == read[j - 1] { 5 } else { -4 };
                        let c = dp[pk] + sub;
                        if c > best {
                            best = c;
                            mv = 0; // M
                        }
                    }
                }
                if let Some(pk) = idx(i - 1, j) {
                    let c = dp[pk] - 6;
                    if c > best {
                        best = c;
                        mv = 1; // D
                    }
                }
                if j > 0 {
                    if let Some(pk) = idx(i, j - 1) {
                        let c = dp[pk] - 6;
                        if c > best {
                            best = c;
                            mv = 2; // I
                        }
                    }
                }
                dp[k] = best;
                bt[k] = mv;
            }
        }

        let mut ops: Vec<u8> = Vec::with_capacity(n + m);
        let mut i = n;
        let mut j = m;
        while i > 0 || j > 0 {
            let mv = bt[idx(i, j).unwrap()];
            match mv {
                0 => {
                    ops.push(b'M');
                    i -= 1;
                    j -= 1;
                }
                1 => {
                    ops.push(b'D');
                    i -= 1;
                }
                _ => {
                    ops.push(b'I');
                    j -= 1;
                }
            }
        }
        ops.reverse();

        let mut cigar = String::new();
        let mut cur = 0u8;
        let mut run = 0usize;
        for op in ops {
            if op == cur {
                run += 1;
            } else {
                if run > 0 {
                    cigar.push_str(&format!("{}{}", run, cur as char));
                }
                cur = op;
                run = 1;
            }
        }
        if run > 0 {
            cigar.push_str(&format!("{}{}", run, cur as char));
        }
        cigar
    }

    fn temp_path(tag: &str) -> PathBuf {
        let mut p = std::env::temp_dir();
        p.push(format!("lr_polish_rs_test_{}_{}", std::process::id(), tag));
        p
    }

    fn simulate_noisy_read(truth: &[u8], snp_rate: f64, indel_rate: f64, rng: &mut Lcg) -> Vec<u8> {
        let mut out = Vec::with_capacity(truth.len());
        let mut i = 0;
        while i < truth.len() {
            let r = rng.next_f64();
            if r < indel_rate * 0.5 && i > 2 && i + 2 < truth.len() {
                // 1 bp deletion
                i += 1;
                continue;
            } else if r < indel_rate && i > 2 && i + 2 < truth.len() {
                // 1 bp insertion
                out.push(truth[i]);
                out.push(rng.next_base());
                i += 1;
                continue;
            } else if r < indel_rate + snp_rate {
                out.push(mutate_base(truth[i], rng));
            } else {
                out.push(truth[i]);
            }
            i += 1;
        }
        out
    }

    #[test]
    fn test_exact_snp_error_recovery() {
        let truth = random_dna_with_homopolymers(2000, 101);
        let mut rng = Lcg::new(202);
        let mut draft = truth.clone();
        let mut snp_count = 0usize;
        for i in 10..draft.len() - 10 {
            if rng.next_f64() < 0.025 {
                draft[i] = mutate_base(draft[i], &mut rng);
                snp_count += 1;
            }
        }
        assert!(snp_count >= 30);

        let mut records_owned: Vec<(String, String, Vec<u8>, Vec<u8>)> = Vec::new();
        for r_idx in 0..25 {
            let mut rseq = truth.clone();
            // Add 2% random SNP noise to reads.
            for b in &mut rseq {
                if rng.next_f64() < 0.02 {
                    *b = mutate_base(*b, &mut rng);
                }
            }
            let cigar = format!("{}M", draft.len());
            let qual = vec![25u8; rseq.len()];
            records_owned.push((format!("r{}", r_idx), cigar, rseq, qual));
        }

        let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = records_owned
            .iter()
            .map(|(qn, cig, seq, q)| (qn.as_str(), 0, 0, 60, 0, cig.as_str(), seq.as_slice(), Some(q.as_slice())))
            .collect();
        let bam_bytes = encode_bam_bytes(&[("ctg1", draft.len())], true, &bam_recs).unwrap();
        let bam_path = temp_path("snp.bam");
        fs::write(&bam_path, bam_bytes).unwrap();

        let drafts = vec![Contig {
            name: "ctg1".to_string(),
            desc: None,
            seq: draft.clone(),
        }];
        let cfg = PolishConfig {
            min_cov: 3,
            min_mapq: 10,
            window: 500,
            threads: 2,
            ..Default::default()
        };
        let (polished, stats) = polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg).unwrap();
        let _ = fs::remove_file(&bam_path);

        assert_eq!(polished[0].seq, truth);
        assert_eq!(stats.total_snps_fixed as usize, snp_count);
    }

    #[test]
    fn test_homopolymer_contraction_and_expansion_recovery() {
        let mut truth = random_dna_with_homopolymers(1800, 303);
        // Ensure explicit long homopolymers (5-8 bp) throughout truth.
        for pos in (100..1700).step_by(120) {
            let b = b"ACGT"[(pos / 120) % 4];
            for k in 0..6 {
                truth[pos + k] = b;
            }
        }

        // Introduce 3.5% homopolymer contractions and expansions into draft.
        let mut rng = Lcg::new(404);
        let mut draft = Vec::with_capacity(truth.len());
        let mut i = 0usize;
        let mut hp_mutations = 0usize;
        while i < truth.len() {
            let b = truth[i];
            let mut run = 1;
            while i + run < truth.len() && truth[i + run] == b {
                run += 1;
            }
            if run >= 3 && i > 20 && i + run + 20 < truth.len() {
                let r = rng.next_f64();
                if r < 0.35 {
                    // Contraction by 1-2 bp
                    let drop = if run >= 5 && rng.next_f64() < 0.4 { 2 } else { 1 };
                    for _ in 0..(run - drop) {
                        draft.push(b);
                    }
                    hp_mutations += 1;
                } else if r < 0.70 {
                    // Expansion by 1-2 bp
                    let extra = if rng.next_f64() < 0.4 { 2 } else { 1 };
                    for _ in 0..(run + extra) {
                        draft.push(b);
                    }
                    hp_mutations += 1;
                } else {
                    for _ in 0..run {
                        draft.push(b);
                    }
                }
            } else {
                for _ in 0..run {
                    draft.push(b);
                }
            }
            i += run;
        }
        assert!(hp_mutations >= 15);
        let pre_ed = edit_distance(&truth, &draft);
        assert!(pre_ed >= 15);

        let mut records_owned = Vec::new();
        for r_idx in 0..25 {
            let rseq = simulate_noisy_read(&truth, 0.01, 0.03, &mut rng);
            let cigar = pairwise_align_cigar(&draft, &rseq);
            let qual = vec![20u8; rseq.len()];
            records_owned.push((format!("hp_{}", r_idx), cigar, rseq, qual));
        }

        let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = records_owned
            .iter()
            .map(|(qn, cig, seq, q)| (qn.as_str(), 0, 0, 60, 0, cig.as_str(), seq.as_slice(), Some(q.as_slice())))
            .collect();
        let bam_bytes = encode_bam_bytes(&[("hp_ctg", draft.len())], true, &bam_recs).unwrap();
        let bam_path = temp_path("hp.bam");
        fs::write(&bam_path, bam_bytes).unwrap();

        let drafts = vec![Contig {
            name: "hp_ctg".to_string(),
            desc: None,
            seq: draft.clone(),
        }];
        let cfg = PolishConfig {
            mode: PolishMode::Auto,
            window: 500,
            threads: 2,
            ..Default::default()
        };
        let (polished, stats) = polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg).unwrap();
        let _ = fs::remove_file(&bam_path);

        let post_ed = edit_distance(&truth, &polished[0].seq);
        assert!(
            post_ed <= 1,
            "expected near-exact homopolymer recovery: pre_ed={}, post_ed={}",
            pre_ed,
            post_ed
        );
        assert!(stats.total_homopolymer_edits > 0);
    }

    #[test]
    fn test_combined_ont_5pct_draft_q20_to_q40_plus() {
        let truth = random_dna_with_homopolymers(2500, 505);
        let mut rng = Lcg::new(606);
        let mut draft = Vec::with_capacity(truth.len());
        let mut i = 0usize;
        while i < truth.len() {
            if i > 15 && i + 15 < truth.len() {
                let r = rng.next_f64();
                if r < 0.015 {
                    // Deletion error in draft
                    i += 1;
                    continue;
                } else if r < 0.030 {
                    // Insertion (homopolymer-biased) error in draft
                    draft.push(truth[i]);
                    draft.push(truth[i]);
                    i += 1;
                    continue;
                } else if r < 0.050 {
                    // SNP error in draft
                    draft.push(mutate_base(truth[i], &mut rng));
                    i += 1;
                    continue;
                }
            }
            draft.push(truth[i]);
            i += 1;
        }

        let pre_qv = phred_qv(&truth, &draft);
        assert!(pre_qv < 20.0, "pre_qv should be < Q20, got {:.2}", pre_qv);

        let mut records_owned = Vec::new();
        for r_idx in 0..30 {
            let rseq = simulate_noisy_read(&truth, 0.02, 0.03, &mut rng);
            let cigar = pairwise_align_cigar(&draft, &rseq);
            let qual = vec![18u8; rseq.len()];
            records_owned.push((format!("ont_{}", r_idx), cigar, rseq, qual));
        }

        let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = records_owned
            .iter()
            .map(|(qn, cig, seq, q)| (qn.as_str(), 0, 0, 60, 0, cig.as_str(), seq.as_slice(), Some(q.as_slice())))
            .collect();
        let bam_bytes = encode_bam_bytes(&[("ont_ctg", draft.len())], true, &bam_recs).unwrap();
        let bam_path = temp_path("ont5.bam");
        fs::write(&bam_path, bam_bytes).unwrap();

        let drafts = vec![Contig {
            name: "ont_ctg".to_string(),
            desc: None,
            seq: draft.clone(),
        }];
        let cfg = PolishConfig {
            mode: PolishMode::Auto,
            window: 500,
            overlap: 50,
            threads: 2,
            ..Default::default()
        };
        let (polished, _stats) = polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg).unwrap();
        let _ = fs::remove_file(&bam_path);

        let post_qv = phred_qv(&truth, &polished[0].seq);
        assert!(
            post_qv >= 40.0,
            "expected Q40+ post-polish QV from {:.2}, got {:.2} (ed={})",
            pre_qv,
            post_qv,
            edit_distance(&truth, &polished[0].seq)
        );
    }

    #[test]
    fn test_low_coverage_preservation_all_modes() {
        let draft_seq = random_dna_with_homopolymers(1000, 707);
        let mut alt_seq = draft_seq.clone();
        // Mutate 10% of bases across both halves so any unwanted polishing is caught while preserving homology.
        let mut rng = Lcg::new(808);
        for (i, b) in alt_seq.iter_mut().enumerate() {
            if i % 10 == 5 {
                *b = mutate_base(*b, &mut rng);
            }
        }

        // Only 2 reads cover [0..500) (below min_cov=3), and 5 reads cover [500..1000).
        let mut records_owned = Vec::new();
        for i in 0..2 {
            records_owned.push((
                format!("lo_{}", i),
                0usize,
                "500M".to_string(),
                alt_seq[0..500].to_vec(),
            ));
        }
        for i in 0..5 {
            records_owned.push((
                format!("hi_{}", i),
                500usize,
                "500M".to_string(),
                alt_seq[500..1000].to_vec(),
            ));
        }
        let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = records_owned
            .iter()
            .map(|(qn, pos, cig, seq)| (qn.as_str(), 0, *pos, 60, 0, cig.as_str(), seq.as_slice(), None))
            .collect();
        let bam_bytes = encode_bam_bytes(&[("cov_ctg", draft_seq.len())], true, &bam_recs).unwrap();
        let bam_path = temp_path("lowcov.bam");
        fs::write(&bam_path, bam_bytes).unwrap();

        let drafts = vec![Contig {
            name: "cov_ctg".to_string(),
            desc: None,
            seq: draft_seq.clone(),
        }];

        for mode in [PolishMode::Pileup, PolishMode::Auto, PolishMode::Poa] {
            let cfg = PolishConfig {
                min_cov: 3,
                window: 500,
                overlap: 50,
                mode,
                threads: 2,
                ..Default::default()
            };
            let (polished, stats) =
                polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg).unwrap();
            assert_eq!(
                &polished[0].seq[0..500],
                &draft_seq[0..500],
                "low-cov region altered in mode {:?}",
                mode
            );
            assert_eq!(
                &polished[0].seq[500..1000],
                &alt_seq[500..1000],
                "high-cov region not polished in mode {:?}",
                mode
            );
            assert_eq!(stats.total_low_cov_bases, 500);
        }
        let _ = fs::remove_file(&bam_path);
    }

    #[test]
    fn test_poa_vs_pileup_equivalence_and_bam_sam_parity() {
        let truth = random_dna_with_homopolymers(1200, 909);
        let mut rng = Lcg::new(1010);
        let mut draft = truth.clone();
        // Inject SNPs and indels including right near the 500 bp window boundary!
        draft[100] = mutate_base(draft[100], &mut rng);
        draft[499] = mutate_base(draft[499], &mut rng);
        draft[500] = mutate_base(draft[500], &mut rng);
        draft[800] = mutate_base(draft[800], &mut rng);
        // Delete 2 bp at pos 300 and insert 2 bp at pos 650.
        draft.remove(300);
        draft.remove(300);
        draft.insert(650, b'G');
        draft.insert(651, b'T');

        let mut records_owned = Vec::new();
        let mut sam_text = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg_eq\tLN:{}\n",
            draft.len()
        );
        for r_idx in 0..20 {
            let rseq = simulate_noisy_read(&truth, 0.015, 0.02, &mut rng);
            let cigar = pairwise_align_cigar(&draft, &rseq);
            let qual = vec![22u8; rseq.len()];
            let qual_ascii: String = qual.iter().map(|&q| (q + 33) as char).collect();
            let seq_str = String::from_utf8(rseq.clone()).unwrap();
            sam_text.push_str(&format!(
                "rd_{}\t0\tctg_eq\t1\t60\t{}\t*\t0\t0\t{}\t{}\n",
                r_idx, cigar, seq_str, qual_ascii
            ));
            records_owned.push((format!("rd_{}", r_idx), cigar, rseq, qual));
        }

        let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = records_owned
            .iter()
            .map(|(qn, cig, seq, q)| (qn.as_str(), 0, 0, 60, 0, cig.as_str(), seq.as_slice(), Some(q.as_slice())))
            .collect();
        let bam_bytes = encode_bam_bytes(&[("ctg_eq", draft.len())], true, &bam_recs).unwrap();
        let bam_path = temp_path("parity.bam");
        let sam_path = temp_path("parity.sam");
        fs::write(&bam_path, bam_bytes).unwrap();
        fs::write(&sam_path, sam_text).unwrap();

        let drafts = vec![Contig {
            name: "ctg_eq".to_string(),
            desc: None,
            seq: draft.clone(),
        }];

        let cfg_pileup = PolishConfig {
            mode: PolishMode::Pileup,
            window: 500,
            overlap: 50,
            threads: 2,
            ..Default::default()
        };
        let cfg_poa = PolishConfig {
            mode: PolishMode::Poa,
            window: 500,
            overlap: 50,
            threads: 2,
            ..Default::default()
        };

        let (bam_pileup, st_bam) =
            polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg_pileup).unwrap();
        let (sam_pileup, st_sam) =
            polish_assembly(&drafts, AlignInput::Sam(&sam_path), &cfg_pileup).unwrap();
        let (bam_poa, st_poa) =
            polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg_poa).unwrap();

        let _ = fs::remove_file(&bam_path);
        let _ = fs::remove_file(&sam_path);

        // Exact BAM vs SAM parity.
        assert_eq!(bam_pileup[0].seq, sam_pileup[0].seq);
        assert_eq!(st_bam.total_snps_fixed, st_sam.total_snps_fixed);
        assert_eq!(st_bam.total_dels_fixed, st_sam.total_dels_fixed);
        assert_eq!(st_bam.total_ins_events_fixed, st_sam.total_ins_events_fixed);

        // Pileup and POA both recover the truth sequence identically.
        assert_eq!(bam_pileup[0].seq, truth);
        assert_eq!(bam_poa[0].seq, truth);
        assert!(st_poa.poa_windows_triggered >= 3);
    }

    #[test]
    fn test_standalone_spoa_heaviest_bundle_indels() {
        let truth = b"ACGTACGTAAAAAATGCTAGCATCGATCG";
        // Draft has 2 bp contraction in A-run, 1 SNP, and 2 bp spurious insertion.
        let draft = b"ACGTACGTAAAATGCGTTAGCATCGATCG";
        let reads: Vec<&[u8]> = vec![
            truth,
            truth,
            truth,
            truth,
            truth,
            b"ACGTACGTAAAAAAATGCTAGCATCGATCG", // noisy +1A
            b"ACGTACGTAAAAATGCTAGCATCGATCG",   // noisy -1A
            b"ACGTACGTAAAAAATGCTAGCATCGATCA",  // noisy SNP
        ];
        let consensus = poa_consensus_sequences(draft, &reads);
        assert_eq!(consensus, truth);
    }

    #[test]
    fn test_quality_weighted_consensus() {
        let draft = b"AAAAAAAAAA".to_vec();
        // 3 high-Q reads (Q35) vote 'C' at pos 4; 4 very-low-Q reads (Q5) vote 'G' at pos 4.
        // Weighted sum: C = 3*35 = 105 > G = 4*5 = 20 -> 'C' wins!
        let mut records_owned = Vec::new();
        for i in 0..3 {
            let mut s = draft.clone();
            s[4] = b'C';
            records_owned.push((format!("hq_{}", i), "10M".to_string(), s, vec![35u8; 10]));
        }
        for i in 0..4 {
            let mut s = draft.clone();
            s[4] = b'G';
            records_owned.push((format!("lq_{}", i), "10M".to_string(), s, vec![5u8; 10]));
        }
        let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = records_owned
            .iter()
            .map(|(qn, cig, seq, q)| (qn.as_str(), 0, 0, 60, 0, cig.as_str(), seq.as_slice(), Some(q.as_slice())))
            .collect();
        let bam_bytes = encode_bam_bytes(&[("q_ctg", draft.len())], true, &bam_recs).unwrap();
        let bam_path = temp_path("qual.bam");
        fs::write(&bam_path, bam_bytes).unwrap();

        let drafts = vec![Contig {
            name: "q_ctg".to_string(),
            desc: None,
            seq: draft,
        }];
        let cfg = PolishConfig {
            mode: PolishMode::Pileup,
            min_cov: 3,
            ..Default::default()
        };
        let (polished, _) = polish_assembly(&drafts, AlignInput::Bam(&bam_path), &cfg).unwrap();
        let _ = fs::remove_file(&bam_path);

        assert_eq!(polished[0].seq[4], b'C');
    }

    #[test]
    fn test_auto_mode_triggers_poa_and_filters_unsorted_sam() {
        let truth = random_dna_with_homopolymers(600, 1212);
        let mut rng = Lcg::new(1313);
        let mut draft = truth.clone();
        // Introduce clustered deletions in draft + split-indel reads so indel discordance exceeds 5%.
        for &p in &[100usize, 140, 180, 220, 260, 300, 340, 380, 420] {
            draft[p] = mutate_base(draft[p], &mut rng);
        }

        let mut sam_text = format!(
            "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctg_auto\tLN:{}\n@SQ\tSN:ctg_untouched\tLN:200\n",
            draft.len()
        );
        // Add 14 reads aligned to truth and 6 reads with clustered 1bp deletions to trigger >5% discordance.
        for r_idx in 0..20 {
            let mut rseq = truth.clone();
            if r_idx < 6 {
                // Inject deletions at 35 distinct positions across window 0 (35/500 = 7% > 5%).
                for k in (20..480).step_by(13).rev() {
                    rseq.remove(k);
                }
            }
            let cigar = pairwise_align_cigar(&draft, &rseq);
            let seq_str = String::from_utf8(rseq).unwrap();
            sam_text.push_str(&format!(
                "ar_{}\t0\tctg_auto\t1\t60\t{}\t*\t0\t0\t{}\t*\n",
                r_idx, cigar, seq_str
            ));
        }
        // Add filtered records (low MAPQ=5, secondary=0x100, supplementary=0x800, unmapped=0x4).
        let bogus = "A".repeat(draft.len());
        sam_text.push_str(&format!(
            "low_mq\t0\tctg_auto\t1\t5\t{}M\t*\t0\t0\t{}\t*\n",
            draft.len(),
            bogus
        ));
        sam_text.push_str(&format!(
            "sec_rd\t256\tctg_auto\t1\t60\t{}M\t*\t0\t0\t{}\t*\n",
            draft.len(),
            bogus
        ));
        sam_text.push_str(&format!(
            "sup_rd\t2048\tctg_auto\t1\t60\t{}M\t*\t0\t0\t{}\t*\n",
            draft.len(),
            bogus
        ));
        sam_text.push_str("unmap\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n");

        let sam_path = temp_path("auto_unsorted.sam");
        fs::write(&sam_path, sam_text).unwrap();

        let untouched = random_dna_with_homopolymers(200, 1414);
        let drafts = vec![
            Contig {
                name: "ctg_auto".to_string(),
                desc: None,
                seq: draft,
            },
            Contig {
                name: "ctg_untouched".to_string(),
                desc: None,
                seq: untouched.clone(),
            },
        ];
        let cfg = PolishConfig {
            mode: PolishMode::Auto,
            poa_threshold: 0.05,
            window: 500,
            overlap: 50,
            min_mapq: 10,
            threads: 2,
            ..Default::default()
        };
        let (polished, stats) = polish_assembly(&drafts, AlignInput::Sam(&sam_path), &cfg).unwrap();
        let _ = fs::remove_file(&sam_path);

        assert_eq!(polished[0].seq, truth);
        assert_eq!(polished[1].seq, untouched);
        assert!(stats.poa_windows_triggered >= 1);
        assert_eq!(stats.reads_accepted, 20);
        // Only target-contig filtered alignments (low MAPQ, secondary, supplementary) are counted;
        // unmapped records without a target contig are excluded consistently across all input paths.
        assert_eq!(stats.reads_filtered, 3);
        let json = stats.to_json();
        assert!(json.contains("\"poa_windows_triggered\":"));
        assert!(json.contains("\"throughput_mbp_per_s\":"));
    }
}
