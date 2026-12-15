//! Pure-Rust eukaryotic intron-aware gene predictor implementing MetaEuk semantics
//! in both homology-guided and ab initio modes.

pub mod abinitio;
pub mod fasta;
pub mod homology;
pub mod output;
pub mod seq;
pub mod splice;
pub mod zlib;

#[cfg(test)]
mod tests {
    use crate::abinitio::{predict_contig_abinitio, CodingModel};
    use crate::fasta::FastaRecord;
    use crate::homology::{predict_contig_homology, ProteinIndex};
    use crate::output::{format_metaeuk_header, write_metaeuk_outputs, OutputPaths};
    use crate::seq::{revcomp_ascii, translate_cds_ascii};
    use crate::splice::PredictConfig;

    /// Builds a clean synthetic multi-exon DNA sequence from codon-level exons separated by
    /// canonical `GT..AG` (or `GC..AG`) introns with realistic consensus donor/branch/acceptor signals,
    /// inserting in-frame stop codons inside introns to prevent unspliced read-through.
    fn build_synthetic_gene(
        cds_codons: &[&str],
        split_nt_positions: &[usize],
        intron_lens: &[usize],
        use_gc_donor: bool,
    ) -> (Vec<u8>, Vec<u8>, Vec<(usize, usize)>) {
        assert_eq!(split_nt_positions.len(), intron_lens.len());
        let mut full_cds = String::new();
        for &c in cds_codons {
            full_cds.push_str(c);
        }
        let cds_bytes = full_cds.as_bytes().to_vec();
        let prot_bytes = translate_cds_ascii(&cds_bytes);

        let flank_5 = b"CTATATTAAATCTCGTCATTTCTAGACAAACCAAA";
        let flank_3 = b"TAAATCTATATTACTTAGCGCTATTCGACTAGATT";

        let mut contig = Vec::new();
        contig.extend_from_slice(flank_5);

        let mut exon_coords = Vec::new();
        let mut prev_cds = 0usize;

        for (i, (&split_nt, &intron_len)) in split_nt_positions
            .iter()
            .zip(intron_lens.iter())
            .enumerate()
        {
            assert!(intron_len >= 40, "test helper expects intron >= 40 bp");
            let ex_s = contig.len();
            contig.extend_from_slice(&cds_bytes[prev_cds..split_nt]);
            let ex_e = contig.len() - 1;
            exon_coords.push((ex_s, ex_e));

            // Construct intron of exact length `intron_len` with donor GTRAGT, internal stops,
            // branch point CTAAC, polypyrimidine tract, and acceptor CAG.
            let mut intron = Vec::with_capacity(intron_len);
            if use_gc_donor {
                intron.extend_from_slice(b"GCAAGT");
            } else {
                intron.extend_from_slice(b"GTAAGT");
            }
            // Middle filler containing stops in all 3 frames (TAA / TAG / TGA)
            let tail_len = 22; // CTAAC (5) + TTTTCTTTCTCTTC (14) + CAG (3) = 22
            let mid_len = intron_len - 6 - tail_len;
            let stop_pat = b"TAATAGTGAATTATAG";
            for k in 0..mid_len {
                intron.push(stop_pat[(k + i * 3) % stop_pat.len()]);
            }
            intron.extend_from_slice(b"CTAACTTTTCTTTCTCTTCCAG");
            assert_eq!(intron.len(), intron_len);
            contig.extend_from_slice(&intron);
            prev_cds = split_nt;
        }

        let last_s = contig.len();
        contig.extend_from_slice(&cds_bytes[prev_cds..]);
        let last_e = contig.len() - 1;
        exon_coords.push((last_s, last_e));
        contig.extend_from_slice(flank_3);

        (contig, prot_bytes, exon_coords)
    }

    /// Returns 80 sense codons starting with ATG (high eukaryotic coding signal, no internal stops).
    fn sample_80_codons() -> Vec<&'static str> {
        vec![
            "ATG", "GCT", "GAA", "AAG", "CTG", "ATC", "GGT", "TCC", "AAC", "GAC", "GTC", "AAG",
            "TTC", "CAG", "GCC", "CTG", "GAA", "GGC", "ATC", "AAG", "ACC", "GTC", "CTG", "GAG",
            "AAG", "TTC", "GGT", "GAC", "AAC", "CTG", "ATC", "GCC", "CAG", "GTC", "AAG", "GAA",
            "TCC", "CTG", "GGC", "AAC", "ATC", "AAG", "GAC", "GTC", "TTC", "CAG", "GCC", "CTG",
            "GAA", "AAG", "ATC", "GGC", "TCC", "GTC", "AAC", "GAC", "CTG", "AAG", "TTC", "CAG",
            "GCC", "GAA", "GGC", "ATC", "CTG", "ACC", "GTC", "AAG", "GAC", "TTC", "GGT", "AAC",
            "CTG", "ATC", "GCC", "CAG", "GTC", "AAG", "GAA", "CTG",
        ]
    }

    #[test]
    fn test_two_exon_phase0_phase1_phase2_both_modes() {
        let codons = sample_80_codons();
        // Test phase 0 (split at 120 nt = 40*3), phase 1 (split at 121 nt), phase 2 (split at 122 nt)
        // with frame-shifting intron lengths (80 bp, 85 bp, 83 bp)
        for &(split_nt, intron_len, expected_phase1) in
            &[(120usize, 81usize, 0u8), (121, 82, 2u8), (122, 83, 1u8)]
        {
            let (contig, true_prot, true_exons) =
                build_synthetic_gene(&codons, &[split_nt], &[intron_len], false);
            let cfg = PredictConfig::default();

            // 1. Homology-guided mode
            let ref_rec = FastaRecord {
                id: "ref_prot_1".to_string(),
                seq: true_prot.clone(),
            };
            let index = ProteinIndex::from_records(&[ref_rec]);
            let hom_genes = predict_contig_homology("ctg1", 0, &contig, &index, &cfg);
            assert_eq!(
                hom_genes.len(),
                1,
                "homology failed for split_nt={}",
                split_nt
            );
            let hg = &hom_genes[0];
            assert_eq!(hg.strand, '+');
            assert_eq!(hg.exons.len(), 2, "expected 2 exons in homology mode");
            assert_eq!(hg.n_gt_ag, 1);
            assert_eq!(hg.protein_seq, true_prot);
            assert_eq!(hg.exons[0].start, true_exons[0].0);
            assert_eq!(hg.exons[0].end, true_exons[0].1);
            assert_eq!(hg.exons[1].start, true_exons[1].0);
            assert_eq!(hg.exons[1].end, true_exons[1].1);
            assert_eq!(hg.exons[0].phase, 0);
            assert_eq!(hg.exons[1].phase, expected_phase1);

            // 2. Ab initio mode
            let model = CodingModel::universal(0.52);
            let ab_genes = predict_contig_abinitio("ctg1", 0, &contig, &model, &cfg);
            assert_eq!(
                ab_genes.len(),
                1,
                "ab initio failed for split_nt={}",
                split_nt
            );
            let ag = &ab_genes[0];
            assert_eq!(ag.strand, '+');
            assert_eq!(ag.exons.len(), 2, "expected 2 exons in ab initio mode");
            assert_eq!(ag.n_gt_ag, 1);
            assert_eq!(ag.protein_seq, true_prot);
            assert_eq!(ag.exons[0].start, true_exons[0].0);
            assert_eq!(ag.exons[0].end, true_exons[0].1);
            assert_eq!(ag.exons[1].start, true_exons[1].0);
            assert_eq!(ag.exons[1].end, true_exons[1].1);
            assert_eq!(ag.exons[1].phase, expected_phase1);
        }
    }

    #[test]
    fn test_four_exon_mixed_phases_both_modes() {
        let mut codons = sample_80_codons();
        // Extend to 120 codons (360 nt) for 4 distinct exons
        codons.extend_from_slice(&sample_80_codons()[40..]);
        // Introns at nt 90 (phase 0), nt 181 (phase 1), nt 272 (phase 2)
        let splits = [90usize, 181, 272];
        let introns = [75usize, 82, 79]; // non-multiples of 3 to force reading-frame shifts
        let (contig, true_prot, true_exons) =
            build_synthetic_gene(&codons, &splits, &introns, false);
        let cfg = PredictConfig::default();

        // Homology mode
        let index = ProteinIndex::from_records(&[FastaRecord {
            id: "ref_4exon".to_string(),
            seq: true_prot.clone(),
        }]);
        let hom_genes = predict_contig_homology("ctg4", 0, &contig, &index, &cfg);
        assert_eq!(hom_genes.len(), 1);
        assert_eq!(hom_genes[0].exons.len(), 4);
        assert_eq!(hom_genes[0].n_gt_ag, 3);
        assert_eq!(hom_genes[0].protein_seq, true_prot);
        for (pred_ex, &(ts, te)) in hom_genes[0].exons.iter().zip(true_exons.iter()) {
            assert_eq!((pred_ex.start, pred_ex.end), (ts, te));
        }

        // Ab initio mode
        let model = CodingModel::universal(0.52);
        let ab_genes = predict_contig_abinitio("ctg4", 0, &contig, &model, &cfg);
        assert_eq!(ab_genes.len(), 1);
        assert_eq!(ab_genes[0].exons.len(), 4);
        assert_eq!(ab_genes[0].n_gt_ag, 3);
        assert_eq!(ab_genes[0].protein_seq, true_prot);
        for (pred_ex, &(ts, te)) in ab_genes[0].exons.iter().zip(true_exons.iter()) {
            assert_eq!((pred_ex.start, pred_ex.end), (ts, te));
        }
    }

    #[test]
    fn test_reverse_strand_multi_exon_both_modes() {
        let codons = sample_80_codons();
        // Phase-1 intron on + strand, then reverse-complement entire contig
        let (fwd_contig, true_prot, _) = build_synthetic_gene(&codons, &[121], &[77], false);
        let rev_contig = revcomp_ascii(&fwd_contig);
        let cfg = PredictConfig::default();

        // Homology mode
        let index = ProteinIndex::from_records(&[FastaRecord {
            id: "ref_rev".to_string(),
            seq: true_prot.clone(),
        }]);
        let hom_genes = predict_contig_homology("ctg_rev", 0, &rev_contig, &index, &cfg);
        assert_eq!(hom_genes.len(), 1);
        assert_eq!(hom_genes[0].strand, '-');
        assert_eq!(hom_genes[0].exons.len(), 2);
        assert_eq!(hom_genes[0].protein_seq, true_prot);
        // On '-' strand, 5'->3' exons have descending forward coordinates
        assert!(hom_genes[0].exons[0].start > hom_genes[0].exons[1].start);

        // Ab initio mode
        let model = CodingModel::universal(0.52);
        let ab_genes = predict_contig_abinitio("ctg_rev", 0, &rev_contig, &model, &cfg);
        assert_eq!(ab_genes.len(), 1);
        assert_eq!(ab_genes[0].strand, '-');
        assert_eq!(ab_genes[0].exons.len(), 2);
        assert_eq!(ab_genes[0].protein_seq, true_prot);
        assert!(ab_genes[0].exons[0].start > ab_genes[0].exons[1].start);
    }

    #[test]
    fn test_gc_ag_splice_site_support() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[120], &[72], true);
        let cfg = PredictConfig {
            allow_gc_ag: true,
            ..Default::default()
        };
        let index = ProteinIndex::from_records(&[FastaRecord {
            id: "ref_gcag".to_string(),
            seq: true_prot.clone(),
        }]);
        let hom_genes = predict_contig_homology("ctg_gc", 0, &contig, &index, &cfg);
        assert_eq!(hom_genes.len(), 1);
        assert_eq!(hom_genes[0].exons.len(), 2);
        assert_eq!(hom_genes[0].n_gc_ag, 1);
        assert_eq!(hom_genes[0].protein_seq, true_prot);
    }

    #[test]
    fn test_max_intron_enforcement() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[120], &[400], false);
        let strict_cfg = PredictConfig {
            max_intron: 200,
            metaeuk_tcov: 0.75,
            ..Default::default()
        };

        // Homology mode: intron (400 bp) > max_intron (200 bp), cannot form full 2-exon gene (>=75% tcov)
        let index = ProteinIndex::from_records(&[FastaRecord {
            id: "ref_long_intron".to_string(),
            seq: true_prot.clone(),
        }]);
        let hom_strict = predict_contig_homology("ctg_mi", 0, &contig, &index, &strict_cfg);
        assert!(
            hom_strict.iter().all(|g| g.exons.len() == 1),
            "no intron > max_intron should be spliced in homology mode"
        );

        // Ab initio mode: must not bridge the 400 bp intron when max_intron = 200
        let model = CodingModel::universal(0.52);
        let ab_strict = predict_contig_abinitio("ctg_mi", 0, &contig, &model, &strict_cfg);
        for g in &ab_strict {
            for w in g.exons.windows(2) {
                let ilen = w[1].start - w[0].end - 1;
                assert!(
                    ilen <= 200,
                    "ab initio bridged intron of {} bp > max_intron=200",
                    ilen
                );
            }
        }

        // With max_intron = 600, both modes cleanly recover the 2-exon gene
        let relaxed_cfg = PredictConfig {
            max_intron: 600,
            ..Default::default()
        };
        let hom_ok = predict_contig_homology("ctg_mi", 0, &contig, &index, &relaxed_cfg);
        assert_eq!(hom_ok.len(), 1);
        assert_eq!(hom_ok[0].exons.len(), 2);
        let ab_ok = predict_contig_abinitio("ctg_mi", 0, &contig, &model, &relaxed_cfg);
        assert_eq!(ab_ok.len(), 1);
        assert_eq!(ab_ok[0].exons.len(), 2);
    }

    #[test]
    fn test_metaeuk_output_formatting_and_gff3() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[121], &[77], false);
        let cfg = PredictConfig::default();
        let index = ProteinIndex::from_records(&[FastaRecord {
            id: "235443_0:000abc".to_string(),
            seq: true_prot.clone(),
        }]);
        let genes = predict_contig_homology("contig_42", 7, &contig, &index, &cfg);
        assert_eq!(genes.len(), 1);

        let hdr = format_metaeuk_header(&genes[0]);
        let fields: Vec<&str> = hdr.split('|').collect();
        // target|contig|strand|bitscore|evalue|n_exons|start|end|exon0|exon1 -> 10 fields
        assert_eq!(fields.len(), 10);
        assert_eq!(fields[0], "235443_0:000abc");
        assert_eq!(fields[1], "contig_42");
        assert_eq!(fields[2], "+");
        assert_eq!(fields[5], "2");

        let tmp_dir = std::env::temp_dir().join(format!("metaeuk_rs_test_{}", std::process::id()));
        let paths = OutputPaths::from_prefix_or_dir(&tmp_dir, true).unwrap();
        write_metaeuk_outputs(&genes, &paths).unwrap();

        let prot_txt = std::fs::read_to_string(&paths.proteins).unwrap();
        let cod_txt = std::fs::read_to_string(&paths.codons).unwrap();
        let gff_txt = std::fs::read_to_string(&paths.gff).unwrap();
        let tsv_txt = std::fs::read_to_string(&paths.headers).unwrap();

        assert!(prot_txt.starts_with(&format!(">{}\n", hdr)));
        let cod_seq_line = cod_txt.lines().nth(1).unwrap();
        assert_eq!(cod_seq_line.len(), true_prot.len() * 3);
        assert_eq!(translate_cds_ascii(cod_seq_line.as_bytes()), true_prot);

        // Verify GFF3 hierarchy: header + gene + mRNA + 2*(exon + CDS) = 7 lines
        let gff_lines: Vec<&str> = gff_txt.lines().collect();
        assert_eq!(gff_lines.len(), 7);
        assert_eq!(gff_lines[0], "##gff-version 3");
        assert!(gff_lines[1].contains("\tMetaEuk\tgene\t"));
        assert!(gff_lines[2].contains("\tMetaEuk\tmRNA\t"));
        assert!(gff_lines[3].contains("\tMetaEuk\texon\t"));
        assert!(gff_lines[4].contains("\tMetaEuk\tCDS\t"));
        assert!(gff_lines[5].contains("\tMetaEuk\texon\t"));
        assert!(gff_lines[6].contains("\tMetaEuk\tCDS\t"));

        // Verify 6-column headersMap TSV
        let tsv_cols: Vec<&str> = tsv_txt.trim().split('\t').collect();
        assert_eq!(tsv_cols.len(), 6);
        assert_eq!(tsv_cols[0], "7");
        assert_eq!(tsv_cols[4], "1");
        assert_eq!(tsv_cols[5], hdr);

        let _ = std::fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn test_single_exon_no_spurious_intron() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[], &[], false);
        let cfg = PredictConfig::default();

        // Ab initio must keep an intronless eukaryotic gene as a single exon
        let model = CodingModel::universal(0.52);
        let ab = predict_contig_abinitio("ctg_single", 0, &contig, &model, &cfg);
        assert_eq!(ab.len(), 1);
        assert_eq!(ab[0].exons.len(), 1);
        assert_eq!(ab[0].protein_seq, true_prot);

        // Homology mode likewise calls a single exon
        let idx = ProteinIndex::from_records(&[FastaRecord {
            id: "ref_single".to_string(),
            seq: true_prot.clone(),
        }]);
        let hom = predict_contig_homology("ctg_single", 0, &contig, &idx, &cfg);
        assert_eq!(hom.len(), 1);
        assert_eq!(hom[0].exons.len(), 1);
        assert_eq!(hom[0].protein_seq, true_prot);
    }

    #[test]
    fn test_diverged_homolog_splicing_murphy11() {
        // Introduce ~20% conservative substitutions (L<->I/V, K<->R, D<->E, S<->T) in the reference
        // protein to verify Murphy-11 spaced seeds recover diverged multi-exon eukaryotic homologs.
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[121], &[78], false);
        let mut diverged = true_prot.clone();
        for (i, aa) in diverged.iter_mut().enumerate() {
            if i % 5 == 2 {
                *aa = match *aa {
                    b'L' => b'I',
                    b'I' => b'V',
                    b'V' => b'L',
                    b'K' => b'R',
                    b'D' => b'E',
                    b'E' => b'D',
                    b'S' => b'T',
                    b'F' => b'Y',
                    other => other,
                };
            }
        }
        let idx = ProteinIndex::from_records(&[FastaRecord {
            id: "diverged_ref".to_string(),
            seq: diverged,
        }]);
        let cfg = PredictConfig::default();
        let hom = predict_contig_homology("ctg_div", 0, &contig, &idx, &cfg);
        assert_eq!(hom.len(), 1);
        assert_eq!(hom[0].exons.len(), 2);
        assert_eq!(hom[0].n_gt_ag, 1);
        assert_eq!(hom[0].protein_seq, true_prot);
    }

    #[test]
    fn test_min_length_and_tcov_filtering() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[120], &[75], false);

        // min_length = 100 aa must filter out this 80 aa gene in both modes
        let strict_len = PredictConfig {
            min_length_aa: 100,
            ..Default::default()
        };
        let model = CodingModel::universal(0.52);
        assert!(predict_contig_abinitio("ctg_f", 0, &contig, &model, &strict_len).is_empty());

        let idx = ProteinIndex::from_records(&[FastaRecord {
            id: "ref_long".to_string(),
            seq: [true_prot.as_slice(), true_prot.as_slice()].concat(), // 160 aa target -> 50% tcov
        }]);
        let strict_tcov = PredictConfig {
            metaeuk_tcov: 0.75,
            ..Default::default()
        };
        assert!(
            predict_contig_homology("ctg_f", 0, &contig, &idx, &strict_tcov).is_empty(),
            "50% tcov hit must be filtered when --metaeuk-tcov 0.75"
        );
    }

    #[test]
    fn test_splice_pwm_discrimination() {
        use crate::seq::encode_dna;
        use crate::splice::{score_acceptor, score_donor};

        // Strong canonical fungal donor MAG|GTRAGT vs weak random GT
        let strong_d = encode_dna(b"AAAGTAAGTCCC");
        let weak_d = encode_dna(b"TTTGTCCCCCCC");
        let sd = score_donor(&strong_d, 3, true).unwrap();
        let wd = score_donor(&weak_d, 3, true).unwrap();
        assert!(sd > wd + 3.0, "strong donor {} should clearly exceed weak {}", sd, wd);

        // Strong acceptor with branch point CTAAC + poly-Y tract + CAG|G vs purine-rich GAG|T
        let strong_a = encode_dna(b"AAACCTAACTTTTCTCTTTCCAGGAAA");
        let weak_a = encode_dna(b"AAAAAAAAAAAAAAAAAAAAGAGTAAA");
        let sa = score_acceptor(&strong_a, 23).unwrap();
        let wa = score_acceptor(&weak_a, 23).unwrap();
        assert!(sa > wa + 3.0, "strong acceptor {} should clearly exceed weak {}", sa, wa);
    }

    #[test]
    fn test_redundant_reference_db_300_copies_preserves_recall() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[78, 162], &[80, 90], false);
        let alts = b"ARNDCQEGHILKMFPSTWYV";

        // Build a 300-copy redundant family (3% substitutions per copy, exceeding MAX_KEY_OCC).
        let mut records = Vec::with_capacity(300);
        for copy in 0..300usize {
            let mut seq = true_prot.clone();
            let p1 = (copy * 7 + 3) % seq.len();
            let p2 = (copy * 11 + 29) % seq.len();
            seq[p1] = alts[(copy + 5) % alts.len()];
            seq[p2] = alts[(copy + 13) % alts.len()];
            records.push(FastaRecord {
                id: format!("fam_copy_{:03}", copy),
                seq,
            });
        }

        let idx = ProteinIndex::from_records(&records);
        let cfg = PredictConfig::default();
        let genes = predict_contig_homology("ctg_redundant", 0, &contig, &idx, &cfg);
        assert_eq!(genes.len(), 1, "gene must still be predicted with 300 redundant DB homologs");
        assert_eq!(genes[0].exons.len(), 3);
        assert_eq!(genes[0].protein_seq, true_prot);
    }

    #[test]
    fn test_equal_scoring_duplicate_targets_deterministic() {
        let codons = sample_80_codons();
        let (contig, true_prot, _) = build_synthetic_gene(&codons, &[120], &[75], false);
        let cfg = PredictConfig::default();

        // Identical references under distinct IDs: lowest input index (ref0_A) must always win.
        let records = vec![
            FastaRecord { id: "ref0_A".to_string(), seq: true_prot.clone() },
            FastaRecord { id: "ref0_B".to_string(), seq: true_prot.clone() },
            FastaRecord { id: "ref0_C".to_string(), seq: true_prot.clone() },
        ];
        let idx = ProteinIndex::from_records(&records);

        for run_idx in 0..12 {
            let genes = predict_contig_homology("ctg_dup", 0, &contig, &idx, &cfg);
            assert_eq!(genes.len(), 1);
            assert_eq!(
                genes[0].target_id, "ref0_A",
                "run {} picked non-deterministic target {}",
                run_idx, genes[0].target_id
            );
        }
    }

    #[test]
    fn test_validate_io_paths_rejects_implicit_and_hardlink_aliases() {
        use crate::output::validate_io_paths;

        let dir = std::env::temp_dir().join(format!("metaeuk_alias_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let prefix = dir.join("sample");
        let implicit_gff = dir.join("sample.gff");
        std::fs::write(&implicit_gff, "sentinel_gff\n").unwrap();

        let paths = OutputPaths::resolve(&prefix, false);
        let err = validate_io_paths(&[implicit_gff.as_path()], &paths.as_paths()).unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert_eq!(std::fs::read_to_string(&implicit_gff).unwrap(), "sentinel_gff\n");

        #[cfg(unix)]
        {
            let hard = dir.join("hard_in.fa");
            std::fs::hard_link(&implicit_gff, &hard).unwrap();
            let err2 = validate_io_paths(&[hard.as_path()], &paths.as_paths()).unwrap_err();
            assert_eq!(err2.kind(), std::io::ErrorKind::InvalidInput);
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn test_gzip_reader_preserves_magic_on_fifo_pipe() {
        use crate::fasta::read_fasta;
        use std::io::Write;
        use std::process::Command;

        const GZ_FASTA: &[u8] = &[
            31, 139, 8, 0, 0, 0, 0, 0, 2, 3, 179, 75, 41, 205, 205, 173, 228, 114, 116, 118, 15,
            65, 198, 92, 0, 202, 16, 249, 4, 24, 0, 0, 0,
        ];

        let dir = std::env::temp_dir().join(format!("metaeuk_fifo_gz_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fifo = dir.join("in.fa.gz");
        assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());

        let fifo_w = fifo.clone();
        let writer = std::thread::spawn(move || {
            let mut f = std::fs::File::create(&fifo_w).unwrap();
            f.write_all(GZ_FASTA).unwrap();
        });

        let recs = read_fasta(&fifo, None, 1).unwrap();
        writer.join().unwrap();

        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].id, "dummy");
        assert_eq!(recs[0].seq, b"ACGTACGTACGTACGT");

        let _ = std::fs::remove_dir_all(&dir);
    }
}
