//! Zero-dependency pure-Rust AMR, point-mutation, virulence, and CAZyme (dbCAN) scanner.

pub mod align;
pub mod amr;
pub mod blosum;
pub mod builtin_amr;
pub mod cazy;
pub mod io;
pub mod zlib;

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use crate::align::{banded_gotoh_align, SearchWorkspace};
    use crate::amr::{run_amr, AmrConfig, AMR_TSV_HEADER};
    use crate::blosum::{blosum62_score, encode_aa, GAP_EXTEND, GAP_OPEN};
    use crate::builtin_amr::{
        BUILTIN_AMR_REFS, BUILTIN_POINT_REFS, RRNA_23S_POS2058_OFFSET, RRNA_23S_WINDOW,
    };
    use crate::cazy::{
        cazy_major_class, extract_cazy_families, run_cazy, CazyConfig, DBCAN_OVERVIEW_HEADER,
    };
    use crate::zlib::gzip_compress;

    static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

    fn temp_dir(tag: &str) -> PathBuf {
        let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "amr_scan_rs_test_{}_{}_{}",
            std::process::id(),
            id,
            tag
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn mutate_seq(seq: &str, muts: &[(usize, u8)]) -> String {
        let mut bytes = seq.as_bytes().to_vec();
        for &(pos1, aa) in muts {
            bytes[pos1 - 1] = aa;
        }
        String::from_utf8(bytes).unwrap()
    }

    fn introduce_substitutions(seq: &str, every_n: usize) -> String {
        let alts = b"ARNDCQEGHILKMFPSTWYV";
        let mut bytes = seq.as_bytes().to_vec();
        for i in (0..bytes.len()).step_by(every_n) {
            let cur = bytes[i];
            let repl = alts
                .iter()
                .copied()
                .find(|&b| b != cur)
                .unwrap_or(b'A');
            bytes[i] = repl;
        }
        String::from_utf8(bytes).unwrap()
    }

    #[test]
    fn test_banded_gotoh_traceback_score_exactness() {
        let ref_seq = BUILTIN_AMR_REFS[0].sequence; // blaTEM-1
        // Create a query with a 4-aa deletion and a 3-aa insertion + substitutions.
        let mut q = String::new();
        q.push_str(&ref_seq[..60]);
        q.push_str(&ref_seq[64..140]); // 4-aa deletion
        q.push_str("GSA"); // 3-aa insertion
        q.push_str(&ref_seq[140..]);
        let q = mutate_seq(&q, &[(20, b'V'), (100, b'K'), (200, b'D')]);

        let q_enc: Vec<u8> = q.bytes().map(encode_aa).collect();
        let t_enc: Vec<u8> = ref_seq.bytes().map(encode_aa).collect();
        let mut ws = SearchWorkspace::default();
        let aln = banded_gotoh_align(&q_enc, &t_enc, 0, 32, t_enc.len(), true, &mut ws)
            .expect("expected alignment");

        // Recompute exact BLOSUM62 + affine-gap score from traced pairs.
        let mut score = 0i32;
        let mut in_qgap = false;
        let mut in_tgap = false;
        let mut ident = 0usize;
        for &(qo, to) in &aln.aligned_pairs {
            match (qo, to) {
                (Some(qi), Some(ti)) => {
                    in_qgap = false;
                    in_tgap = false;
                    score += blosum62_score(q_enc[qi as usize], t_enc[ti as usize]);
                    if q_enc[qi as usize] == t_enc[ti as usize] {
                        ident += 1;
                    }
                }
                (None, Some(_)) => {
                    score -= if in_qgap { GAP_EXTEND } else { GAP_OPEN + GAP_EXTEND };
                    in_qgap = true;
                    in_tgap = false;
                }
                (Some(_), None) => {
                    score -= if in_tgap { GAP_EXTEND } else { GAP_OPEN + GAP_EXTEND };
                    in_tgap = true;
                    in_qgap = false;
                }
                (None, None) => panic!("invalid empty alignment column"),
            }
        }

        assert_eq!(score, aln.raw_score, "traced score must match DP raw_score");
        assert_eq!(ident, aln.n_ident);
        assert_eq!(aln.aligned_pairs.len(), aln.aln_len);
        assert!(aln.pident > 93.0 && aln.ref_cov > 98.0);
    }

    #[test]
    fn test_amr_exact_allele_and_92pct_homolog_detection() {
        let dir = temp_dir("amr_homolog");
        let tet_a = BUILTIN_AMR_REFS
            .iter()
            .find(|r| r.gene_symbol == "tet(A)")
            .unwrap();
        let bla_tem = BUILTIN_AMR_REFS
            .iter()
            .find(|r| r.gene_symbol == "blaTEM-1")
            .unwrap();
        let bla_ndm = BUILTIN_AMR_REFS
            .iter()
            .find(|r| r.gene_symbol == "blaNDM-1")
            .unwrap();

        // 1) Exact tet(A) -> EXACTP
        // 2) Exact blaTEM-1 -> ALLELEP
        // 3) ~92% identity blaNDM-1 (1 substitution every 13 aa -> 92.2% id) -> BLASTP
        // 4) ~83% identity blaNDM-1 (1 substitution every 6 aa -> 83.3% id) -> rejected at ident_min=0.90
        // 5) 60% N-terminal fragment of tet(A) -> PARTIALP
        let ndm_92 = introduce_substitutions(bla_ndm.sequence, 13);
        let ndm_83 = introduce_substitutions(bla_ndm.sequence, 6);
        let tet_frag = &tet_a.sequence[..(tet_a.sequence.len() * 60 / 100)];

        let faa = dir.join("queries.faa");
        fs::write(
            &faa,
            format!(
                ">ctg1_1 exact tetA\n{}\n>ctg1_2 exact blaTEM1\n{}\n>ctg1_3 92pct blaNDM1\n{}\n>ctg1_4 83pct blaNDM1\n{}\n>ctg1_5 partial tetA\n{}\n",
                tet_a.sequence, bla_tem.sequence, ndm_92, ndm_83, tet_frag
            ),
        )
        .unwrap();

        let gff = dir.join("annot.gff3");
        fs::write(
            &gff,
            "##gff-version 3\n\
ctg1\tProdigal\tCDS\t100\t1299\t.\t+\t0\tID=ctg1_1;locus_tag=ctg1_1;product=tetracycline efflux protein\n\
ctg1\tProdigal\tCDS\t2000\t2860\t.\t-\t0\tID=ctg1_2;locus_tag=ctg1_2;product=class A beta-lactamase\n\
ctg1\tProdigal\tCDS\t3000\t3812\t.\t+\t0\tID=ctg1_3;locus_tag=ctg1_3;product=metallo-beta-lactamase\n\
ctg1\tProdigal\tCDS\t4000\t4812\t.\t+\t0\tID=ctg1_4;locus_tag=ctg1_4;product=hypothetical protein\n\
ctg1\tProdigal\tCDS\t5000\t5720\t.\t+\t0\tID=ctg1_5;locus_tag=ctg1_5;product=tetracycline efflux protein fragment\n",
        )
        .unwrap();

        let out_tsv = dir.join("amr.tsv");
        let cfg = AmrConfig {
            protein_fasta: Some(faa),
            gff3: Some(gff),
            output: Some(out_tsv.clone()),
            ident_min: 0.90,
            coverage_min: 0.50,
            seq_only: true,
            threads: 2,
            ..Default::default()
        };

        let (hits, _summary) = run_amr(&cfg).unwrap();
        assert_eq!(hits.len(), 4, "expected 4 hits (83% homolog must be filtered out)");

        let h1 = hits.iter().find(|h| h.protein_id == "ctg1_1").unwrap();
        assert_eq!(h1.gene_symbol, "tet(A)");
        assert_eq!(h1.method, "EXACTP");
        assert_eq!(h1.class, "TETRACYCLINE");
        assert_eq!(h1.contig_id, "ctg1");
        assert_eq!(h1.start, "100");
        assert_eq!(h1.stop, "1299");
        assert_eq!(h1.strand, "+");

        let h2 = hits.iter().find(|h| h.protein_id == "ctg1_2").unwrap();
        assert_eq!(h2.gene_symbol, "blaTEM-1");
        assert_eq!(h2.method, "ALLELEP");
        assert_eq!(h2.class, "BETA-LACTAM");
        assert_eq!(h2.strand, "-");

        let h3 = hits.iter().find(|h| h.protein_id == "ctg1_3").unwrap();
        assert_eq!(h3.gene_symbol, "blaNDM-1");
        assert_eq!(h3.method, "BLASTP");
        assert_eq!(h3.class, "BETA-LACTAM");
        assert_eq!(h3.subclass, "CARBAPENEM");
        assert!(h3.pident_pct >= 90.0 && h3.pident_pct < 95.0);

        let h5 = hits.iter().find(|h| h.protein_id == "ctg1_5").unwrap();
        assert_eq!(h5.gene_symbol, "tet(A)");
        assert_eq!(h5.method, "PARTIALP");
        assert!(h5.ref_cov_pct >= 55.0 && h5.ref_cov_pct < 90.0);

        // Validate exact 22-column AMRFinderPlus 4.x TSV format.
        let content = fs::read_to_string(&out_tsv).unwrap();
        let lines: Vec<&str> = content.lines().collect();
        assert_eq!(lines[0], AMR_TSV_HEADER);
        assert_eq!(lines[0].split('\t').count(), 22);
        assert!(lines[0].starts_with("Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\t"));
        assert!(lines[0].ends_with("Closest reference accession\tClosest reference name\tHMM accession\tHMM description"));
        for row in &lines[1..] {
            assert_eq!(row.split('\t').count(), 22, "each AMR row must have 22 cols");
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_point_mutations_gyra_rpob_parc_rpsl_23s_and_zero_wt_fp() {
        let dir = temp_dir("amr_point");
        let gyra = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "gyrA").unwrap();
        let parc = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "parC").unwrap();
        let rpob = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "rpoB").unwrap();
        let rpsl = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "rpsL").unwrap();

        let gyra_mut = mutate_seq(gyra.sequence, &[(83, b'L'), (87, b'N')]);
        let parc_mut = mutate_seq(parc.sequence, &[(80, b'I')]);
        let rpob_mut = mutate_seq(rpob.sequence, &[(531, b'L'), (526, b'Y')]);
        let rpsl_mut = mutate_seq(rpsl.sequence, &[(43, b'R')]);

        let faa = dir.join("point.faa");
        fs::write(
            &faa,
            format!(
                ">wt_gyrA\n{}\n>mut_gyrA\n{}\n>wt_parC\n{}\n>mut_parC\n{}\n>wt_rpoB\n{}\n>mut_rpoB\n{}\n>wt_rpsL\n{}\n>mut_rpsL\n{}\n",
                gyra.sequence, gyra_mut, parc.sequence, parc_mut, rpob.sequence, rpob_mut, rpsl.sequence, rpsl_mut
            ),
        )
        .unwrap();

        // Nucleotide 23S rRNA: wild-type + A2058G mutant on forward strand + A2058G on reverse strand.
        let mut mut_23s = RRNA_23S_WINDOW.to_vec();
        mut_23s[RRNA_23S_POS2058_OFFSET] = b'G';
        let rc_mut_23s: Vec<u8> = mut_23s
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect();

        let fna = dir.join("contigs.fna");
        fs::write(
            &fna,
            format!(
                ">ctg_23s_wt\nAAAAAAAAAA{}TTTTTTTTTT\n>ctg_23s_fwd_mut\nCCCCCCCCCC{}GGGGGGGGGG\n>ctg_23s_rev_mut\nTTTTTTTTTT{}AAAAAAAAAA\n",
                std::str::from_utf8(RRNA_23S_WINDOW).unwrap(),
                std::str::from_utf8(&mut_23s).unwrap(),
                std::str::from_utf8(&rc_mut_23s).unwrap(),
            ),
        )
        .unwrap();

        // Without --organism, point mutations must NOT be reported.
        let (no_org_hits, _) = run_amr(&AmrConfig {
            protein_fasta: Some(faa.clone()),
            nucleotide_fasta: Some(fna.clone()),
            output: Some(dir.join("point_no_org.tsv")),
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert!(no_org_hits.is_empty(), "without --organism, no point mutations may be called");

        // With an unrelated --organism, E. coli point mutations must NOT be reported.
        let (other_org_hits, _) = run_amr(&AmrConfig {
            protein_fasta: Some(faa.clone()),
            nucleotide_fasta: Some(fna.clone()),
            organism: Some("Staphylococcus_aureus".to_string()),
            output: Some(dir.join("point_other_org.tsv")),
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert!(other_org_hits.is_empty(), "non-Escherichia organism must not trigger built-in E. coli point rules");

        let out_tsv = dir.join("point_amr.tsv");
        let cfg = AmrConfig {
            protein_fasta: Some(faa),
            nucleotide_fasta: Some(fna),
            organism: Some("Escherichia".to_string()),
            output: Some(out_tsv),
            threads: 2,
            ..Default::default()
        };

        let (hits, _) = run_amr(&cfg).unwrap();

        // Zero false positives on any wild-type protein or wild-type 23S contig!
        assert!(
            !hits.iter().any(|h| h.protein_id.starts_with("wt_") || h.contig_id == "ctg_23s_wt"),
            "wild-type gyrA/parC/rpoB/rpsL/23S must produce 0 false positives, got: {:?}",
            hits
        );

        let syms: Vec<(&str, &str)> = hits
            .iter()
            .map(|h| (h.gene_symbol.as_str(), h.method.as_str()))
            .collect();
        assert!(syms.contains(&("gyrA_S83L", "POINTP")));
        assert!(syms.contains(&("gyrA_D87N", "POINTP")));
        assert!(syms.contains(&("parC_S80I", "POINTP")));
        assert!(syms.contains(&("rpoB_S531L", "POINTP")));
        assert!(syms.contains(&("rpoB_H526Y", "POINTP")));
        assert!(syms.contains(&("rpsL_K43R", "POINTP")));

        let r23_fwd = hits
            .iter()
            .find(|h| h.contig_id == "ctg_23s_fwd_mut" && h.gene_symbol == "23S_A2058G")
            .expect("expected forward 23S_A2058G");
        assert_eq!(r23_fwd.strand, "+");
        assert_eq!(r23_fwd.method, "POINTN");
        assert_eq!(r23_fwd.class, "MACROLIDE");

        let r23_rev = hits
            .iter()
            .find(|h| h.contig_id == "ctg_23s_rev_mut" && h.gene_symbol == "23S_A2058G")
            .expect("expected reverse-strand 23S_A2058G");
        assert_eq!(r23_rev.strand, "-");
        assert_eq!(r23_rev.method, "POINTN");

        assert_eq!(hits.len(), 8);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_cazy_six_classes_overview_schema_and_mag_rollup() {
        let dir = temp_dir("cazy_full");

        // Verify CAZy family parser covers all 6 classes + subfamilies and rejects non-CAZy tokens.
        let fams = extract_cazy_families("ACC123|GH13_20|GT2|PL7_5|CE4|AA2|CBM50|NOTGH99");
        assert_eq!(fams, vec!["AA2", "CBM50", "CE4", "GH13_20", "GT2", "PL7_5"]);
        for f in &fams {
            assert!(cazy_major_class(f).is_some());
        }

        // Build synthetic CAZy DB + Bakta TSV + HMMER domtblout + Bins TSV covering all 6 classes.
        let ref_gh19 = "MKKLLVAVSLAGFAAPVLAADGKTWYVGTNGVSVQLGTSPQGHILVDGTTGKGAQVVAANIRAMGFKLSDVKYILSTHSHEDHAGGISAMQKLTGATVLAGAANVDTLRTGVSPKSDPQFGSLSNFPGSAKVRAVADGELVKLGPLAVKAHATPGHTEGGITWTWQSCEQGKCKDVVFADSLTAVSADSYRFSDHPEVVASLRGSFEAVEKLSCDIAIAAHPEVNDMWTRQQRAAKEGNSAYVDNGACRAIAAAGRKRLETRLASEKR";
        let cazy_db = dir.join("cazy_db.faa");
        fs::write(&cazy_db, format!(">CAZ001|GH19 chitinase\n{}\n", ref_gh19)).unwrap();

        let non_gh19_seq = "MSEVQRPFWNYHCDIKLMSTVAGQERDFWKYHNPCSATIVLMQERPFWNYHCDIKLMST";
        let prot = dir.join("prots.faa");
        fs::write(
            &prot,
            format!(
                ">g1 Glycoside hydrolase family 19 protein\n{}\n\
>g2 Cellulose synthase catalytic subunit\n{}\n\
>g3 Alginate lyase\n{}\n\
>g4 Chitooligosaccharide deacetylase\n{}\n\
>g5 Catalase-peroxidase\n{}\n\
>g6 LysM domain-containing protein\n{}\n\
>g7 Adenylosuccinate lyase\n{}\n",
                ref_gh19,
                non_gh19_seq,
                non_gh19_seq,
                non_gh19_seq,
                non_gh19_seq,
                non_gh19_seq,
                non_gh19_seq,
            ),
        )
        .unwrap();

        let bakta = dir.join("bakta.tsv");
        fs::write(
            &bakta,
            "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n\
ctgA\tcds\t1\t800\t+\tg1\tchiA\tGlycoside hydrolase family 19 protein\tPFAM:PF00182.22\n\
ctgA\tcds\t900\t1500\t+\tg2\tbcsA\tCellulose synthase catalytic subunit\tPFAM:PF00535.29\n\
ctgA\tcds\t1600\t2200\t+\tg3\talyA\tAlginate lyase\tPFAM:PF05426.15\n\
ctgB\tcds\t100\t700\t-\tg4\t\tChitooligosaccharide deacetylase\tPFAM:PF01522.24\n\
ctgB\tcds\t800\t1500\t+\tg5\tkatG\tCatalase-peroxidase\tPFAM:PF00141.26\n\
ctgB\tcds\t1600\t2100\t+\tg6\t\tLysM domain-containing protein\tPFAM:PF01476.23\n\
ctgB\tcds\t2200\t3000\t+\tg7\tpurB\tAdenylosuccinate lyase\tSO:0001217\n",
        )
        .unwrap();

        let bins = dir.join("bins.tsv");
        fs::write(&bins, "ctgA\tbinette_001\nctgB\tbinette_002\n").unwrap();

        let overview = dir.join("overview.txt");
        let mag_out = dir.join("mag_cazy.tsv");

        let cfg = CazyConfig {
            protein_fasta: Some(prot),
            bakta_tsv: Some(bakta),
            cazy_db: Some(cazy_db),
            bins_tsv: Some(bins),
            output: Some(overview.clone()),
            mag_summary: Some(mag_out.clone()),
            threads: 2,
            ..Default::default()
        };

        let (rows, summary) = run_cazy(&cfg).unwrap();

        // Non-CAZyme Adenylosuccinate lyase (g7) MUST NOT be reported!
        assert!(!rows.iter().any(|r| r.gene_id == "g7"));
        assert_eq!(rows.len(), 6);

        // g1 has Bakta annotation (1 combined annotation track) + DIAMOND (cazy_db -> GH19) = 2 tools.
        let r1 = rows.iter().find(|r| r.gene_id == "g1").unwrap();
        assert_eq!(r1.n_tools, 2);
        assert_eq!(r1.hmmer, "-");
        assert_eq!(r1.dbcan_sub, "GH19");
        assert_eq!(r1.diamond, "GH19");

        // Annotation-only genes (g2..g6) carry Pfam + product from the same Bakta row -> counted once (n_tools=1).
        for gid in ["g2", "g3", "g4", "g5", "g6"] {
            let r = rows.iter().find(|row| row.gene_id == gid).unwrap();
            assert_eq!(r.n_tools, 1, "{} must have n_tools=1 without external HMMER/DIAMOND", gid);
            assert_eq!(r.hmmer, "-");
        }
        assert_eq!(summary.n_high_conf_ge2, 1);

        // All 6 CAZyme classes present!
        for cls in ["GH", "GT", "PL", "CE", "AA", "CBM"] {
            assert_eq!(summary.by_class.get(cls).copied().unwrap_or(0), 1, "missing class {}", cls);
        }

        // Exact 6-column dbCAN overview.txt schema.
        let ov_txt = fs::read_to_string(&overview).unwrap();
        let lines: Vec<&str> = ov_txt.lines().collect();
        assert_eq!(lines[0], DBCAN_OVERVIEW_HEADER);
        assert_eq!(lines[0].split('\t').count(), 6);
        for row in &lines[1..] {
            assert_eq!(row.split('\t').count(), 6);
        }

        // MAG rollup verified.
        assert_eq!(summary.by_mag["binette_001"].total_cazymes, 3);
        assert_eq!(summary.by_mag["binette_002"].total_cazymes, 3);
        assert!(mag_out.exists());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_gzip_io_and_thread_determinism() {
        let dir = temp_dir("gzip_det");
        let van_a = BUILTIN_AMR_REFS.iter().find(|r| r.gene_symbol == "vanA").unwrap();
        let gyra = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "gyrA").unwrap();
        let gyra_s83l = mutate_seq(gyra.sequence, &[(83, b'L')]);

        let raw_faa = format!(">p1 vanA\n{}\n>p2 gyrA_mut\n{}\n", van_a.sequence, gyra_s83l);
        let plain_faa = dir.join("in.faa");
        let gz_faa = dir.join("in.faa.gz");
        fs::write(&plain_faa, &raw_faa).unwrap();
        fs::write(&gz_faa, gzip_compress(raw_faa.as_bytes()).unwrap()).unwrap();

        let out_plain_t1 = dir.join("plain_t1.tsv");
        let out_gz_t2 = dir.join("gz_t2.tsv");

        run_amr(&AmrConfig {
            protein_fasta: Some(plain_faa),
            organism: Some("Escherichia".to_string()),
            output: Some(out_plain_t1.clone()),
            threads: 1,
            ..Default::default()
        })
        .unwrap();

        run_amr(&AmrConfig {
            protein_fasta: Some(gz_faa),
            organism: Some("Escherichia".to_string()),
            output: Some(out_gz_t2.clone()),
            threads: 2,
            ..Default::default()
        })
        .unwrap();

        let s1 = fs::read_to_string(&out_plain_t1).unwrap();
        let s2 = fs::read_to_string(&out_gz_t2).unwrap();
        assert_eq!(s1, s2, "gzip + 2-thread output must match plain + 1-thread output byte-for-byte");
        assert_eq!(s1.lines().count(), 3); // header + vanA + gyrA_S83L

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_external_db_and_custom_mutations_tsv() {
        let dir = temp_dir("ext_db_mut");
        let seq_wt = "MKKLLVAVSLAGFAAPVLAADGKTWYVGTNGVSVQLGTSPQGHILVDGTTGKGAQVVAANIRAMGFKLSDVKYILSTHSHEDHAGGISAMQKLTGATVLAGAANVDTLRTGVSPKSDPQFGSLSNFPGSAKVRAVADGELVKLGPLAVKAHATPGHTEGGITWTWQSCEQGKCKDVVFADSLTAVSADSYRFSDHPEVVASLRGSFEAVEKLSCDIAIAAHPEVNDMWTRQQRAAKEGNSAYVDNGACRAIAAAGRKRLETRLASEKR";
        let seq_mut = mutate_seq(seq_wt, &[(50, b'Y')]); // T50Y

        let db_fa = dir.join("custom_amr.faa");
        fs::write(
            &db_fa,
            format!(
                ">EXT_001.1|1|1|blaCUSTOM-1|blaCUSTOM|hydrolase|2|CARBAPENEM|BETA-LACTAM|custom_carbapenemase\n{}\n\
>EXT_MUT.1|1|1|folP|folP|mutation|2|||dihydropteroate_synthase_FolP\n{}\n",
                BUILTIN_AMR_REFS[2].sequence, seq_wt
            ),
        )
        .unwrap();

        let mut_tsv = dir.join("custom_muts.tsv");
        fs::write(
            &mut_tsv,
            "EXT_MUT.1\t50\tT\tY\tSULFONAMIDE\tSULFONAMIDE\tsulfonamide resistant FolP\n",
        )
        .unwrap();

        let q_fa = dir.join("q.faa");
        fs::write(
            &q_fa,
            format!(
                ">q_carb\n{}\n>q_folp_wt\n{}\n>q_folp_mut\n{}\n",
                BUILTIN_AMR_REFS[2].sequence, seq_wt, seq_mut
            ),
        )
        .unwrap();

        let out_tsv = dir.join("out.tsv");
        let (hits, _) = run_amr(&AmrConfig {
            protein_fasta: Some(q_fa),
            db_fasta: Some(db_fa),
            mutations_tsv: Some(mut_tsv),
            output: Some(out_tsv),
            include_builtin: false,
            threads: 2,
            ..Default::default()
        })
        .unwrap();

        assert_eq!(hits.len(), 2);
        assert!(hits.iter().any(|h| h.protein_id == "q_carb" && h.gene_symbol == "blaCUSTOM-1" && h.method == "ALLELEP"));
        assert!(hits.iter().any(|h| h.protein_id == "q_folp_mut" && h.gene_symbol == "EXT_MUT.1_T50Y" && h.method == "POINTP"));
        assert!(!hits.iter().any(|h| h.protein_id == "q_folp_wt"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_hmmer_domtblout_and_substrate_map_and_min_tools() {
        let dir = temp_dir("hmmer_sub");
        let domtbl = dir.join("hmmer.domtblout");
        // Minimal valid HMMER3 domtblout line (19+ space-separated fields)
        fs::write(
            &domtbl,
            "# target name accession tlen query name accession qlen E-value score bias # of c-Evalue i-Evalue score bias hmm_from hmm_to ali_from ali_to env_from env_to acc\n\
PL7.hmm - 200 gene_pl7 - 300 1e-40 140.0 0.1 1 1 1e-42 1e-40 139.5 0.1 5 195 10 205 8 210 0.95\n\
GH16.hmm - 250 gene_gh16_only - 350 1e-35 120.0 0.1 1 1 1e-37 1e-35 119.5 0.1 10 240 15 245 10 250 0.94\n",
        )
        .unwrap();

        let bakta = dir.join("bakta.tsv");
        fs::write(
            &bakta,
            "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n\
ctg1\tcds\t1\t900\t+\tgene_pl7\talyA\tAlginate lyase\tSO:0001217\n\
ctg1\tcds\t1000\t2000\t+\tgene_gh16_only\t\thypothetical protein\tSO:0001217\n",
        )
        .unwrap();

        let sub_map = dir.join("fam-substrate-mapping.tsv");
        fs::write(
            &sub_map,
            "Substrate_high_level\tSubstrate_curated\tFamily\tName\tEC_Number\n\
alginate\talginate\tPL7\talginate lyase\t4.2.2.3\n\
agarose\tagarose\tGH16\tbeta-agarase\t3.2.1.81\n",
        )
        .unwrap();

        let out = dir.join("overview.txt");
        let (rows, summary) = run_cazy(&CazyConfig {
            bakta_tsv: Some(bakta),
            hmmer_domtblout: Some(domtbl),
            substrate_map: Some(sub_map),
            output: Some(out),
            min_tools: 2,
            threads: 2,
            ..Default::default()
        })
        .unwrap();

        assert_eq!(rows.len(), 1, "min_tools=2 must retain only gene_pl7");
        assert_eq!(rows[0].gene_id, "gene_pl7");
        assert_eq!(rows[0].hmmer, "PL7(10-205)");
        assert_eq!(rows[0].dbcan_sub, "PL7");
        assert_eq!(rows[0].n_tools, 2);
        assert_eq!(summary.by_substrate.get("alginate").copied().unwrap_or(0), 1);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_wildtype_gyra_rpob_with_bakta_annotations_zero_fp() {
        let dir = temp_dir("wt_bakta");
        let gyra = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "gyrA").unwrap();
        let rpob = BUILTIN_POINT_REFS.iter().find(|p| p.gene_symbol == "rpoB").unwrap();

        let faa = dir.join("wt.faa");
        fs::write(&faa, format!(">wt1\n{}\n>wt2\n{}\n", gyra.sequence, rpob.sequence)).unwrap();

        let bakta = dir.join("wt.tsv");
        fs::write(
            &bakta,
            "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n\
ctg1\tcds\t1\t2634\t+\twt1\tgyrA\tDNA gyrase subunit A\tSO:0001217\n\
ctg1\tcds\t3000\t7026\t+\twt2\trpoB\tDNA-directed RNA polymerase subunit beta\tSO:0001217\n",
        )
        .unwrap();

        let out = dir.join("wt_amr.tsv");
        let (hits, _) = run_amr(&AmrConfig {
            protein_fasta: Some(faa),
            bakta_tsv: Some(bakta),
            output: Some(out),
            threads: 2,
            ..Default::default()
        })
        .unwrap();

        assert!(hits.is_empty(), "wild-type gyrA/rpoB with Bakta annotations must have 0 hits, got: {:?}", hits);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_dense_allele_family_300_variants_retains_exact_and_homolog_hits() {
        let dir = temp_dir("dense_alleles");
        let tem1 = BUILTIN_AMR_REFS
            .iter()
            .find(|r| r.gene_symbol == "blaTEM-1")
            .unwrap()
            .sequence;
        let alts = b"ARNDCQEGHILKMFPSTWYV";

        // Build DB with exact TEM-1 plus 300 2-substitution TEM variants (> 128 seed postings).
        let mut db_text = format!(
            ">WP_TEM1.1|1|1|blaTEM-1|blaTEM|hydrolase|2|BETA-LACTAM|BETA-LACTAM|class_A_beta-lactamase_TEM-1\n{}\n",
            tem1
        );
        for v in 0..300usize {
            let mut b = tem1.as_bytes().to_vec();
            let p1 = (v * 7 + 5) % b.len();
            let p2 = (v * 13 + 41) % b.len();
            b[p1] = alts[(v + 3) % alts.len()];
            b[p2] = alts[(v + 11) % alts.len()];
            let var_seq = String::from_utf8(b).unwrap();
            db_text.push_str(&format!(
                ">WP_TEMV{}.1|1|1|blaTEM-{}|blaTEM|hydrolase|2|BETA-LACTAM|BETA-LACTAM|class_A_beta-lactamase_TEM\n{}\n",
                v + 2,
                v + 2,
                var_seq
            ));
        }

        let db_fa = dir.join("tem300.faa");
        fs::write(&db_fa, db_text).unwrap();

        let tem_homolog = introduce_substitutions(tem1, 25); // ~96% identity non-exact homolog
        let q_fa = dir.join("q.faa");
        fs::write(
            &q_fa,
            format!(">q_exact\n{}\n>q_homolog\n{}\n", tem1, tem_homolog),
        )
        .unwrap();

        let (hits, _) = run_amr(&AmrConfig {
            protein_fasta: Some(q_fa),
            db_fasta: Some(db_fa),
            output: Some(dir.join("out.tsv")),
            include_builtin: false,
            threads: 2,
            ..Default::default()
        })
        .unwrap();

        let exact = hits.iter().find(|h| h.protein_id == "q_exact").expect("exact TEM-1 must be found in 300-allele DB");
        assert_eq!(exact.gene_symbol, "blaTEM-1");
        assert_eq!(exact.method, "ALLELEP");
        assert!((exact.pident_pct - 100.0).abs() < 1e-6);

        let hom = hits.iter().find(|h| h.protein_id == "q_homolog").expect("96% homolog must be found in 300-allele DB");
        assert_eq!(hom.method, "BLASTP");
        assert!(hom.pident_pct >= 94.0);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_cazy_hmmsearch_domtblout_and_diamond_evalue_default() {
        let dir = temp_dir("cazy_hmmsearch");

        // hmmsearch layout: col0=gene, col2=seq_len, col3=HMM profile, col5=hmm_len.
        let search_dom = dir.join("search.domtblout");
        fs::write(
            &search_dom,
            "# target name accession tlen query name accession qlen E-value score bias # of c-Evalue i-Evalue score bias hmm_from hmm_to ali_from ali_to env_from env_to acc\n\
geneA - 320 GH5.hmm - 250 1e-45 150.0 0.1 1 1 1e-47 1e-45 149.5 0.1 1 245 12 260 10 265 0.96\n\
geneLowCov - 320 GH5.hmm - 250 1e-20 70.0 0.1 1 1 1e-22 1e-20 69.5 0.1 1 50 10 60 8 65 0.90\n\
# Program:         hmmsearch\n",
        )
        .unwrap();

        // DIAMOND TSV: one hit passing dbCAN default 1e-102, one weaker 1e-20 hit rejected at default.
        let diam_tsv = dir.join("diamond.tsv");
        fs::write(
            &diam_tsv,
            "geneA\tCAZ100|GH5\t85.0\t250\t30\t0\t1\t250\t1\t250\t1e-120\t420.0\n\
geneWeak\tCAZ101|GH10\t45.0\t180\t90\t1\t1\t180\t1\t180\t1e-20\t95.0\n",
        )
        .unwrap();

        let (rows, summary) = run_cazy(&CazyConfig {
            hmmer_domtblout: Some(search_dom),
            diamond_tsv: Some(diam_tsv),
            output: Some(dir.join("ov.txt")),
            threads: 1,
            ..Default::default()
        })
        .unwrap();

        assert_eq!(rows.len(), 1, "only geneA should pass hmmsearch cov>=0.35 and diamond e<=1e-102");
        assert_eq!(rows[0].gene_id, "geneA");
        assert_eq!(rows[0].hmmer, "GH5(12-260)");
        assert_eq!(rows[0].diamond, "GH5");
        assert_eq!(rows[0].n_tools, 2);
        assert_eq!(summary.n_high_conf_ge2, 1);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_domtblout_streams_invalid_rows_without_retaining_garbage() {
        use crate::io::load_hmmer_domtblout;

        let dir = temp_dir("domtbl_stream_invalid");
        let gz_path = dir.join("mostly_invalid.domtblout.gz");

        let mut raw = String::new();
        let bad_short = format!("!{}\n", "?".repeat(256));
        for _ in 0..8192 {
            raw.push_str(&bad_short);
        }
        // 20 non-numeric tokens must also be discarded during streaming validation.
        for _ in 0..1024 {
            raw.push_str("? ? ? ? ? ? ? ? ? ? ? ? ? ? ? ? ? ? ? ?\n");
        }
        raw.push_str(
            "GH5.hmm - 200 gene_valid - 300 1e-40 140.0 0.1 1 1 1e-42 1e-40 139.5 0.1 1 190 10 200 8 205 0.95\n",
        );

        let gz = gzip_compress(raw.as_bytes()).unwrap();
        fs::write(&gz_path, gz).unwrap();

        let hits = load_hmmer_domtblout(&gz_path, 1e-15, 0.35).unwrap();
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].query_id, "gene_valid");
        assert_eq!(hits[0].target_name, "GH5");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_path_aliasing_and_overlapping_outputs_rejected() {
        let dir = temp_dir("path_safety");
        let inp = dir.join("input.domtblout");
        fs::write(&inp, "sentinel_input_content\n").unwrap();

        // Direct input/output aliasing in cazy must fail and preserve input.
        let err = run_cazy(&CazyConfig {
            hmmer_domtblout: Some(inp.clone()),
            output: Some(inp.clone()),
            threads: 1,
            ..Default::default()
        })
        .unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert_eq!(fs::read_to_string(&inp).unwrap(), "sentinel_input_content\n");

        // Hard-link alias in amr must fail and preserve input.
        #[cfg(unix)]
        {
            let prot = dir.join("prot.faa");
            let hard = dir.join("prot_link.faa");
            fs::write(&prot, ">p1\nMKTAYIAKQRQISFVKSHFSRQ\n").unwrap();
            fs::hard_link(&prot, &hard).unwrap();
            let err = run_amr(&AmrConfig {
                protein_fasta: Some(prot.clone()),
                output: Some(hard.clone()),
                include_builtin: false,
                threads: 1,
                ..Default::default()
            })
            .unwrap_err();
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
            assert_eq!(
                fs::read_to_string(&prot).unwrap(),
                ">p1\nMKTAYIAKQRQISFVKSHFSRQ\n"
            );
        }

        // Overlapping -o and --mag-summary must fail before creating the file.
        let overlap = dir.join("overlap.tsv");
        let err = run_cazy(&CazyConfig {
            hmmer_domtblout: Some(inp.clone()),
            output: Some(overlap.clone()),
            mag_summary: Some(overlap.clone()),
            threads: 1,
            ..Default::default()
        })
        .unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert!(!overlap.exists());

        let _ = fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn test_gzip_magic_preserved_on_fifo_pipe() {
        use crate::io::read_fasta;
        use std::io::Write;
        use std::process::Command;

        let dir = temp_dir("fifo_gzip");
        let fifo = dir.join("in.faa.gz");
        let status = Command::new("mkfifo").arg(&fifo).status().unwrap();
        assert!(status.success());

        let payload = gzip_compress(b">pipe_seq\nMKTAYIAKQRQISFVKSHFSRQ\n").unwrap();
        let fifo_w = fifo.clone();
        let writer = std::thread::spawn(move || {
            let mut f = fs::File::create(&fifo_w).unwrap();
            f.write_all(&payload).unwrap();
        });

        let recs = read_fasta(&fifo, true).unwrap();
        writer.join().unwrap();

        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].id, "pipe_seq");
        assert_eq!(recs[0].seq, b"MKTAYIAKQRQISFVKSHFSRQ");

        let _ = fs::remove_dir_all(&dir);
    }
}
