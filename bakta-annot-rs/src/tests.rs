//! Unit tests for `bakta-annot-rs`.

use std::io::Cursor;

use crate::annotate::{parse_hmm_tblout, FeatureKind, LocusTagSpec, ProteinDb, ProteinSearchConfig};
use crate::crispr::{scan_crispr_contig, CrisprConfig};
use crate::fasta::{read_fasta, Contig};
use crate::genetic_code::{CodeMode, GeneticCode};
use crate::output::{write_faa, write_ffn, write_gbff, write_gff3, write_summary_txt, write_tsv};
use crate::pipeline::{annotate_contigs, AnnotateConfig};
use crate::rrna_motifs::{MotifBlock, BAC_23S_BLOCKS, BAC_23S_BLOCKS_LEN};
use crate::trna::TrnaScanner;

/// Helper to build a `Contig` from an uppercase/lowercase DNA string.
fn make_contig(id: &str, dna: &str) -> Contig {
    let fasta = format!(">{}\n{}\n", id, dna);
    read_fasta(Cursor::new(fasta.into_bytes()))
        .unwrap()
        .into_iter()
        .next()
        .unwrap()
}

/// Deterministic pseudo-random DNA generator (GC ~50%) with no long homopolymers.
fn pseudo_random_dna(len: usize, mut seed: u64) -> String {
    const BASES: [u8; 4] = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        out.push(BASES[((seed >> 33) & 3) as usize]);
    }
    String::from_utf8(out).unwrap()
}

/// Build a strong synthetic prokaryotic CDS with Shine-Dalgarno RBS and high coding potential,
/// using a deterministic non-repeating codon sequence parameterized by `variant`.
fn synthetic_cds_variant(codons: usize, code: GeneticCode, variant: usize) -> String {
    // Prokaryotic coding-biased codon pool (avoids all stops across codes 11/4/15/111).
    let pool: &[&str] = &[
        "GCT", "GCC", "GCG", "GAT", "GAC", "GAA", "GAG", "TTC", "GGT", "GGC", "ATC", "ATT",
        "AAA", "AAG", "CTG", "CTC", "CCG", "CCA", "CAG", "CGT", "CGC", "AGC", "ACC", "ACG",
        "GTG", "GTC", "TAC", "AAC",
    ];
    let mut state: u64 = (variant as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15);
    let mut s = String::from("AGGAGGTAAAAAAATG");
    for _ in 0..codons {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let idx = ((state >> 33) as usize) % pool.len();
        s.push_str(pool[idx]);
    }
    match code {
        GeneticCode::Code111 => s.push_str("TTA"),
        _ => s.push_str("TAA"),
    }
    s
}

fn synthetic_cds(codons: usize, code: GeneticCode) -> String {
    synthetic_cds_variant(codons, code, 0)
}

/// Real canonical bacterial tRNA-Gln(ctg) sequence (75 bp).
const TRNA_GLN_CTG: &str =
    "TGGGGTATGGTGTAATTGGCAACACGGATGATTCTGGTTCATTTGTTCTTGGTTCGAGTCCAGGTACCCCAGCCA";

/// Real canonical bacterial Type II tRNA-Leu(gag) sequence (84 bp, long variable arm).
const TRNA_LEU_GAG: &str =
    "GTCCGGGTGGCGAAATGGTAGACGCGCTAGCTTGAGGGGCTAGTCCTCTTACGAGGGTGAGGGTTCAAGTCCCTTTCCGGACAC";

/// Canonical bacterial 5S rRNA consensus (120 bp, Rfam RF00001).
const RRNA_5S: &str = "TGCCTGGCGGCCGTAGCGCGGTGGTCCCACCTGACCCCATGCCGAACTCAGAAGTGAAACGCCGTAGCGCCGATGGTAGTGTGGGGTCTCCCCATGCGAGAGTAGGGAACTGCCAGGCAT";

#[test]
fn test_crispr_synthetic_recovery_and_mismatch() {
    let dr = "GTTTTCCCCGCACATGCGGGGGTGATCCCATG"; // 32 bp direct repeat
    // 1-mismatch variant (position 15: T -> A)
    let dr_mut = "GTTTTCCCCGCACAAGCGGGGGTGATCCCATG";
    assert_eq!(dr.len(), 32);
    assert_eq!(dr_mut.len(), 32);

    let sp1 = "ACGTTGCATGCCAGTCGTAGCTAGCATGCTAGCA"; // 34 bp
    let sp2 = "TTAGGCCATGCAATCGGCTAGTAACCGTTGAACCGG"; // 36 bp
    let sp3 = "CCAATGGTACGTACGTTTAGGCTAGCATCGAACGT"; // 35 bp
    let sp4 = "GGAATTCCGGTTAAGCTTGCATGCCTGCAGGTCGAC"; // 36 bp

    let flank_l = pseudo_random_dna(300, 101);
    let flank_r = pseudo_random_dna(300, 202);
    let dna = format!(
        "{}{}{}{}{}{}{}{}{}{}{}",
        flank_l, dr, sp1, dr, sp2, dr_mut, sp3, dr, sp4, dr, flank_r
    );

    let contig = make_contig("crispr_contig", &dna);
    let arrays = scan_crispr_contig(&contig, &CrisprConfig::default());
    assert_eq!(arrays.len(), 1, "expected exactly 1 CRISPR array");
    let arr = &arrays[0];
    assert_eq!(arr.num_repeats, 5);
    assert_eq!(arr.num_spacers, 4);
    assert_eq!(arr.repeat_len, 32);
    assert_eq!(arr.repeat_consensus, dr);
    assert_eq!(arr.start, flank_l.len());
    assert!((arr.avg_spacer_len - 35.25).abs() < 0.01);

    // Ensure low-complexity microsatellite repeats are rejected.
    let tandem = format!("{}{}{}", flank_l, "AT".repeat(250), flank_r);
    let low_c = make_contig("microsat", &tandem);
    assert!(scan_crispr_contig(&low_c, &CrisprConfig::default()).is_empty());

    // Ensure identical spacers (tandem DNA/protein repeat) are rejected.
    let same_sp = format!(
        "{}{}{}{}{}{}{}{}{}{}{}",
        flank_l, dr, sp1, dr, sp1, dr, sp1, dr, sp1, dr, flank_r
    );
    let tandem_sp = make_contig("tandem_sp", &same_sp);
    assert!(scan_crispr_contig(&tandem_sp, &CrisprConfig::default()).is_empty());
}

#[test]
fn test_trna_type1_type2_and_revcomp() {
    let flank1 = pseudo_random_dna(200, 11);
    let flank2 = pseudo_random_dna(200, 22);
    let flank3 = pseudo_random_dna(200, 33);

    // Put Type I tRNA-Gln(ctg) on + strand and reverse-complement Type II tRNA-Leu(gag) on - strand.
    let rc_leu: String = TRNA_LEU_GAG
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect();

    let dna = format!("{}{}{}{}{}", flank1, TRNA_GLN_CTG, flank2, rc_leu, flank3);
    let contig = make_contig("trna_test", &dna);
    let rc = contig.revcomp();
    let scanner = TrnaScanner::new();
    let (trnas, _tmrnas) = scanner.scan_contig(&contig, &rc);

    assert_eq!(trnas.len(), 2, "expected 2 tRNAs, got {:?}", trnas);
    assert_eq!(trnas[0].amino_acid, "Gln");
    assert_eq!(trnas[0].anticodon, "ctg");
    assert_eq!(trnas[0].strand, 1);

    assert_eq!(trnas[1].amino_acid, "Leu");
    assert_eq!(trnas[1].anticodon, "gag");
    assert_eq!(trnas[1].strand, -1);

    // Verify 0 false positives on 50 kb of random DNA.
    let rand_c = make_contig("rand50k", &pseudo_random_dna(50_000, 9999));
    let rand_rc = rand_c.revcomp();
    let (fp_trnas, fp_tmrnas) = scanner.scan_contig(&rand_c, &rand_rc);
    assert!(fp_trnas.is_empty(), "unexpected false positive tRNAs: {:?}", fp_trnas);
    assert!(fp_tmrnas.is_empty(), "unexpected false positive tmRNAs: {:?}", fp_tmrnas);
}

#[test]
fn test_masking_precedence_rrna_trna_crispr_over_cds() {
    // Embed a 5S rRNA, a tRNA, and a CRISPR array directly inside or flanked by strong CDSs,
    // and assert that NO predicted CDS overlaps any rRNA, tRNA, or CRISPR locus.
    let cds1 = synthetic_cds(220, GeneticCode::Code11);
    let cds2 = synthetic_cds(240, GeneticCode::Code11);
    let cds3 = synthetic_cds(210, GeneticCode::Code11);

    // Construct an artificial ORF that tries to run right through the tRNA by removing stops in-frame:
    // keep the tRNA intact, flanked immediately by coding-like triplets, plus separate clean flanking CDSs.
    let dr = "GTTTTCCCCGCACATGCGGGGGTGATCCCATG";
    let crispr = format!(
        "{}{}{}{}{}{}{}",
        dr,
        "ACGTTGCATGCCAGTCGTAGCTAGCATGCTAGCA",
        dr,
        "TTAGGCCATGCAATCGGCTAGTAACCGTTGAACCGG",
        dr,
        "CCAATGGTACGTACGTTTAGGCTAGCATCGAACGT",
        dr
    );

    let sep = "TTTTTAAAAATTTTTAAAAA";
    let dna = format!(
        "{}{}{}{}{}{}{}{}{}{}{}{}{}",
        sep, cds1, sep, TRNA_GLN_CTG, sep, RRNA_5S, sep, cds2, sep, crispr, sep, cds3, sep
    );

    let contig = make_contig("mask_test", &dna);
    let mut cfg = AnnotateConfig::default();
    cfg.cds_cfg.use_em = false;
    cfg.threads = 1;
    cfg.locus_tag = "MASK_00001".to_string();

    let res = annotate_contigs(&[contig], &cfg, None, None);

    let structural: Vec<_> = res
        .features
        .iter()
        .filter(|f| {
            matches!(
                f.kind,
                FeatureKind::Rrna | FeatureKind::Trna | FeatureKind::Tmrna | FeatureKind::Crispr
            )
        })
        .collect();
    let cdss: Vec<_> = res
        .features
        .iter()
        .filter(|f| f.kind == FeatureKind::Cds)
        .collect();

    assert!(
        structural.iter().any(|f| f.kind == FeatureKind::Rrna),
        "5S rRNA must be detected"
    );
    assert!(
        structural.iter().any(|f| f.kind == FeatureKind::Trna),
        "tRNA must be detected"
    );
    assert!(
        structural.iter().any(|f| f.kind == FeatureKind::Crispr),
        "CRISPR array must be detected"
    );
    assert!(cdss.len() >= 3, "flanking CDSs must still be called (got {})", cdss.len());

    // Strict overlap precedence check: zero CDS overlap with any rRNA/tRNA/tmRNA/CRISPR.
    for cds in &cdss {
        for st in &structural {
            let overlaps = cds.start < st.end && st.start < cds.end;
            assert!(
                !overlaps,
                "CDS {} ({}..{}) must not overlap {:?} ({}..{})",
                cds.locus_tag, cds.start, cds.end, st.kind, st.start, st.end
            );
        }
    }
}

#[test]
fn test_protein_db_and_hmm_functional_transfer_and_formats() {
    let cds_a = synthetic_cds_variant(160, GeneticCode::Code11, 0);
    let cds_b = synthetic_cds_variant(140, GeneticCode::Code11, 1);
    let cds_c = synthetic_cds_variant(120, GeneticCode::Code11, 2);
    let dr = "GTTTTCCCCGCACATGCGGGGGTGATCCCATG";
    let crispr = format!(
        "{}ACGTTGCATGCCAGTCGTAGCTAGCATGCTAGCA{}TTAGGCCATGCAATCGGCTAGTAACCGTTGAACCGG{}CCAATGGTACGTACGTTTAGGCTAGCATCGAACGT{}",
        dr, dr, dr, dr
    );
    let sep = "TTTTTAAAAATTTTTAAAAA";
    let dna = format!(
        "{}{}{}{}{}{}{}{}{}{}{}",
        sep, cds_a, sep, TRNA_GLN_CTG, sep, cds_b, sep, crispr, sep, cds_c, sep
    );
    let contig = make_contig("fmt_contig", &dna);

    // First run without DB to get exact translated protein sequences of the 3 CDSs.
    let mut cfg = AnnotateConfig::default();
    cfg.cds_cfg.use_em = false;
    cfg.threads = 1;
    cfg.locus_tag = "TEST_00001".to_string();
    cfg.prefix = "test_out".to_string();

    let baseline = annotate_contigs(&[contig.clone()], &cfg, None, None);
    let cds_feats: Vec<_> = baseline
        .features
        .iter()
        .filter(|f| f.kind == FeatureKind::Cds)
        .collect();
    assert_eq!(cds_feats.len(), 3);

    let p0 = cds_feats[0].protein_seq.as_ref().unwrap();
    // Mutate ~10% of p1 residues to test Murphy-11 spaced-seed + BLOSUM62 near-exact transfer!
    let mut p1_mut_bytes = cds_feats[1].protein_seq.as_ref().unwrap().as_bytes().to_vec();
    for idx in (8..p1_mut_bytes.len()).step_by(12) {
        p1_mut_bytes[idx] = if p1_mut_bytes[idx] == b'A' { b'S' } else { b'A' };
    }
    let p1_mut = String::from_utf8(p1_mut_bytes).unwrap();

    // Build protein reference DB combining SwissProt format (exact) and Prokka `~~~` format (near-exact).
    let ref_faa = format!(
        ">sp|P0A8T7|RPOC_ECOLI DNA-directed RNA polymerase subunit beta' OS=Escherichia coli GN=rpoC EC=2.7.7.6 PE=1 SV=1\n{}\n\
         >PROKKA_REF 1.11.1.21~~~katG~~~Catalase-peroxidase~~~COG0376\n{}\n",
        p0, p1_mut
    );
    let db = ProteinDb::from_reader(Cursor::new(ref_faa.into_bytes())).unwrap();

    // Build HMMER tblout assigning PFAM + EC to the 3rd CDS (`cds_feats[2].locus_tag`).
    let hmm_tbl = format!(
        "# target name accession query name accession E-value score bias ...\n\
         {} - DUF1234 PF00440.29 1.2e-25 89.4 0.1 1.5e-25 89.1 0.1 1.0 1 0 0 1 1 1 1 TetR family transcriptional regulator (EC:1.2.3.4)\n",
        cds_feats[2].locus_tag
    );
    let hmm_map = parse_hmm_tblout(Cursor::new(hmm_tbl.into_bytes()), 1e-5).unwrap();

    let res = annotate_contigs(&[contig.clone()], &cfg, Some(&db), Some(&hmm_map));
    assert_eq!(res.summary.n_cds, 3);
    assert_eq!(res.summary.n_annotated, 3);
    assert_eq!(res.summary.n_hypothetical, 0);

    let ann_cds: Vec<_> = res
        .features
        .iter()
        .filter(|f| f.kind == FeatureKind::Cds)
        .collect();
    assert_eq!(ann_cds[0].gene.as_deref(), Some("rpoC"));
    assert!(ann_cds[0].product.contains("RNA polymerase"));
    assert!(ann_cds[0].ec_numbers.contains(&"2.7.7.6".to_string()));
    assert!(ann_cds[0].dbxrefs.contains(&"UniProtKB:P0A8T7".to_string()));

    assert_eq!(ann_cds[1].gene.as_deref(), Some("katG"));
    assert_eq!(ann_cds[1].product, "Catalase-peroxidase");
    assert!(ann_cds[1].ec_numbers.contains(&"1.11.1.21".to_string()));
    assert!(ann_cds[1].dbxrefs.contains(&"COG:COG0376".to_string()));

    assert!(ann_cds[2].product.contains("TetR family"));
    assert!(ann_cds[2].dbxrefs.contains(&"PFAM:PF00440.29".to_string()));
    assert!(ann_cds[2].ec_numbers.contains(&"1.2.3.4".to_string()));

    // Verify GFF3 formatting + optional ##FASTA.
    let mut gff_buf = Vec::new();
    write_gff3(&mut gff_buf, &[contig.clone()], &res.features, true).unwrap();
    let gff_s = String::from_utf8(gff_buf).unwrap();
    assert!(gff_s.starts_with("##gff-version 3\n"));
    assert!(gff_s.contains("##sequence-region fmt_contig 1 "));
    assert!(gff_s.contains("\tCDS\t"));
    assert!(gff_s.contains("\ttRNA\t"));
    assert!(gff_s.contains("\trepeat_region\t"));
    assert!(gff_s.contains("rpt_family=CRISPR"));
    assert!(gff_s.contains("##FASTA\n>fmt_contig\n"));

    // Verify Bakta 9-column TSV schema.
    let mut tsv_buf = Vec::new();
    write_tsv(&mut tsv_buf, &res.features).unwrap();
    let tsv_s = String::from_utf8(tsv_buf).unwrap();
    assert!(tsv_s.contains("#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n"));
    for line in tsv_s.lines().filter(|l| !l.starts_with('#')) {
        assert_eq!(line.split('\t').count(), 9, "TSV line must have 9 columns: {}", line);
    }

    // Verify GenBank .gbff formatting and strict <= 80 column wrapping!
    let mut gbff_buf = Vec::new();
    write_gbff(&mut gbff_buf, &[contig.clone()], &res.features).unwrap();
    let gbff_s = String::from_utf8(gbff_buf).unwrap();
    assert!(gbff_s.starts_with("LOCUS       fmt_contig"));
    assert!(gbff_s.contains("FEATURES             Location/Qualifiers"));
    assert!(gbff_s.contains("/gene=\"rpoC\""));
    assert!(gbff_s.contains("/EC_number=\"2.7.7.6\""));
    assert!(gbff_s.contains("/transl_table=11"));
    assert!(gbff_s.contains("/translation=\""));
    assert!(gbff_s.contains("ORIGIN\n"));
    assert!(gbff_s.ends_with("//\n"));
    for line in gbff_s.lines() {
        assert!(
            line.len() <= 80,
            "GenBank line exceeds 80 columns ({} chars): {}",
            line.len(),
            line
        );
    }

    // Verify .faa, .ffn, and .txt summary output.
    let mut faa_buf = Vec::new();
    write_faa(&mut faa_buf, &res.features, false).unwrap();
    let faa_s = String::from_utf8(faa_buf).unwrap();
    assert_eq!(faa_s.lines().filter(|l| l.starts_with('>')).count(), 3);

    let mut ffn_buf = Vec::new();
    write_ffn(&mut ffn_buf, &res.features).unwrap();
    let ffn_s = String::from_utf8(ffn_buf).unwrap();
    assert_eq!(ffn_s.lines().filter(|l| l.starts_with('>')).count(), 3);

    let mut txt_buf = Vec::new();
    write_summary_txt(&mut txt_buf, &res.summary).unwrap();
    let txt_s = String::from_utf8(txt_buf).unwrap();
    assert!(txt_s.contains("Length:"));
    assert!(txt_s.contains("N50:"));
    assert!(txt_s.contains("CDSs: 3"));
    assert!(txt_s.contains("annotated: 3"));
    assert!(txt_s.contains("hypotheticals: 0"));
}

#[test]
fn test_genetic_codes_11_4_15_111() {
    let pool: &[&str] = &[
        "GCT", "GCC", "GCG", "GAT", "GAC", "GAA", "GAG", "TTC", "GGT", "GGC", "ATC", "ATT",
        "AAA", "AAG", "CTG", "CTC", "CCG", "CCA", "CAG", "CGT", "CGC", "AGC", "ACC", "ACG",
        "GTG", "GTC", "TAC", "AAC",
    ];

    // Build an ORF with internal TGA (stop in 11/15/111, Trp 'W' in code 4).
    let mut dna_c4 = String::from("TTTTTAAAAATTTTTAGGAGGTAAAAAAATG");
    for i in 0..180 {
        if i == 60 || i == 120 {
            dna_c4.push_str("TGA");
        } else {
            dna_c4.push_str(pool[i % pool.len()]);
        }
    }
    dna_c4.push_str("TAATTTTTAAAAA");
    let c4 = make_contig("code4_test", &dna_c4);
    let mut cfg4 = AnnotateConfig::default();
    cfg4.code_mode = CodeMode::Fixed(GeneticCode::Code4);
    cfg4.cds_cfg.use_em = false;
    cfg4.threads = 1;
    let res4 = annotate_contigs(&[c4], &cfg4, None, None);
    let cds4: Vec<_> = res4.features.iter().filter(|f| f.kind == FeatureKind::Cds).collect();
    assert_eq!(cds4.len(), 1);
    assert_eq!(cds4[0].transl_table, Some(4));
    assert!(cds4[0].protein_seq.as_ref().unwrap().contains('W'));

    // Build an ORF with internal TAG (stop in 11/4/111, Gln 'Q' in code 15).
    let mut dna_c15 = String::from("TTTTTAAAAATTTTTAGGAGGTAAAAAAATG");
    for i in 0..180 {
        if i == 60 || i == 120 {
            dna_c15.push_str("TAG");
        } else {
            dna_c15.push_str(pool[i % pool.len()]);
        }
    }
    dna_c15.push_str("TAATTTTTAAAAA");
    let c15 = make_contig("code15_test", &dna_c15);
    let mut cfg15 = AnnotateConfig::default();
    cfg15.code_mode = CodeMode::Fixed(GeneticCode::Code15);
    cfg15.cds_cfg.use_em = false;
    cfg15.threads = 1;
    let res15 = annotate_contigs(&[c15], &cfg15, None, None);
    let cds15: Vec<_> = res15.features.iter().filter(|f| f.kind == FeatureKind::Cds).collect();
    assert_eq!(cds15.len(), 1);
    assert_eq!(cds15[0].transl_table, Some(15));
    assert!(cds15[0].protein_seq.as_ref().unwrap().contains('Q'));

    // Build an ORF terminated by TTA (Leu in code 11, stop in code 111).
    let dna_c111 = format!("TTTTTAAAAATTTTT{}TTTTTAAAAA", synthetic_cds(150, GeneticCode::Code111));
    let c111 = make_contig("code111_test", &dna_c111);
    let mut cfg111 = AnnotateConfig::default();
    cfg111.code_mode = CodeMode::Fixed(GeneticCode::Code111);
    cfg111.cds_cfg.use_em = false;
    cfg111.threads = 1;
    let res111 = annotate_contigs(&[c111], &cfg111, None, None);
    let cds111: Vec<_> = res111.features.iter().filter(|f| f.kind == FeatureKind::Cds).collect();
    assert_eq!(cds111.len(), 1);
    assert_eq!(cds111[0].transl_table, Some(111));
    assert_eq!(cds111[0].protein_seq.as_ref().unwrap().len(), 151);

    // Verify code 11 standard translation on the same pool.
    let dna_c11 = format!("TTTTTAAAAATTTTT{}TTTTTAAAAA", synthetic_cds(150, GeneticCode::Code11));
    let c11 = make_contig("code11_test", &dna_c11);
    let mut cfg11 = AnnotateConfig::default();
    cfg11.code_mode = CodeMode::Fixed(GeneticCode::Code11);
    cfg11.cds_cfg.use_em = false;
    cfg11.threads = 1;
    let res11 = annotate_contigs(&[c11], &cfg11, None, None);
    let cds11: Vec<_> = res11.features.iter().filter(|f| f.kind == FeatureKind::Cds).collect();
    assert_eq!(cds11.len(), 1);
    assert_eq!(cds11[0].transl_table, Some(11));
}

#[test]
fn test_locus_tag_spec_formatting() {
    let s1 = LocusTagSpec::parse("MAG_00001", 50);
    assert_eq!(s1.format_tag(0), "MAG_00001");
    assert_eq!(s1.format_tag(41), "MAG_00042");

    let s2 = LocusTagSpec::parse("ICE", 500);
    assert_eq!(s2.format_tag(0), "ICE_00001");

    let s3 = LocusTagSpec::parse("META", 150_000);
    assert_eq!(s3.format_tag(0), "META_0000001");
}

#[test]
fn test_protein_search_config_default_and_exact_miss() {
    let ref_faa = ">sp|P99999|TEST_ECOLI Test kinase GN=tstK EC=2.7.1.1\n\
                   MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE\n";
    let db = ProteinDb::from_reader(Cursor::new(ref_faa.as_bytes())).unwrap();
    let cfg = ProteinSearchConfig::default();

    // Unrelated short/random sequence should not match.
    let bogus: Vec<u8> = b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"
        .iter()
        .map(|&b| crate::blosum::encode_aa(b))
        .collect();
    assert!(db.search(&bogus, &cfg).is_none());
}

#[test]
fn test_tmrna_motif_detection() {
    // Construct a canonical bacterial tmRNA (~360 bp): 5' GGGGCT... acceptor arm,
    // internal proteolysis tag ORF `GCTAACGACGAAAACTACGCACTGGCCGCTTAA` (`ANDENYALAA*`),
    // and 3' T-arm (`GGTTCGATTCC`) + acceptor 3' (`...AGCCCCACCA`).
    let flank_l = pseudo_random_dna(250, 701);
    let flank_r = pseudo_random_dna(250, 702);
    let head_5p = "GGGGCTG"; // 7 bp acceptor 5' (pairs with `CGGCCCC` with G3-U70 wobble)
    let mid_pre = pseudo_random_dna(85, 703);
    let tag_orf = "GCTAACGACGAAAACTACGCACTGGCCGCTTAA"; // ANDENYALAA*
    let mid_post = pseudo_random_dna(210, 704);
    let t_arm_and_3p = "CGCGGGTTCGATTCCCGTCGGCCCCACCA"; // 5bp T-stem + 7bp T-loop + 5bp T-stem' + 7bp acc3' (`CGGCCCC`) + `A` + `CCA`
    let tmrna = format!("{}{}{}{}{}", head_5p, mid_pre, tag_orf, mid_post, t_arm_and_3p);
    let dna = format!("{}{}{}", flank_l, tmrna, flank_r);

    let contig = make_contig("tmrna_contig", &dna);
    let rc = contig.revcomp();
    let scanner = TrnaScanner::new();
    let (_trnas, tmrnas) = scanner.scan_contig(&contig, &rc);
    assert_eq!(tmrnas.len(), 1, "expected 1 tmRNA call, got {:?}", tmrnas);
    assert_eq!(tmrnas[0].strand, 1);
    assert!(
        tmrnas[0].tag_peptide.ends_with("LAA"),
        "expected tag ending in LAA, got {}",
        tmrnas[0].tag_peptide
    );
}

fn synthesize_rrna_from_blocks(len: usize, blocks: &[MotifBlock], seed: u64) -> String {
    const BASES: [u8; 4] = *b"ACGT";
    let mut seq = pseudo_random_dna(len, seed).into_bytes();
    for blk in blocks {
        let pos = blk.model_pos as usize;
        if pos + 16 <= len {
            for j in 0..16 {
                let best_b = (0..4).max_by_key(|&b| blk.pwm[j][b]).unwrap_or(0);
                seq[pos + j] = BASES[best_b];
            }
        }
    }
    String::from_utf8(seq).unwrap()
}

#[test]
fn test_partial_rrna_fragment_does_not_mask_upstream_cds() {
    // Place two complete CDSs immediately upstream of a 700 bp 3' 23S rRNA fragment.
    let cds1 = synthetic_cds_variant(250, GeneticCode::Code11, 1);
    let cds2 = synthetic_cds_variant(250, GeneticCode::Code11, 2);
    let full_23s = synthesize_rrna_from_blocks(BAC_23S_BLOCKS_LEN, BAC_23S_BLOCKS, 444);
    let frag_23s = &full_23s[full_23s.len() - 700..];
    let sep = "TTTTTAAAAATTTTTAAAAA";
    let dna = format!(
        "{}{}{}{}{}{}{}",
        pseudo_random_dna(500, 101),
        cds1,
        sep,
        cds2,
        sep,
        frag_23s,
        pseudo_random_dna(500, 102)
    );
    let contig = make_contig("frag_mask_test", &dna);
    let mut cfg = AnnotateConfig::default();
    cfg.cds_cfg.use_em = false;
    cfg.threads = 1;
    let res = annotate_contigs(&[contig], &cfg, None, None);

    let cds_count = res
        .features
        .iter()
        .filter(|f| f.kind == FeatureKind::Cds)
        .count();
    let rrnas: Vec<_> = res
        .features
        .iter()
        .filter(|f| f.kind == FeatureKind::Rrna)
        .collect();
    assert!(
        cds_count >= 2,
        "upstream CDSs must not be masked by partial 23S fragment; features={:?}",
        res.features
            .iter()
            .map(|f| (f.kind, f.start, f.end, f.strand))
            .collect::<Vec<_>>()
    );
    assert_eq!(rrnas.len(), 1);
    assert!(rrnas[0].end - rrnas[0].start <= 720, "partial 23S span over-projected: {}..{}", rrnas[0].start, rrnas[0].end);
    assert!(rrnas[0].note.as_deref().unwrap_or("").contains("partial"));
}

#[test]
fn test_uniref_header_metadata_stripping() {
    let rec = crate::annotate::parse_ref_header(
        "UniRef90_P00561 Bifunctional aspartokinase/homoserine dehydrogenase n=12 Tax=Prochlorococcus marinus TaxID=1219 RepID=AKH_PROMA",
        vec![0, 1, 2],
    );
    assert_eq!(rec.product, "Bifunctional aspartokinase/homoserine dehydrogenase");
    assert_eq!(rec.dbxref.as_deref(), Some("UniRef:UniRef90_P00561"));
}

#[test]
fn test_at_rich_island_cds_detected_in_gc_rich_contig() {
    // Build a 60% GC contig containing several core GC-rich CDSs and an AT-rich (~35% GC) island CDS.
    let mut dna = String::new();
    let sep = "GCGCGCGCGCGCGCGCGCGC";
    let gc_codons = ["GCG", "GCC", "GGC", "CTG", "CCG", "CGC", "CAG", "GAG", "GAC", "GTG", "ACC", "AGC"];
    let at_codons = [
        "ATT", "AAA", "AAT", "TTT", "TTA", "TAT", "GAT", "GAA", "CAA", "TCA", "ACA", "GCT",
        "GGT", "GTT", "CTT", "ACT", "AGT", "ATG", "TAT",
    ];

    for g in 0..8usize {
        dna.push_str(sep);
        dna.push_str("AGGAGGTAAAAAATG");
        for i in 0..300 {
            dna.push_str(gc_codons[(i * 5 + g) % gc_codons.len()]);
        }
        dna.push_str("TGA");
    }
    dna.push_str(sep);
    let island_start = dna.len();
    dna.push_str("AGGAGGTAAAAAATG");
    for i in 0..350 {
        dna.push_str(at_codons[(i * 7 + 1) % at_codons.len()]);
    }
    dna.push_str("TAA");
    let island_end = dna.len();
    dna.push_str(sep);

    let contig = make_contig("island_contig", &dna);
    let mut cfg = AnnotateConfig::default();
    cfg.cds_cfg.use_em = true;
    cfg.threads = 1;
    let res = annotate_contigs(&[contig], &cfg, None, None);

    let has_island = res
        .features
        .iter()
        .any(|f| f.kind == FeatureKind::Cds && f.start >= island_start && f.end <= island_end + 3 && f.end - f.start >= 900);
    assert!(
        has_island,
        "AT-rich island CDS ({island_start}..{island_end}) inside GC-rich contig must be called; features={:?}",
        res.features
            .iter()
            .map(|f| (f.kind, f.start, f.end, f.strand))
            .collect::<Vec<_>>()
    );
}

#[test]
fn test_type_ii_trna_ser_and_permuted_tmrna_and_degenerate_crispr_trailer() {
    // 1. Type II tRNA-Ser(gga) with A33 and 4-nt D-to-anticodon junction.
    let ser_seq = "CCGCCATTAGCTCATCAGGAAGAGCAGACGACAACCAGGATTGTTGTATGGTACGGGGTTCGAGGCCTCGATGGCGGTCCA";
    let dna_ser = format!("{}{}{}", pseudo_random_dna(150, 901), ser_seq, pseudo_random_dna(150, 902));
    let c_ser = make_contig("ser_contig", &dna_ser);
    let scanner = TrnaScanner::new();
    let (trnas, _) = scanner.scan_contig(&c_ser, &c_ser.revcomp());
    assert_eq!(trnas.len(), 1, "expected tRNA-Ser(gga) call, got {:?}", trnas);
    assert_eq!(trnas[0].amino_acid, "Ser");
    assert_eq!(trnas[0].anticodon, "gga");

    // 2. Permuted two-piece tmRNA (3' T-arm precedes 5' acceptor stem + tag ORF).
    let perm_tmrna = concat!(
        "AAAATCTGTCAGAATATATATGTCCATTTTGAATGGACTAGGTGATTCAC",
        "ACCATTATCTCGGACAGCGGTTCGATTCCGCTCAGCTCCATCTATTCTGG",
        "GGCTGCAATGGCTTCGACGGGGTTCTAGGAGTTTGACTGAAACCTGCTCG",
        "GTTAGAGCAAAACCATAACTGCTAACAAAATCGTTAGTTTCTCCCGTCAA",
        "ACAGCACCTGTTGCTGCTTGACCTTATAAAGGAGATGGGGTTAGATCAGC",
        "CTTATCAACCAAATGATCCATTGGGCTTGGAAGAGCCCTTTTCATAATCT",
        "TCACGATGGTAA"
    );
    let dna_perm = format!("{}{}{}", pseudo_random_dna(120, 903), perm_tmrna, pseudo_random_dna(120, 904));
    let c_perm = make_contig("perm_tmrna", &dna_perm);
    let (_, tmrnas) = scanner.scan_contig(&c_perm, &c_perm.revcomp());
    assert_eq!(tmrnas.len(), 1, "expected permuted tmRNA call, got {:?}", tmrnas);
    assert_eq!(tmrnas[0].tag_peptide, "ANKIVSFSRQTAPVAA");

    // 3. CRISPR array with degenerate terminal trailer repeat (22/30 identical to consensus).
    let rep = "GTTCACAGCCTAACTAAAAGGAATGGAAAC";
    let trailer = "GTTCACAGCCTAACTACTAAGGGGAGCACT"; // 8 mismatches in 3' half, 22/30 identical
    let mut crispr_dna = pseudo_random_dna(120, 910);
    for s in 0..4usize {
        crispr_dna.push_str(rep);
        crispr_dna.push_str(&pseudo_random_dna(36, 920 + s as u64));
    }
    crispr_dna.push_str(trailer);
    crispr_dna.push_str(&pseudo_random_dna(120, 930));
    let c_cr = make_contig("crispr_trailer", &crispr_dna);
    let arrays = crate::crispr::scan_crispr_contig(&c_cr, &crate::crispr::CrisprConfig::default());
    assert_eq!(arrays.len(), 1);
    assert_eq!(arrays[0].num_repeats, 5, "degenerate trailer repeat should be included");
}

#[test]
fn test_read_fasta_rejects_duplicate_and_empty_contig_ids() {
    let dup_fa = ">repeat\nA\n>repeat description\nAC\n";
    let err = read_fasta(Cursor::new(dup_fa.as_bytes())).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("duplicate contig identifier"),
        "unexpected error: {err}"
    );

    let empty_fa = ">   \nACGT\n";
    let err_empty = read_fasta(Cursor::new(empty_fa.as_bytes())).unwrap_err();
    assert_eq!(err_empty.kind(), std::io::ErrorKind::InvalidData);
    assert!(
        err_empty.to_string().contains("empty contig identifier"),
        "unexpected error: {err_empty}"
    );
}

#[test]
fn test_write_gbff_handles_multibyte_utf8_contig_id_without_panicking() {
    let utf8_id_16 = "123456789012345é";
    let utf8_id_64 = format!("{}é", "a".repeat(63));
    let fasta = format!(">{utf8_id_16}\nACGT\n>{utf8_id_64}\nTGCA\n");
    let contigs = read_fasta(Cursor::new(fasta.as_bytes())).unwrap();
    let mut cfg = AnnotateConfig::default();
    cfg.threads = 1;
    let res = annotate_contigs(&contigs, &cfg, None, None);

    let mut gbff = Vec::new();
    crate::output::write_gbff(&mut gbff, &contigs, &res.features).unwrap();
    let text = String::from_utf8(gbff).unwrap();
    assert!(text.contains("LOCUS       123456789012345 "));
    assert!(text.contains(&format!("ACCESSION   {}", "a".repeat(63))));
}

#[test]
fn test_edge_truncated_5s_rrna_detected() {
    // Canonical bacterial 5S rRNA truncated by 18 nt at the 5' contig edge (101 nt remaining).
    let truncated_5s = "CATAGCGCGTCGGTACCACCCCTTCCCATCCCGAACAGGACCGTGAAACGACGTTGCGCCGATGATAGTGCGTCAACACGTGTGAAAGTAGGTCATCGTCA";
    let dna = format!("A{}{}", truncated_5s, pseudo_random_dna(400, 999));
    let contig = make_contig("edge_5s", &dna);
    let rc = contig.revcomp();
    let scanner = crate::rrna::RrnaScanner::new();
    let calls = scanner.scan_contig(&contig, &rc);
    assert_eq!(calls.len(), 1, "expected 1 edge-truncated 5S rRNA call, got {:?}", calls);
    assert_eq!(calls[0].rrna_type, crate::rrna::RrnaType::R5S);
    assert_eq!(calls[0].strand, 1);
    assert!(calls[0].start <= 5 && calls[0].end >= 95);
}
