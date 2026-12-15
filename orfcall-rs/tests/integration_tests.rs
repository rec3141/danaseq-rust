//! Unit and integration tests for `orfcall-rs`:
//! 6-frame translation across codes 11/4/15/25/111, `--auto-code` recovery,
//! RBS start-site selection, operon overlap DP, partial edge genes,
//! Prodigal/GFF3 output compliance, and transparent gzip input.

use std::io::Cursor;

use orfcall_rs::dp::{call_all_auto, call_all_fixed, call_contig, CallConfig};
use orfcall_rs::fasta::{encode_base, read_fasta, Contig};
use orfcall_rs::genetic_code::{GeneticCode, StartType};
use orfcall_rs::model::{score_rbs, ScoringModel};
use orfcall_rs::output::{format_prodigal_header, write_faa, write_fna, write_gff3};
use orfcall_rs::prodigal_meta::{call_all_prodigal_meta, call_all_prodigal_meta_table};
use orfcall_rs::prodigal_models::{prodigal_meta_models, NUM_META};
use orfcall_rs::zlib::GzReader;

fn encode_dna(s: &str) -> Vec<u8> {
    s.bytes().map(encode_base).collect()
}

fn make_contig(index: usize, id: &str, dna: &str) -> Contig {
    let seq = encode_dna(dna);
    let mut gc_count = 0;
    let mut acgt_count = 0;
    for &b in &seq {
        if b < 4 {
            acgt_count += 1;
            if b == 1 || b == 2 {
                gc_count += 1;
            }
        }
    }
    Contig {
        index,
        id: id.to_string(),
        desc: String::new(),
        seq,
        gc_count,
        acgt_count,
    }
}

/// Deterministic xorshift64 PRNG for reproducible synthetic genomes.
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
    fn usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
}

/// Generate a realistic prokaryotic-like synthetic coding gene (with strong bacterial codon bias)
/// under `code`, optionally injecting reassigned codons (`TGA` for 4, `TAG` for 15) or `TTA` stops (for 111).
fn synth_gene(rng: &mut Rng, code: GeneticCode, n_codons: usize, stop_codon: &str) -> String {
    // Bacterial preferred codons (GC~52%, strong RNY / GC1/GC3 bias).
    let pool_common: &[&str] = &[
        "GCG", "GCC", "GCT", "GGC", "GGT", "CTG", "CTC", "CTA", "GAA", "GAG", "GAT", "GAC", "GTG",
        "GTT", "GTC", "AAA", "AAG", "ATT", "ATC", "ACG", "ACC", "CGT", "CGC", "CAG", "CAA", "CCG",
        "CCA", "AGC", "TCT", "TCC", "TCA", "TTT", "TTC", "TAT", "TAC", "AAT", "AAC", "CAT", "CAC",
        "ATG", "TGG", "TGC",
    ];
    let mut s = String::with_capacity((n_codons + 1) * 3);
    s.push_str("ATG");
    for i in 1..n_codons {
        if code == GeneticCode::Code4 && i % 16 == 5 {
            s.push_str("TGA");
        } else if code == GeneticCode::Code15 && i % 16 == 5 {
            s.push_str("TAG");
        } else if code == GeneticCode::Code11 && i % 18 == 7 {
            // Standard table-11 bacterial genes legitimately use TTA for Leucine.
            s.push_str("TTA");
        } else {
            s.push_str(pool_common[rng.usize(pool_common.len())]);
        }
    }
    s.push_str(stop_codon);
    s
}

/// Generate a non-coding intergenic spacer (AT-rich, random bases, ending with a Shine-Dalgarno RBS).
fn synth_spacer(rng: &mut Rng, len: usize, with_rbs: bool) -> String {
    let bases = [b'A', b'T', b'A', b'T', b'C', b'G'];
    let mut s = String::with_capacity(len + 16);
    for _ in 0..len {
        s.push(bases[rng.usize(bases.len())] as char);
    }
    if with_rbs {
        s.push_str("AGGAGGTATA");
    }
    s
}

/// Build a multi-gene synthetic bacterial genome under `code`.
fn synth_genome(seed: u64, code: GeneticCode, n_genes: usize) -> String {
    let mut rng = Rng(seed);
    let mut seq = String::new();
    let stops: &[&str] = match code {
        GeneticCode::Code11 => &["TAA", "TGA", "TAG"],
        GeneticCode::Code4 | GeneticCode::Code25 => &["TAA", "TAG"],
        GeneticCode::Code15 => &["TAA", "TGA"],
        GeneticCode::Code111 => &["TTA", "TTA", "TAA", "TGA"],
    };
    for g in 0..n_genes {
        // Vary intergenic spacer lengths (non-multiples of 3) so genes lie in varied frames.
        let spacer_len = 55 + (g % 3) * 11 + rng.usize(25);
        seq.push_str(&synth_spacer(&mut rng, spacer_len, true));
        let cods = 160 + rng.usize(120);
        let stop = stops[g % stops.len()];
        seq.push_str(&synth_gene(&mut rng, code, cods, stop));
    }
    seq.push_str(&synth_spacer(&mut rng, 80, false));
    seq
}

#[test]
fn test_translation_tables_11_4_15_25_111() {
    // Sequence: ATG (M) | TGA | TAG | TTA | GTG (V) | TAA (*)
    let dna = encode_dna("ATGTGATAGTTAGTGTAA");

    assert_eq!(
        String::from_utf8(GeneticCode::Code11.translate_slice(&dna, false)).unwrap(),
        "M**LV*"
    );
    assert_eq!(
        String::from_utf8(GeneticCode::Code4.translate_slice(&dna, false)).unwrap(),
        "MW*LV*"
    );
    assert_eq!(
        String::from_utf8(GeneticCode::Code15.translate_slice(&dna, false)).unwrap(),
        "M*QLV*"
    );
    assert_eq!(
        String::from_utf8(GeneticCode::Code25.translate_slice(&dna, false)).unwrap(),
        "MG*LV*"
    );
    // Table 111: TTA is a fourth stop codon alongside TAA, TAG, TGA.
    assert_eq!(
        String::from_utf8(GeneticCode::Code111.translate_slice(&dna, false)).unwrap(),
        "M***V*"
    );

    // Non-ATG start codons (GTG, TTG) translate to initiator 'M' at position 0 when non-edge,
    // and to their literal amino acids (V, L) when edge-truncated.
    let gtg_gene = encode_dna("GTGGCGAAATAA");
    assert_eq!(
        String::from_utf8(GeneticCode::Code11.translate_slice(&gtg_gene, false)).unwrap(),
        "MAK*"
    );
    assert_eq!(
        String::from_utf8(GeneticCode::Code11.translate_slice(&gtg_gene, true)).unwrap(),
        "VAK*"
    );
    let ttg_gene = encode_dna("TTGGCGAAATAA");
    assert_eq!(
        String::from_utf8(GeneticCode::Code111.translate_slice(&ttg_gene, false)).unwrap(),
        "MAK*"
    );
    assert_eq!(
        GeneticCode::Code111.start_type(&ttg_gene, 0),
        Some(StartType::Ttg)
    );
    // Table 15 only allows ATG as initiation codon.
    assert_eq!(GeneticCode::Code15.start_type(&gtg_gene, 0), None);
}

#[test]
fn test_six_frame_reverse_strand_calling() {
    let mut rng = Rng(42);
    let fwd_gene = synth_gene(&mut rng, GeneticCode::Code11, 220, "TAA");
    let full_fwd = format!("{}AGGAGGTATA{}{}", "ATATCCGGTT".repeat(8), fwd_gene, "TTGGCCAATT".repeat(8));

    // Reverse-complement the entire contig so the gene lies on the '-' strand.
    let rev_dna: String = full_fwd
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            _ => 'N',
        })
        .collect();

    let contig = make_contig(1, "rev_contig", &rev_dna);
    let cfg = CallConfig {
        threads: 1,
        use_em: false,
        ..CallConfig::default()
    };
    let model = ScoringModel::analytical(GeneticCode::Code11);
    let res = call_contig(&contig, &model, &cfg);

    assert_eq!(res.genes.len(), 1, "expected 1 reverse-strand gene");
    let g = &res.genes[0];
    assert_eq!(g.strand, -1);
    assert_eq!(g.start_type, StartType::Atg);
    assert_eq!(g.partial_str(), "00");
    assert_eq!((g.end - g.start) % 3, 0);
    // Verify 3' stop matches exact reverse-complemented stop position.
    let expected_start_0 = 80; // 80 bp trailing spacer becomes 80 bp leading on revcomp
    assert_eq!(g.start, expected_start_0);
}

#[test]
fn test_rbs_start_site_selection() {
    let mut rng = Rng(99);
    // Construct a gene with an upstream RBS-less GTG 18 bp before the true ATG with strong AGGAGG RBS.
    let body = synth_gene(&mut rng, GeneticCode::Code11, 200, "TAA");
    // Prefix: non-RBS filler + GTG + AGGAGG + 6bp spacer + true ATG (body)
    let prefix = format!("{}TTTTTTGTGCCCCAGGAGGTTTAAA", "CATCGTCTAC".repeat(6));
    let true_start_0 = prefix.len();
    let dna = format!("{}{}{}", prefix, body, "AATTCCGGAATT".repeat(5));

    let hit = score_rbs(&encode_dna(&dna), true_start_0);
    assert_eq!(hit.motif, "AGGAGG");
    assert_eq!(hit.spacer, "5-10bp");
    assert!(hit.score > 3.0);

    let contig = make_contig(1, "rbs_test", &dna);
    let model = ScoringModel::analytical(GeneticCode::Code11);
    let cfg = CallConfig {
        threads: 1,
        use_em: false,
        ..CallConfig::default()
    };
    let res = call_contig(&contig, &model, &cfg);
    assert_eq!(res.genes.len(), 1);
    assert_eq!(res.genes[0].start, true_start_0);
    assert_eq!(res.genes[0].start_type, StartType::Atg);
    assert_eq!(res.genes[0].rbs_motif, "AGGAGG");
}

#[test]
fn test_partial_edge_genes_and_closed_ends() {
    let mut rng = Rng(777);
    let g1 = synth_gene(&mut rng, GeneticCode::Code11, 200, "TAA");
    let g2 = synth_gene(&mut rng, GeneticCode::Code11, 200, "TAA");
    // Truncate g1 at the 5' edge (strip first 60 bp including ATG) and g2 at the 3' edge (strip stop + 60 bp).
    let truncated_left = &g1[60..];
    let truncated_right = &g2[..g2.len() - 63];
    let dna = format!("{}TTTAAAAGGAGGTATA{}", truncated_left, truncated_right);

    let contig = make_contig(1, "edge_test", &dna);
    let model = ScoringModel::analytical(GeneticCode::Code11);

    // Open ends (default, -p meta): both partial genes are recovered.
    let open_cfg = CallConfig {
        closed_ends: false,
        threads: 1,
        use_em: false,
        ..CallConfig::default()
    };
    let open_res = call_contig(&contig, &model, &open_cfg);
    assert_eq!(open_res.genes.len(), 2, "expected 2 partial edge genes");
    assert_eq!(open_res.genes[0].partial_str(), "10");
    assert_eq!(open_res.genes[0].start_type, StartType::Edge);
    assert_eq!(open_res.genes[1].partial_str(), "01");
    assert_eq!(open_res.genes[1].start_type, StartType::Atg);

    // Closed ends (-c): neither partial edge gene is called.
    let closed_cfg = CallConfig {
        closed_ends: true,
        threads: 1,
        use_em: false,
        ..CallConfig::default()
    };
    let closed_res = call_contig(&contig, &model, &closed_cfg);
    assert!(
        closed_res.genes.iter().all(|g| g.partial_str() == "00"),
        "closed-ends mode must not emit partial edge genes"
    );
}

#[test]
fn test_auto_code_recovery_11_4_15_111() {
    let c11 = make_contig(1, "genome_code11", &synth_genome(101, GeneticCode::Code11, 10));
    let c4 = make_contig(2, "genome_code4", &synth_genome(202, GeneticCode::Code4, 10));
    let c15 = make_contig(3, "genome_code15", &synth_genome(303, GeneticCode::Code15, 10));
    let c111 = make_contig(4, "genome_code111", &synth_genome(404, GeneticCode::Code111, 12));

    let cfg = CallConfig {
        threads: 2,
        use_em: true,
        ..CallConfig::default()
    };

    // Test each genome individually and together in a mixed metagenome.
    let r11 = call_all_auto(&[c11.clone()], &cfg);
    assert_eq!(r11[0].code, GeneticCode::Code11, "failed to detect code 11");

    let r4 = call_all_auto(&[c4.clone()], &cfg);
    assert_eq!(r4[0].code, GeneticCode::Code4, "failed to detect code 4 (TGA->W)");
    assert!(r4[0].genes.len() >= 9, "expected full-length code-4 genes");

    let r15 = call_all_auto(&[c15.clone()], &cfg);
    assert_eq!(r15[0].code, GeneticCode::Code15, "failed to detect code 15 (TAG->Q)");
    assert!(r15[0].genes.len() >= 9, "expected full-length code-15 genes");

    let r111 = call_all_auto(&[c111.clone()], &cfg);
    assert_eq!(r111[0].code, GeneticCode::Code111, "failed to detect code 111 (TTA->*)");
    assert!(r111[0].genes.len() >= 10, "expected full-length code-111 genes");

    // Mixed metagenome containing all 4 genetic codes simultaneously.
    let mixed = call_all_auto(&[c11, c4, c15, c111], &cfg);
    assert_eq!(mixed[0].code, GeneticCode::Code11);
    assert_eq!(mixed[1].code, GeneticCode::Code4);
    assert_eq!(mixed[2].code, GeneticCode::Code15);
    assert_eq!(mixed[3].code, GeneticCode::Code111);
}

#[test]
fn test_operon_4bp_atga_overlap_dp() {
    let mut rng = Rng(808);
    // Construct two consecutive same-strand genes coupled by a canonical 4-bp ATGA overlap:
    // Gene 1 ends in ...ATGA (ATG is start of gene 2, TGA is stop of gene 1).
    let g1_body = synth_gene(&mut rng, GeneticCode::Code11, 180, "TGA");
    let g2_body = synth_gene(&mut rng, GeneticCode::Code11, 180, "TAA");
    // Replace final codon before TGA of gene 1 with something ending in A so ...A + TGA = ATGA.
    let g1_prefix = &g1_body[..g1_body.len() - 6];
    // Last sense codon of g1 is GAA followed by TGA -> ...GAATGA:
    // gene 2's ATG overlaps g1's ...ATG-, and g1's final A is the 1st base of gene 2's 2nd codon (AAA).
    let dna = format!(
        "{}AGGAGGTATA{}GAATGAAA{}{}",
        "ATATCCGGTT".repeat(6),
        g1_prefix,
        &g2_body[3..],
        "TTGGCCAATT".repeat(6)
    );
    let contig = make_contig(1, "operon_atga", &dna);
    let model = ScoringModel::analytical(GeneticCode::Code11);
    let cfg = CallConfig {
        threads: 1,
        use_em: false,
        ..CallConfig::default()
    };
    let res = call_contig(&contig, &model, &cfg);
    assert_eq!(res.genes.len(), 2, "expected both operon-coupled genes");
    // Verify exact 4-bp overlap: gene2.start == gene1.end - 4
    assert_eq!(res.genes[0].strand, 1);
    assert_eq!(res.genes[1].strand, 1);
    assert_eq!(
        res.genes[0].end as isize - res.genes[1].start as isize,
        4,
        "expected exact 4-bp ATGA operon overlap"
    );
}

#[test]
fn test_auto_code_high_gc_code11_no_false_positive() {
    // High-GC (~69% GC) standard code-11 genome where TTA is naturally absent:
    // `--auto-code` must still call Code11 (not falsely trigger Code111).
    let mut rng = Rng(909);
    let high_gc_codons: &[&str] = &[
        "GCG", "GCC", "GGC", "GGG", "CTG", "CTC", "CCG", "CCC", "CGC", "CGG", "GAG", "GAC", "GTG",
        "GTC", "ACG", "ACC", "AGC", "TCG", "TCC", "CAG", "AAG", "ATC", "TTC", "TAC", "AAC", "CAC",
        "TGG", "TGC", "ATG",
    ];
    let stops = ["TGA", "TAG", "TAA"];
    let mut dna = String::new();
    for g in 0..10 {
        dna.push_str(&"CGTCAGCGCT".repeat(6));
        dna.push_str("AGGAGGCGCGATG");
        for _ in 0..200 {
            dna.push_str(high_gc_codons[rng.usize(high_gc_codons.len())]);
        }
        dna.push_str(stops[g % stops.len()]);
    }
    dna.push_str(&"CGTCAGCGCT".repeat(6));
    let contig = make_contig(1, "high_gc_c11", &dna);
    assert!(contig.gc_fraction() > 0.65);

    let cfg = CallConfig {
        threads: 2,
        use_em: true,
        ..CallConfig::default()
    };
    let res = call_all_auto(&[contig], &cfg);
    assert_eq!(res[0].code, GeneticCode::Code11);
    assert_eq!(res[0].genes.len(), 10);
}

#[test]
fn test_prodigal_header_and_gff3_compliance() {
    let mut rng = Rng(555);
    let dna = synth_genome(555, GeneticCode::Code11, 3);
    let contigs = vec![make_contig(1, "NODE_1_len_2500", &dna)];
    let cfg = CallConfig {
        threads: 1,
        use_em: false,
        ..CallConfig::default()
    };
    let results = call_all_fixed(&contigs, GeneticCode::Code11, &cfg);
    assert_eq!(results[0].genes.len(), 3);

    let hdr = format_prodigal_header(&contigs[0], &results[0].genes[0]);
    assert!(hdr.starts_with("NODE_1_len_2500_1 # "));
    assert!(hdr.contains(" # ID=1_1;partial=00;start_type=ATG;rbs_motif="));
    assert!(hdr.contains(";gc_cont="));

    let mut faa = Vec::new();
    let mut fna = Vec::new();
    let mut gff = Vec::new();
    write_faa(&mut faa, &contigs, &results).unwrap();
    write_fna(&mut fna, &contigs, &results).unwrap();
    write_gff3(&mut gff, &contigs, &results).unwrap();

    let faa_s = String::from_utf8(faa).unwrap();
    let fna_s = String::from_utf8(fna).unwrap();
    let gff_s = String::from_utf8(gff).unwrap();

    assert_eq!(faa_s.lines().filter(|l| l.starts_with('>')).count(), 3);
    assert_eq!(fna_s.lines().filter(|l| l.starts_with('>')).count(), 3);
    assert!(gff_s.starts_with("##gff-version  3\n"));
    let cds_lines: Vec<&str> = gff_s
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .collect();
    assert_eq!(cds_lines.len(), 3);
    for line in cds_lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 9);
        assert_eq!(cols[2], "CDS");
        assert!(cols[8].contains("ID=1_"));
        assert!(cols[8].contains("transl_table=11"));
    }
    let _ = rng.next_u64();
}

#[test]
fn test_gzip_fasta_reading() {
    // Minimal valid gzip-compressed FASTA: ">c1\nATGAAATTTGGGCCC\n"
    let plain = b">c1 test\nATGAAATTTGGGCCC\n>c2\nGCGCGCATATAT\n";
    let mut child = std::process::Command::new("gzip")
        .arg("-c")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .spawn()
        .expect("gzip binary available");
    {
        use std::io::Write;
        child.stdin.as_mut().unwrap().write_all(plain).unwrap();
    }
    let gz_bytes = child.wait_with_output().unwrap().stdout;
    assert_eq!(&gz_bytes[..2], &[0x1f, 0x8b]);

    let gz_reader = GzReader::new(Cursor::new(gz_bytes)).unwrap();
    let contigs = read_fasta(gz_reader).unwrap();
    assert_eq!(contigs.len(), 2);
    assert_eq!(contigs[0].id, "c1");
    assert_eq!(contigs[0].len(), 15);
    assert_eq!(contigs[1].id, "c2");
    assert_eq!(contigs[1].len(), 12);
}

#[test]
fn test_prodigal_meta50_models_loaded() {
    let models = prodigal_meta_models();
    assert_eq!(models.len(), NUM_META);
    let n_tt4 = models.iter().filter(|m| m.trans_table == 4).count();
    let n_tt11 = models.iter().filter(|m| m.trans_table == 11).count();
    let n_sd = models.iter().filter(|m| m.uses_sd).count();
    let n_nonsd = models.iter().filter(|m| !m.uses_sd).count();
    assert_eq!(n_tt4, 3);
    assert_eq!(n_tt11, 47);
    assert_eq!(n_sd, 32);
    assert_eq!(n_nonsd, 18);
    for m in models {
        assert_eq!(m.gene_dc.len(), 4096);
        assert!(m.gene_dc.iter().all(|v| v.is_finite()));
        assert!(m.rbs_wt.iter().all(|v| v.is_finite()));
        assert_eq!(m.lfac_lut.len(), 1001);
        if m.uses_sd {
            assert!(m.mot_wt.is_none());
        } else {
            let mw = m.mot_wt.as_ref().expect("non-SD model must have mot_wt");
            assert_eq!(mw.len3.len(), 4 * 64);
            assert_eq!(mw.len4.len(), 4 * 256);
            assert_eq!(mw.len5.len(), 4 * 1024);
            assert_eq!(mw.len6.len(), 4 * 4096);
        }
    }
}

#[test]
fn test_prodigal_meta_multithread_determinism_and_flags() {
    let c1 = make_contig(1, "meta_c1", &synth_genome(1111, GeneticCode::Code11, 5));
    let c2 = make_contig(2, "meta_c2", &synth_genome(2222, GeneticCode::Code11, 4));
    let mut g_with_n = synth_genome(3333, GeneticCode::Code11, 3);
    // Insert a 60-bp N run into the middle of the third contig to exercise -m masking.
    let mid = g_with_n.len() / 2;
    g_with_n.insert_str(mid, &"N".repeat(60));
    let c3 = make_contig(3, "meta_c3", &g_with_n);
    let contigs = vec![c1, c2, c3];

    let cfg1 = CallConfig {
        threads: 1,
        ..CallConfig::default()
    };
    let cfg4 = CallConfig {
        threads: 4,
        ..CallConfig::default()
    };
    let r1 = call_all_prodigal_meta(&contigs, &cfg1);
    let r4 = call_all_prodigal_meta(&contigs, &cfg4);
    assert_eq!(r1.len(), r4.len());
    for (a, b) in r1.iter().zip(r4.iter()) {
        assert_eq!(a.genes.len(), b.genes.len());
        for (ga, gb) in a.genes.iter().zip(b.genes.iter()) {
            assert_eq!(
                (ga.start, ga.end, ga.strand, ga.start_type),
                (gb.start, gb.end, gb.strand, gb.start_type)
            );
        }
    }
    assert!(r1[0].genes.len() >= 4);

    // Closed ends (-c) must emit no partial genes.
    let closed_cfg = CallConfig {
        closed_ends: true,
        threads: 2,
        ..CallConfig::default()
    };
    let r_closed = call_all_prodigal_meta(&contigs, &closed_cfg);
    for res in &r_closed {
        assert!(res.genes.iter().all(|g| g.partial_str() == "00"));
    }

    // Masked mode (-m) must prevent any gene from crossing the 60-bp N run.
    let mask_cfg = CallConfig {
        mask_n: true,
        threads: 1,
        ..CallConfig::default()
    };
    let r_mask = call_all_prodigal_meta(&contigs, &mask_cfg);
    for g in &r_mask[2].genes {
        assert!(
            g.end <= mid || g.start >= mid + 60,
            "masked gene [{}, {}) must not cross N run [{}, {})",
            g.start,
            g.end,
            mid,
            mid + 60
        );
    }
}

fn resolve_system_prodigal(prodigal_bin: &std::path::Path, require_upstream: bool) -> Result<bool, String> {
    if prodigal_bin.exists() {
        Ok(true)
    } else if require_upstream {
        Err(format!(
            "REQUIRE_UPSTREAM_PRODIGAL=1 is set, but {} was not found",
            prodigal_bin.display()
        ))
    } else {
        Ok(false)
    }
}

#[test]
fn test_require_upstream_prodigal_guard() {
    let missing = std::path::Path::new("/nonexistent/prodigal-binary-for-test");
    assert_eq!(resolve_system_prodigal(missing, false).unwrap(), false);
    let err = resolve_system_prodigal(missing, true).unwrap_err();
    assert!(err.contains("REQUIRE_UPSTREAM_PRODIGAL=1"), "{err}");
}

#[test]
fn test_prodigal_meta_exact_parity_with_system_prodigal() {
    let prodigal_bin = std::path::Path::new("/usr/bin/prodigal");
    let require_upstream = std::env::var("REQUIRE_UPSTREAM_PRODIGAL")
        .map(|v| matches!(v.trim(), "1" | "true" | "TRUE" | "yes" | "YES"))
        .unwrap_or(false);
    if !resolve_system_prodigal(prodigal_bin, require_upstream).unwrap_or_else(|e| panic!("{e}")) {
        eprintln!(
            "skipping system Prodigal parity test: {} not found (set REQUIRE_UPSTREAM_PRODIGAL=1 to fail)",
            prodigal_bin.display()
        );
        return;
    }

    // Build a diverse synthetic multi-contig FASTA (forward, reverse, truncated edges, N bases).
    let s1 = synth_genome(7001, GeneticCode::Code11, 6);
    let s2_fwd = synth_genome(7002, GeneticCode::Code11, 5);
    let s2_rev: String = s2_fwd
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            _ => 'N',
        })
        .collect();
    let s3_full = synth_genome(7003, GeneticCode::Code11, 3);
    // Slice inside the first and last genes to force both 5' and 3' edge-partial genes.
    let s3_edge = s3_full[120..s3_full.len() - 120].to_string();

    let fasta_text = format!(">syn1\n{}\n>syn2\n{}\n>syn3\n{}\n", s1, s2_rev, s3_edge);
    let contigs = read_fasta(Cursor::new(fasta_text.as_bytes())).unwrap();

    let cfg = CallConfig {
        threads: 2,
        ..CallConfig::default()
    };
    let rust_res = call_all_prodigal_meta(&contigs, &cfg);
    let mut rust_faa = Vec::new();
    write_faa(&mut rust_faa, &contigs, &rust_res).unwrap();
    let rust_faa_s = String::from_utf8(rust_faa).unwrap();
    let mut rust_gff = Vec::new();
    write_gff3(&mut rust_gff, &contigs, &rust_res).unwrap();
    let rust_gff_s = String::from_utf8(rust_gff).unwrap();

    // Run /usr/bin/prodigal -p meta on the exact same FASTA via temp files.
    let pid = std::process::id();
    let tmp_fa = std::env::temp_dir().join(format!("orfcall_parity_test_{}.fa", pid));
    let tmp_faa = std::env::temp_dir().join(format!("orfcall_parity_test_{}.faa", pid));
    let tmp_gff = std::env::temp_dir().join(format!("orfcall_parity_test_{}.gff", pid));
    std::fs::write(&tmp_fa, &fasta_text).unwrap();
    let status = std::process::Command::new(prodigal_bin)
        .args(["-p", "meta", "-f", "gff", "-q", "-i"])
        .arg(&tmp_fa)
        .arg("-a")
        .arg(&tmp_faa)
        .arg("-o")
        .arg(&tmp_gff)
        .status()
        .expect("run /usr/bin/prodigal");
    assert!(status.success());
    let ref_faa_s = std::fs::read_to_string(&tmp_faa).unwrap();
    let ref_gff_s = std::fs::read_to_string(&tmp_gff).unwrap();
    let _ = std::fs::remove_file(&tmp_fa);
    let _ = std::fs::remove_file(&tmp_faa);
    let _ = std::fs::remove_file(&tmp_gff);

    fn parse_faa(text: &str) -> Vec<(String, usize, usize, i8, String)> {
        let mut out = Vec::new();
        let mut hdr: Option<(String, usize, usize, i8)> = None;
        let mut seq = String::new();
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix('>') {
                if let Some((id, s, e, st)) = hdr.take() {
                    out.push((id, s, e, st, std::mem::take(&mut seq)));
                }
                let parts: Vec<&str> = rest.split('#').map(|p| p.trim()).collect();
                hdr = Some((
                    parts[0].to_string(),
                    parts[1].parse().unwrap(),
                    parts[2].parse().unwrap(),
                    parts[3].parse().unwrap(),
                ));
            } else {
                seq.push_str(line.trim());
            }
        }
        if let Some((id, s, e, st)) = hdr {
            out.push((id, s, e, st, seq));
        }
        out
    }

    fn parse_model_data(gff: &str) -> Vec<String> {
        gff.lines()
            .filter_map(|l| l.strip_prefix("# Model Data:"))
            .map(|rest| {
                // Compare gc_cont/transl_table/uses_sd fields regardless of version/run_type prefix.
                rest.find("gc_cont=")
                    .map(|idx| rest[idx..].trim().to_string())
                    .unwrap_or_else(|| rest.trim().to_string())
            })
            .collect()
    }

    let ref_genes = parse_faa(&ref_faa_s);
    let cand_genes = parse_faa(&rust_faa_s);
    assert!(!ref_genes.is_empty());
    assert_eq!(ref_genes, cand_genes, "exact coordinate and AA parity mismatch");
    assert_eq!(
        parse_model_data(&ref_gff_s),
        parse_model_data(&rust_gff_s),
        "# Model Data header mismatch vs system Prodigal"
    );
}

#[test]
fn test_auto_code_matches_default_prodigal_meta_on_code11() {
    let s1 = synth_genome(8101, GeneticCode::Code11, 8);
    let s2_fwd = synth_genome(8102, GeneticCode::Code11, 6);
    let s2_rev: String = s2_fwd
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            _ => 'N',
        })
        .collect();
    let fasta_text = format!(">bact1\n{}\n>bact2\n{}\n", s1, s2_rev);
    let contigs = read_fasta(Cursor::new(fasta_text.as_bytes())).unwrap();

    let cfg = CallConfig {
        threads: 2,
        ..CallConfig::default()
    };

    let default_res = call_all_prodigal_meta(&contigs, &cfg);
    let auto_res = call_all_auto(&contigs, &cfg);

    let mut default_faa = Vec::new();
    let mut auto_faa = Vec::new();
    write_faa(&mut default_faa, &contigs, &default_res).unwrap();
    write_faa(&mut auto_faa, &contigs, &auto_res).unwrap();
    assert!(!default_faa.is_empty());
    assert_eq!(
        String::from_utf8(auto_faa).unwrap(),
        String::from_utf8(default_faa).unwrap(),
        "--auto-code on Code-11 contigs must match default Prodigal-meta protein output identically"
    );

    let mut default_gff = Vec::new();
    let mut auto_gff = Vec::new();
    write_gff3(&mut default_gff, &contigs, &default_res).unwrap();
    write_gff3(&mut auto_gff, &contigs, &auto_res).unwrap();
    assert_eq!(
        String::from_utf8(auto_gff).unwrap(),
        String::from_utf8(default_gff).unwrap(),
        "--auto-code on Code-11 contigs must match default Prodigal-meta GFF3 output identically"
    );

    // Also verify CLI parity between default (-g 11) and --auto-code.
    let pid = std::process::id();
    let tmp_fa = std::env::temp_dir().join(format!("orfcall_auto_parity_{}.fa", pid));
    let tmp_def = std::env::temp_dir().join(format!("orfcall_auto_parity_def_{}.faa", pid));
    let tmp_auto = std::env::temp_dir().join(format!("orfcall_auto_parity_auto_{}.faa", pid));
    std::fs::write(&tmp_fa, &fasta_text).unwrap();

    let bin = env!("CARGO_BIN_EXE_orfcall-rs");
    let st_def = std::process::Command::new(bin)
        .args(["-q", "-t", "2", "-i"])
        .arg(&tmp_fa)
        .arg("-a")
        .arg(&tmp_def)
        .status()
        .expect("run orfcall-rs default");
    assert!(st_def.success());

    let st_auto = std::process::Command::new(bin)
        .args(["-q", "-t", "2", "--auto-code", "-i"])
        .arg(&tmp_fa)
        .arg("-a")
        .arg(&tmp_auto)
        .status()
        .expect("run orfcall-rs --auto-code");
    assert!(st_auto.success());

    assert_eq!(
        std::fs::read_to_string(&tmp_auto).unwrap(),
        std::fs::read_to_string(&tmp_def).unwrap(),
        "CLI --auto-code must produce identical output to default -g 11 on Code-11 contigs"
    );

    let _ = std::fs::remove_file(&tmp_fa);
    let _ = std::fs::remove_file(&tmp_def);
    let _ = std::fs::remove_file(&tmp_auto);
}

#[test]
fn test_code4_prodigal_meta_low_gc_density() {
    // Low-GC (~21% GC) Code-4 genome with internal TGA (Trp) codons.
    let mut rng = Rng(4242);
    let low_gc_codons: &[&str] = &[
        "AAA", "AAT", "ATA", "ATT", "TAT", "TTT", "TTA", "TTG", "GAA", "GAT", "GTA", "GTT", "CAA",
        "CAT", "CTA", "CTT", "AGA", "AGT", "ACA", "ACT", "TCT", "TCA", "CCT", "GGA", "ATG",
    ];
    let mut dna = String::new();
    for g in 0..10 {
        for _ in 0..45 {
            dna.push([b'A', b'T', b'A', b'T', b'T', b'G'][rng.usize(6)] as char);
        }
        dna.push_str("AGGAGGTATAATG");
        for i in 1..220 {
            if i % 15 == 5 {
                dna.push_str("TGA");
            } else {
                dna.push_str(low_gc_codons[rng.usize(low_gc_codons.len())]);
            }
        }
        dna.push_str(if g % 2 == 0 { "TAA" } else { "TAG" });
    }
    dna.push_str(&"ATATTTATAA".repeat(5));

    let contig = make_contig(1, "low_gc_c4", &dna);
    assert!(contig.gc_fraction() < 0.28, "gc={}", contig.gc_fraction());

    let cfg = CallConfig {
        threads: 1,
        ..CallConfig::default()
    };
    let res = call_all_prodigal_meta_table(&[contig.clone()], 4, &cfg);
    assert_eq!(res[0].code, GeneticCode::Code4);
    assert!(
        res[0].genes.len() >= 9,
        "expected >= 9 code-4 genes on low-GC contig, got {}",
        res[0].genes.len()
    );
    let coding_bp: usize = res[0].genes.iter().map(|g| g.end - g.start).sum();
    let density = coding_bp as f64 / contig.len() as f64;
    assert!(
        density >= 0.80,
        "expected >= 80% coding density with Prodigal-meta table 4, got {:.1}%",
        density * 100.0
    );
}

#[test]
fn test_fasta_ignores_non_alphabetic_chars_like_prodigal() {
    let clean = concat!(
        "TTAGCGAGGAGGTATA",
        "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCG",
        "GGCTGACGCGTACAGGAAACACAGAAAAAAGCCCGCACCTGACAGTGCGGGCTTTTTTTT",
        "TCGACCAAAGGTAACGAGGTAACAACCATGCGAGTGTTGAAGTTCGGCGGTACATCAGTG",
        "GCAAATGCAGAACGTTTTCTGCGTGTTGCCGATATTCTGGAAAGCAATGCCAGGCAGGGG",
        "CAGGTGGCCACCGTCCTCTCTGCCCCCGCCAAAATCACCAACCACCTGGTGGCGATGATT",
        "GAAAAAACCATTAGCGGCCAGGATGCTTTACCCAATATCAGCGATGCCGAACGTATTTTT",
        "GCCGAACTTTTGACGGGACTCGCCGCCGCCCAGCCGGGGTTCCCGCTGGCGCAATTGAAA",
        "ACTTTCGTCGATCAGGAATTTGCCCAAATAAAACATGTCCTGCATGGCATTAGTTTGTTG",
        "GGGCAGTGCCCGGATAGCATCAACGCTGCGCTGATTTGCCGTGGCGAGAAAATGTCGATC",
        "GCCATTATGGCCGGCGTATTAGAAGCGCGCGGTCACAACGTTACTGTTATCGATCCGGTC",
        "TAA",
        "ACACACACACAC"
    );
    // Insert alignment gaps, digits, periods, asterisks, and spaces around and inside the sequence.
    let noisy = format!(
        "---123...*** {} 456---{}***...789",
        &clean[..200],
        &clean[200..]
    );
    let fa_clean = format!(">c1\n{}\n", clean);
    let fa_noisy = format!(">c1\n{}\n", noisy);

    let c_clean = read_fasta(Cursor::new(fa_clean.as_bytes())).unwrap();
    let c_noisy = read_fasta(Cursor::new(fa_noisy.as_bytes())).unwrap();
    assert_eq!(c_noisy[0].len(), c_clean[0].len());
    assert_eq!(c_noisy[0].seq, c_clean[0].seq);

    // Alphabetic IUPAC ambiguity characters remain encoded as N.
    let iupac = read_fasta(Cursor::new(b">amb\nA-C*G.T12NRY\n".as_slice())).unwrap();
    assert_eq!(iupac[0].len(), 7);
    assert_eq!(iupac[0].acgt_count, 4);

    // Gene coordinates must be identical with and without non-alphabetic characters.
    let cfg = CallConfig {
        threads: 1,
        ..CallConfig::default()
    };
    let r_clean = call_all_prodigal_meta(&c_clean, &cfg);
    let r_noisy = call_all_prodigal_meta(&c_noisy, &cfg);
    assert_eq!(r_clean[0].genes.len(), r_noisy[0].genes.len());
    assert!(!r_clean[0].genes.is_empty());
    for (a, b) in r_clean[0].genes.iter().zip(r_noisy[0].genes.iter()) {
        assert_eq!((a.start, a.end, a.strand), (b.start, b.end, b.strand));
    }
}

#[test]
fn test_prodigal_meta_golden_parity_and_gff_model_data() {
    // Self-contained golden test verified against Prodigal 2.6.3 `-p meta -f gff`.
    let thr_a = concat!(
        "TTAGCGAGGAGGTATA",
        "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCG",
        "GGCTGACGCGTACAGGAAACACAGAAAAAAGCCCGCACCTGACAGTGCGGGCTTTTTTTT",
        "TCGACCAAAGGTAACGAGGTAACAACCATGCGAGTGTTGAAGTTCGGCGGTACATCAGTG",
        "GCAAATGCAGAACGTTTTCTGCGTGTTGCCGATATTCTGGAAAGCAATGCCAGGCAGGGG",
        "CAGGTGGCCACCGTCCTCTCTGCCCCCGCCAAAATCACCAACCACCTGGTGGCGATGATT",
        "GAAAAAACCATTAGCGGCCAGGATGCTTTACCCAATATCAGCGATGCCGAACGTATTTTT",
        "GCCGAACTTTTGACGGGACTCGCCGCCGCCCAGCCGGGGTTCCCGCTGGCGCAATTGAAA",
        "ACTTTCGTCGATCAGGAATTTGCCCAAATAAAACATGTCCTGCATGGCATTAGTTTGTTG",
        "GGGCAGTGCCCGGATAGCATCAACGCTGCGCTGATTTGCCGTGGCGAGAAAATGTCGATC",
        "GCCATTATGGCCGGCGTATTAGAAGCGCGCGGTCACAACGTTACTGTTATCGATCCGGTC",
        "TAA",
        "ACACACACACAC"
    );
    let fasta = format!(">short_fallback\nAAAA\n>ecoli_thrA_frag\n{}\n", thr_a);
    let contigs = read_fasta(Cursor::new(fasta.as_bytes())).unwrap();
    let cfg = CallConfig {
        threads: 1,
        ..CallConfig::default()
    };
    let results = call_all_prodigal_meta(&contigs, &cfg);

    // Fallback contig has 0 genes and uses Prodigal model 0 (gc=29.30, transl_table=4, uses_sd=1).
    assert!(results[0].genes.is_empty());
    assert_eq!(results[0].code, GeneticCode::Code4);
    assert!(results[0].uses_sd);

    // Golden CDS coordinate & protein parity on ecoli_thrA_frag.
    assert_eq!(results[1].genes.len(), 1);
    let g = &results[1].genes[0];
    assert_eq!((g.start_1based(), g.end_1based(), g.strand), (164, 619, 1));
    let mut faa = Vec::new();
    write_faa(&mut faa, &contigs, &results).unwrap();
    let faa_s = String::from_utf8(faa).unwrap();
    let aa_seq: String = faa_s
        .lines()
        .filter(|l| !l.starts_with('>'))
        .collect::<Vec<_>>()
        .join("");
    assert_eq!(
        aa_seq,
        "MRVLKFGGTSVANAERFLRVADILESNARQGQVATVLSAPAKITNHLVAMIEKTISGQDA\
         LPNISDAERIFAELLTGLAAAQPGFPLAQLKTFVDQEFAQIKHVLHGISLLGQCPDSINA\
         ALICRGEKMSIAIMAGVLEARGHNVTVIDPV*"
    );

    // GFF # Model Data uses winning Prodigal model GC (50.70, not raw contig GC 52.14)
    // and model 0 fallback (gc_cont=29.30;transl_table=4;uses_sd=1).
    let mut gff = Vec::new();
    write_gff3(&mut gff, &contigs, &results).unwrap();
    let gff_s = String::from_utf8(gff).unwrap();
    let model_lines: Vec<&str> = gff_s
        .lines()
        .filter(|l| l.starts_with("# Model Data:"))
        .collect();
    assert_eq!(model_lines.len(), 2, "{gff_s}");
    assert!(
        model_lines[0].ends_with("gc_cont=29.30;transl_table=4;uses_sd=1"),
        "unexpected fallback Model Data: {}",
        model_lines[0]
    );
    assert!(
        model_lines[1].ends_with("gc_cont=50.70;transl_table=11;uses_sd=1"),
        "unexpected winning Model Data: {}",
        model_lines[1]
    );
}

#[test]
fn test_help_documents_caller_backends() {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_orfcall-rs"))
        .arg("--help")
        .output()
        .expect("run orfcall-rs --help");
    assert!(out.status.success());
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(text.contains("Prodigal-meta-exact"), "{text}");
    assert!(text.contains("custom DP/EM caller"), "{text}");
    assert!(text.contains("15/25/111"), "{text}");
}

fn make_stored_gzip_member(data: &[u8]) -> Vec<u8> {
    // IEEE CRC32 for RFC 1952 trailer.
    let mut crc = 0xffff_ffffu32;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            crc = if (crc & 1) != 0 {
                (crc >> 1) ^ 0xedb8_8320
            } else {
                crc >> 1
            };
        }
    }
    let crc = !crc;

    let mut out = Vec::with_capacity(18 + data.len() + 16);
    // Standard 10-byte RFC 1952 gzip header.
    out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0xff]);
    // Stored DEFLATE blocks (<= 65535 bytes each).
    if data.is_empty() {
        out.extend_from_slice(&[0x01, 0x00, 0x00, 0xff, 0xff]);
    } else {
        let chunks: Vec<&[u8]> = data.chunks(65535).collect();
        for (idx, chunk) in chunks.iter().enumerate() {
            let bfinal = if idx + 1 == chunks.len() { 1u8 } else { 0u8 };
            let len = chunk.len() as u16;
            let nlen = !len;
            out.push(bfinal);
            out.extend_from_slice(&len.to_le_bytes());
            out.extend_from_slice(&nlen.to_le_bytes());
            out.extend_from_slice(chunk);
        }
    }
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

#[test]
fn test_truncated_gzip_rejected_without_opening_outputs() {
    use orfcall_rs::zlib::open_maybe_gz;
    use std::io::Read;

    let ts = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("orfcall_gz_trunc_{}_{}", std::process::id(), ts));
    std::fs::create_dir_all(&dir).unwrap();

    let m1 = make_stored_gzip_member(b">c1\nACGT\n");
    let m2 = make_stored_gzip_member(b">c2\nTGCA\n");

    let mut pair = Vec::new();
    pair.extend_from_slice(&m1);
    pair.extend_from_slice(&m2);

    // Valid concatenated 2-member stream succeeds.
    let p_pair = dir.join("pair.fa.gz");
    std::fs::write(&p_pair, &pair).unwrap();
    let mut buf = Vec::new();
    open_maybe_gz(p_pair.to_str().unwrap())
        .unwrap()
        .read_to_end(&mut buf)
        .unwrap();
    assert_eq!(buf, b">c1\nACGT\n>c2\nTGCA\n");

    // 1. Missing 8-byte trailer of single member.
    let p_notrail = dir.join("notrail.fa.gz");
    std::fs::write(&p_notrail, &m1[..m1.len() - 8]).unwrap();

    // 2. Half of single member.
    let p_half = dir.join("half.fa.gz");
    std::fs::write(&p_half, &m1[..m1.len() / 2]).unwrap();

    // 3. Complete first member + first 10 bytes of second member.
    let mut pair_10 = m1.clone();
    pair_10.extend_from_slice(&m2[..10]);
    let p_pair10 = dir.join("pair10.fa.gz");
    std::fs::write(&p_pair10, &pair_10).unwrap();

    let bin = env!("CARGO_BIN_EXE_orfcall-rs");
    for (idx, bad) in [&p_notrail, &p_half, &p_pair10].iter().enumerate() {
        let mut r = open_maybe_gz(bad.to_str().unwrap()).unwrap();
        let mut tmp = Vec::new();
        let err = r
            .read_to_end(&mut tmp)
            .expect_err("truncated gzip must fail");
        assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

        let out_faa = dir.join(format!("out_{idx}.faa"));
        let out_gff = dir.join(format!("out_{idx}.gff"));
        let res = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(bad)
            .arg("-a")
            .arg(&out_faa)
            .arg("-o")
            .arg(&out_gff)
            .output()
            .unwrap();
        assert!(
            !res.status.success(),
            "CLI must reject truncated gzip {:?}",
            bad
        );
        assert!(
            !out_faa.exists() && !out_gff.exists(),
            "failed read must never open/create output files"
        );
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_output_path_collisions_rejected_preserving_originals() {
    let ts = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("orfcall_alias_{}_{}", std::process::id(), ts));
    let sub = dir.join("sub");
    std::fs::create_dir_all(&sub).unwrap();

    let sentinel = b">c1\nACGT\n";
    let orig = sub.join("in.fa");
    std::fs::write(&orig, sentinel).unwrap();

    let hard = dir.join("hard.fa");
    std::fs::hard_link(&orig, &hard).unwrap();

    let sym = dir.join("sym.fa");
    #[cfg(unix)]
    std::os::unix::fs::symlink(&orig, &sym).unwrap();

    let rel = sub.join("..").join("sub").join("in.fa");
    let bin = env!("CARGO_BIN_EXE_orfcall-rs");

    // Input/output collisions via direct, relative, hard-link, and symlink aliases.
    for out_alias in [&orig, &rel, &hard, &sym] {
        let res = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(&orig)
            .arg("-a")
            .arg(out_alias)
            .output()
            .unwrap();
        assert!(
            !res.status.success(),
            "alias {:?} must fail before truncating input",
            out_alias
        );
        assert_eq!(
            std::fs::read(&orig).unwrap(),
            sentinel,
            "original input bytes must remain intact after rejected alias {:?}",
            out_alias
        );
    }

    // Output/output collision (direct and relative) must also fail before opening any output.
    let out1 = dir.join("shared.out");
    let out1_rel = sub.join("..").join("shared.out");
    let res_oo = std::process::Command::new(bin)
        .args(["-q", "-i"])
        .arg(&orig)
        .arg("-a")
        .arg(&out1)
        .arg("-d")
        .arg(&out1_rel)
        .output()
        .unwrap();
    assert!(!res_oo.status.success());
    assert!(!out1.exists(), "colliding output must not be created");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_min_gene_and_edge_length_options_honored_across_all_routes() {
    let ts = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("orfcall_len_{}_{}", std::process::id(), ts));
    std::fs::create_dir_all(&dir).unwrap();

    // Reuse the golden 456 bp complete E. coli thrA gene fragment (164..=619).
    let thr_a = concat!(
        "TTAGCGAGGAGGTATA",
        "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCG",
        "GGCTGACGCGTACAGGAAACACAGAAAAAAGCCCGCACCTGACAGTGCGGGCTTTTTTTT",
        "TCGACCAAAGGTAACGAGGTAACAACCATGCGAGTGTTGAAGTTCGGCGGTACATCAGTG",
        "GCAAATGCAGAACGTTTTCTGCGTGTTGCCGATATTCTGGAAAGCAATGCCAGGCAGGGG",
        "CAGGTGGCCACCGTCCTCTCTGCCCCCGCCAAAATCACCAACCACCTGGTGGCGATGATT",
        "GAAAAAACCATTAGCGGCCAGGATGCTTTACCCAATATCAGCGATGCCGAACGTATTTTT",
        "GCCGAACTTTTGACGGGACTCGCCGCCGCCCAGCCGGGGTTCCCGCTGGCGCAATTGAAA",
        "ACTTTCGTCGATCAGGAATTTGCCCAAATAAAACATGTCCTGCATGGCATTAGTTTGTTG",
        "GGGCAGTGCCCGGATAGCATCAACGCTGCGCTGATTTGCCGTGGCGAGAAAATGTCGATC",
        "GCCATTATGGCCGGCGTATTAGAAGCGCGCGGTCACAACGTTACTGTTATCGATCCGGTC",
        "TAA",
        "ACACACACACAC"
    );
    let fa_path = dir.join("thrA.fa");
    std::fs::write(&fa_path, format!(">c1\n{}\n", thr_a)).unwrap();

    let bin = env!("CARGO_BIN_EXE_orfcall-rs");

    // Across default (-g 11), -g 4, --auto-code, and --fast:
    // default lengths call the gene (456 bp in code 11, 603 bp in code 4);
    // --min-gene-bp 620 --min-edge-bp 620 must filter it out on every route.
    for extra in [
        vec!["-g", "11"],
        vec!["-g", "4"],
        vec!["--auto-code"],
        vec!["--fast", "-g", "11"],
    ] {
        let out_def = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(&fa_path)
            .args(&extra)
            .output()
            .unwrap();
        assert!(out_def.status.success());
        let gff_def = String::from_utf8(out_def.stdout).unwrap();
        let n_def = gff_def.lines().filter(|l| !l.starts_with('#') && !l.is_empty()).count();
        assert!(n_def >= 1, "expected >=1 gene at default min lengths for {:?}", extra);

        let out_hi = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(&fa_path)
            .args(&extra)
            .args(["--min-gene-bp", "620", "--min-edge-bp", "620"])
            .output()
            .unwrap();
        assert!(out_hi.status.success());
        let gff_hi = String::from_utf8(out_hi.stdout).unwrap();
        let n_hi = gff_hi.lines().filter(|l| !l.starts_with('#') && !l.is_empty()).count();
        assert_eq!(
            n_hi, 0,
            "expected 0 genes with --min-gene-bp 620 --min-edge-bp 620 for {:?}, got:\n{}",
            extra, gff_hi
        );
    }

    // Also verify --min-edge-bp independently on a truncated edge-only ORF (no in-frame start).
    let edge_frag = &thr_a[176..500]; // 324 bp interior coding fragment without start/stop
    let edge_fa = dir.join("edge.fa");
    std::fs::write(&edge_fa, format!(">edge1\n{}\n", edge_frag)).unwrap();
    for extra in [vec!["-g", "11"], vec!["-g", "4"], vec!["--fast", "-g", "11"]] {
        let out_edge_ok = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(&edge_fa)
            .args(&extra)
            .output()
            .unwrap();
        assert!(out_edge_ok.status.success());
        let gff_ok = String::from_utf8(out_edge_ok.stdout).unwrap();
        let partial_ok = gff_ok
            .lines()
            .filter(|l| !l.starts_with('#') && !l.is_empty() && !l.contains("partial=00"))
            .count();
        assert!(
            partial_ok >= 1,
            "expected partial edge gene at default --min-edge-bp for {:?}, got:\n{}",
            extra,
            gff_ok
        );

        let out_edge_hi = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(&edge_fa)
            .args(&extra)
            .args(["--min-edge-bp", "400"])
            .output()
            .unwrap();
        assert!(out_edge_hi.status.success());
        let gff_hi = String::from_utf8(out_edge_hi.stdout).unwrap();
        let partial_hi = gff_hi
            .lines()
            .filter(|l| !l.starts_with('#') && !l.is_empty() && !l.contains("partial=00"))
            .count();
        assert_eq!(
            partial_hi, 0,
            "expected 0 partial edge genes with --min-edge-bp 400 for {:?}, got:\n{}",
            extra, gff_hi
        );
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_validates_procedure_and_format_flags() {
    let ts = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("orfcall_pf_{}_{}", std::process::id(), ts));
    std::fs::create_dir_all(&dir).unwrap();
    let fa_path = dir.join("in.fa");
    std::fs::write(&fa_path, ">c1\nACGTACGT\n").unwrap();

    let bin = env!("CARGO_BIN_EXE_orfcall-rs");

    for bad in [
        vec!["-p", "single"],
        vec!["-f", "gbk"],
        vec!["-p", "single", "-f", "gbk"],
    ] {
        let out_gff = dir.join("should_not_exist.gff");
        let res = std::process::Command::new(bin)
            .args(["-q", "-i"])
            .arg(&fa_path)
            .args(&bad)
            .arg("-o")
            .arg(&out_gff)
            .output()
            .unwrap();
        assert!(!res.status.success(), "expected failure for {:?}", bad);
        assert!(
            !out_gff.exists(),
            "rejected CLI flags {:?} must not create output file",
            bad
        );
    }

    // Supported values succeed.
    let ok_gff = dir.join("ok.gff");
    let res_ok = std::process::Command::new(bin)
        .args(["-q", "-i"])
        .arg(&fa_path)
        .args(["-p", "meta", "-f", "gff", "-o"])
        .arg(&ok_gff)
        .output()
        .unwrap();
    assert!(
        res_ok.status.success(),
        "supported -p meta -f gff failed: {}",
        String::from_utf8_lossy(&res_ok.stderr)
    );
    assert!(ok_gff.exists());

    let _ = std::fs::remove_dir_all(&dir);
}
