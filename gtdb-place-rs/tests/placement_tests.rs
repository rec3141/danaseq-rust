//! Comprehensive unit and integration tests for `gtdb-place-rs`.

use std::fs;
use std::path::PathBuf;

use gtdb_place_rs::classify::{
    classify_genome, ClassifyConfig, SummaryFormat, GTDBTK_COMPACT_HEADER, GTDBTK_V24_HEADER,
    RED_AAI_WARNING,
};
use gtdb_place_rs::db::{GtdbDatabase, SketchedRef};
use gtdb_place_rs::domain::{score_domain_markers, AR53_MOTIFS, BAC120_MOTIFS};
use gtdb_place_rs::io::{read_fasta, FastaRecord};
use gtdb_place_rs::orf::{call_orfs, call_orfs_with_table};
use gtdb_place_rs::sketch::{sketch_dna_ref, sketch_proteins};
use gtdb_place_rs::taxonomy::{Domain, TaxLineage};

/// Deterministic LCG for reproducible synthetic genomes and proteomes.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_add(0x9e37_79b9_7f4a_7c15))
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0
    }
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
}

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
const AA20: [u8; 20] = *b"ACDEFGHIKLMNPQRSTVWY";

fn random_dna(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng::new(seed);
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        seq.push(BASES[(rng.next_u64() >> 60) as usize & 3]);
    }
    seq
}

fn mutate_dna(seq: &[u8], sub_rate: f64, seed: u64) -> Vec<u8> {
    let mut rng = Rng::new(seed);
    let mut out = seq.to_vec();
    for b in &mut out {
        if rng.next_f64() < sub_rate {
            let cur = match *b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
            let delta = 1 + ((rng.next_u64() >> 58) as usize % 3);
            *b = BASES[(cur + delta) & 3];
        }
    }
    out
}

fn random_proteins(n_prots: usize, len: usize, seed: u64) -> Vec<FastaRecord> {
    let mut rng = Rng::new(seed);
    let mut recs = Vec::with_capacity(n_prots);
    for i in 0..n_prots {
        let mut seq = Vec::with_capacity(len);
        for _ in 0..len {
            seq.push(AA20[(rng.next_u64() >> 48) as usize % 20]);
        }
        recs.push(FastaRecord {
            id: format!("prot_{}", i),
            seq,
        });
    }
    recs
}

fn mutate_proteins(prots: &[FastaRecord], sub_rate: f64, seed: u64) -> Vec<FastaRecord> {
    let mut rng = Rng::new(seed);
    prots
        .iter()
        .map(|r| {
            let mut seq = r.seq.clone();
            for aa in &mut seq {
                if rng.next_f64() < sub_rate {
                    let next = AA20[(rng.next_u64() >> 48) as usize % 20];
                    if next != *aa {
                        *aa = next;
                    } else {
                        *aa = AA20[((rng.next_u64() >> 40) as usize + 1) % 20];
                    }
                }
            }
            FastaRecord {
                id: r.id.clone(),
                seq,
            }
        })
        .collect()
}

/// Decodes a base-20 encoded 6-mer back to ASCII amino acids.
fn decode_aa6(mut code: u32) -> [u8; 6] {
    let mut out = [b'A'; 6];
    for i in (0..6).rev() {
        out[i] = AA20[(code % 20) as usize];
        code /= 20;
    }
    out
}

/// Constructs a synthetic protein sequence embedding `count` motifs from `motif_codes`.
fn make_motif_protein(motif_codes: &[u32], count: usize) -> FastaRecord {
    let mut seq = Vec::new();
    for &c in motif_codes.iter().take(count) {
        seq.extend_from_slice(&decode_aa6(c));
        seq.extend_from_slice(b"AAAA");
    }
    FastaRecord {
        id: "domain_markers".to_string(),
        seq,
    }
}

fn build_ref(
    id: &str,
    tax: &str,
    dna_seq: Vec<u8>,
    prots: &[FastaRecord],
    dna_scale: u64,
    aa_scale: u64,
) -> SketchedRef {
    let contig = vec![FastaRecord {
        id: format!("{}_c1", id),
        seq: dna_seq,
    }];
    let dna = sketch_dna_ref(&contig, 31, dna_scale);
    let p_slices: Vec<&[u8]> = prots.iter().map(|r| r.seq.as_slice()).collect();
    let protein = sketch_proteins(&p_slices, aa_scale);
    SketchedRef {
        genome_id: id.to_string(),
        taxonomy: TaxLineage::parse(tax).unwrap(),
        ani_radius: 95.0,
        dna,
        protein,
    }
}

#[test]
fn test_exact_species_and_incomplete_mag_placement() {
    let ref_dna = random_dna(400_000, 101);
    let ref_prots = random_proteins(120, 250, 102);
    let other_dna = random_dna(400_000, 201);
    let other_prots = random_proteins(120, 250, 202);

    let tax_a = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli";
    let tax_b = "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis";

    let db = GtdbDatabase::build(
        31,
        100,
        10,
        vec![
            build_ref("ref_ecoli", tax_a, ref_dna.clone(), &ref_prots, 100, 10),
            build_ref("ref_bsub", tax_b, other_dna, &other_prots, 100, 10),
        ],
    );

    let cfg = ClassifyConfig::default();

    // 1) Full genome at ~97.5% ANI (2.5% substitution rate) -> direct Tier-1 species placement.
    let q_full = vec![FastaRecord {
        id: "q1".to_string(),
        seq: mutate_dna(&ref_dna, 0.025, 301),
    }];
    let res_full = classify_genome(&db, "mag_full", &q_full, Some(&ref_prots), &cfg);
    assert_eq!(res_full.classification, tax_a);
    assert_eq!(
        res_full.classification_method,
        "taxonomic classification defined by topology and ANI"
    );
    assert_eq!(res_full.red_value, "N/A");
    assert!(res_full.best_ani.unwrap() >= 96.0 && res_full.best_ani.unwrap() <= 99.0);
    assert!(res_full.best_af.unwrap() >= 0.85);

    // 2) 60% incomplete MAG at ~97.5% ANI -> still placed at exact species with high AF_query.
    let q_part = vec![FastaRecord {
        id: "q_part".to_string(),
        seq: mutate_dna(&ref_dna[..240_000], 0.025, 302),
    }];
    let res_part = classify_genome(&db, "mag_partial", &q_part, Some(&ref_prots[..70]), &cfg);
    assert_eq!(res_part.classification, tax_a);
    assert_eq!(
        res_part.classification_method,
        "taxonomic classification defined by topology and ANI"
    );
    assert!(res_part.best_ani.unwrap() >= 96.0);
    assert!(res_part.best_af.unwrap() >= 0.80);
}

#[test]
fn test_hgt_island_rejected_from_species_assignment() {
    let ref_dna = random_dna(400_000, 401);
    let ref_prots = random_proteins(120, 250, 402);
    let tax_a = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli";

    let db = GtdbDatabase::build(
        31,
        100,
        10,
        vec![build_ref("ref_ecoli", tax_a, ref_dna.clone(), &ref_prots, 100, 10)],
    );

    // 95% unrelated DNA + 5% (20 kb) identical island from ref_ecoli -> AF ~ 0.05 < 0.50.
    let mut chimeric = random_dna(380_000, 403);
    chimeric.extend_from_slice(&ref_dna[..20_000]);
    let unrelated_prots = random_proteins(120, 250, 404);
    let q = vec![FastaRecord {
        id: "chim".to_string(),
        seq: chimeric,
    }];

    let res = classify_genome(&db, "mag_hgt", &q, Some(&unrelated_prots), &ClassifyConfig::default());
    assert_ne!(
        res.classification_method,
        "taxonomic classification defined by topology and ANI",
        "5% HGT island must not trigger species-level ANI assignment"
    );
    assert!(!res.classification.contains("s__Escherichia coli"));
}

#[test]
fn test_novel_species_genus_and_novel_genus_family_placement() {
    let ref_dna = random_dna(400_000, 501);
    // Marker-mode DB (<80k aa total -> 120 marker proteins x 300 aa = 36,000 aa)
    let ref_prots = random_proteins(120, 300, 502);
    let tax_ref = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Klebsiella;s__Klebsiella pneumoniae";

    let db = GtdbDatabase::build(
        31,
        100,
        5,
        vec![build_ref("ref_kpneu", tax_ref, ref_dna.clone(), &ref_prots, 100, 5)],
    );
    assert!(db.marker_mode);

    let cfg = ClassifyConfig::default();

    // 1) Novel species in same genus: ~80% DNA ANI (20% subst) + ~76% protein AAI (24% aa subst).
    let q_novel_sp_dna = vec![FastaRecord {
        id: "nsp".to_string(),
        seq: mutate_dna(&ref_dna, 0.20, 503),
    }];
    let q_novel_sp_prots = mutate_proteins(&ref_prots, 0.24, 504);
    let res_sp = classify_genome(&db, "novel_species", &q_novel_sp_dna, Some(&q_novel_sp_prots), &cfg);
    assert_eq!(res_sp.classification_method, "marker_aai_placement");
    assert_eq!(
        res_sp.classification,
        "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Klebsiella;s__"
    );
    let red_sp = res_sp.red_numeric.expect("RED numeric present for Tier-2");
    assert!(red_sp >= 0.94 && red_sp <= 1.0, "unexpected RED {}", red_sp);

    // 2) Novel genus in same family: unrelated DNA + ~58% protein AAI (42% aa subst).
    let q_novel_gen_dna = vec![FastaRecord {
        id: "ngen".to_string(),
        seq: random_dna(400_000, 505),
    }];
    let q_novel_gen_prots = mutate_proteins(&ref_prots, 0.42, 506);
    let res_gen = classify_genome(&db, "novel_genus", &q_novel_gen_dna, Some(&q_novel_gen_prots), &cfg);
    assert_eq!(res_gen.classification_method, "marker_aai_placement");
    assert_eq!(
        res_gen.classification,
        "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__;s__"
    );
    let red_gen = res_gen.red_numeric.expect("RED numeric present for Tier-2");
    assert!(red_gen >= 0.79 && red_gen <= 0.95, "unexpected RED {}", red_gen);
}

#[test]
fn test_topk_lca_pulls_equidistant_genera_to_family() {
    let base_prots = random_proteins(120, 300, 601);
    let gen_a_prots = mutate_proteins(&base_prots, 0.22, 602);
    let gen_b_prots = mutate_proteins(&base_prots, 0.22, 603);

    let tax_a = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__GenusA;s__GenusA alpha";
    let tax_b = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__GenusB;s__GenusB beta";

    let db = GtdbDatabase::build(
        31,
        100,
        5,
        vec![
            build_ref("ref_a", tax_a, random_dna(200_000, 604), &gen_a_prots, 100, 5),
            build_ref("ref_b", tax_b, random_dna(200_000, 605), &gen_b_prots, 100, 5),
        ],
    );

    // Query is equidistant (~78% AAI) from both GenusA and GenusB -> LCA must stop at f__Enterobacteriaceae.
    let q_dna = vec![FastaRecord {
        id: "q_lca".to_string(),
        seq: random_dna(200_000, 606),
    }];
    let res = classify_genome(&db, "mag_lca", &q_dna, Some(&base_prots), &ClassifyConfig::default());
    assert_eq!(res.classification_method, "marker_aai_placement");
    assert_eq!(
        res.classification,
        "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__;s__"
    );
}

#[test]
fn test_domain_separation_bacteria_vs_archaea() {
    // Verify embedded universal bac120 / ar53 marker signatures cleanly separate domains.
    let bac_prot = vec![make_motif_protein(BAC120_MOTIFS, 60)];
    let arc_prot = vec![make_motif_protein(AR53_MOTIFS, 60)];

    let bac_score = score_domain_markers(&[&bac_prot[0].seq]);
    let arc_score = score_domain_markers(&[&arc_prot[0].seq]);
    assert_eq!(bac_score.inferred_domain, Domain::Bacteria);
    assert_eq!(arc_score.inferred_domain, Domain::Archaea);
    assert!(bac_score.bac_hits >= 55 && bac_score.arc_hits == 0);
    assert!(arc_score.arc_hits >= 55 && arc_score.bac_hits == 0);

    // Classify an Archaeal query against a Bacteria-only DB: must remain d__Archaea, not hijack a bacterial phylum!
    let tax_bac = "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis";
    let bac_db = GtdbDatabase::build(
        31,
        100,
        10,
        vec![build_ref(
            "ref_bac",
            tax_bac,
            random_dna(200_000, 701),
            &random_proteins(100, 250, 702),
            100,
            10,
        )],
    );

    let mut arc_query_prots = random_proteins(100, 250, 703);
    arc_query_prots.push(make_motif_protein(AR53_MOTIFS, 50));
    let q_dna = vec![FastaRecord {
        id: "arc_q".to_string(),
        seq: random_dna(200_000, 704),
    }];
    let res = classify_genome(&bac_db, "novel_archaeon", &q_dna, Some(&arc_query_prots), &ClassifyConfig::default());
    assert_eq!(res.domain, Domain::Archaea);
    assert_eq!(res.classification, "d__Archaea;p__;c__;o__;f__;g__;s__");
}

#[test]
fn test_gtdb_binary_roundtrip_and_tsv_schemas() {
    let dna_a = random_dna(250_000, 801);
    let prot_a = random_proteins(80, 250, 802);
    let tax_a = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas;s__Pseudomonas aeruginosa";

    let dna_b = random_dna(250_000, 803);
    let prot_b = random_proteins(80, 250, 804);
    let tax_b = "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanocatella;s__Methanocatella smithii";

    let db = GtdbDatabase::build(
        31,
        250,
        15,
        vec![
            build_ref("ref_paer", tax_a, dna_a.clone(), &prot_a, 250, 15),
            build_ref("ref_msmi", tax_b, dna_b, &prot_b, 250, 15),
        ],
    );

    let tmp_path: PathBuf = std::env::temp_dir().join(format!(
        "gtdb_place_rs_roundtrip_{}.gtdb",
        std::process::id()
    ));
    db.save(&tmp_path).expect("save .gtdb");
    let loaded = GtdbDatabase::load(&tmp_path).expect("load .gtdb");
    let _ = fs::remove_file(&tmp_path);

    assert_eq!(loaded.dna_k, db.dna_k);
    assert_eq!(loaded.dna_scale, db.dna_scale);
    assert_eq!(loaded.aa_scale, db.aa_scale);
    assert_eq!(loaded.marker_mode, db.marker_mode);
    assert_eq!(loaded.refs.len(), 2);
    assert_eq!(loaded.refs[0].genome_id, "ref_paer");
    assert_eq!(loaded.refs[1].domain, Domain::Archaea);
    assert_eq!(loaded.dna_index.keys, db.dna_index.keys);
    assert_eq!(loaded.dna_index.postings, db.dna_index.postings);
    assert_eq!(loaded.aa_exact_index.keys, db.aa_exact_index.keys);
    assert_eq!(loaded.aa_red_index.keys, db.aa_red_index.keys);

    // Check exact GTDB-Tk TSV column schemas (both 20-col v24 phylogeny.nf and 11-col compact).
    let q = vec![FastaRecord {
        id: "q".to_string(),
        seq: dna_a,
    }];
    let res = classify_genome(&loaded, "test_bin", &q, Some(&prot_a), &ClassifyConfig::default());

    let v24_hdr_cols: Vec<&str> = GTDBTK_V24_HEADER.split('\t').collect();
    let v24_row = res.to_tsv_row(SummaryFormat::V24);
    let v24_row_cols: Vec<&str> = v24_row.split('\t').collect();
    assert_eq!(v24_hdr_cols.len(), 20);
    assert_eq!(v24_row_cols.len(), 20);
    assert_eq!(v24_hdr_cols[0], "user_genome");
    assert_eq!(v24_hdr_cols[1], "classification");
    assert_eq!(v24_hdr_cols[13], "classification_method");
    assert_eq!(v24_hdr_cols[16], "msa_percent");
    assert_eq!(v24_hdr_cols[18], "red_value");
    assert_eq!(v24_hdr_cols[19], "warnings");

    let cmp_hdr_cols: Vec<&str> = GTDBTK_COMPACT_HEADER.split('\t').collect();
    let cmp_row = res.to_tsv_row(SummaryFormat::Compact);
    let cmp_row_cols: Vec<&str> = cmp_row.split('\t').collect();
    assert_eq!(cmp_hdr_cols.len(), 11);
    assert_eq!(cmp_row_cols.len(), 11);
    assert_eq!(cmp_hdr_cols[2], "fastani_reference");
    assert_eq!(cmp_hdr_cols[3], "fastani_ani");
    assert_eq!(cmp_hdr_cols[4], "fastani_af");
    assert_eq!(cmp_hdr_cols[5], "closest_placement_reference");
    assert_eq!(cmp_hdr_cols[6], "closest_placement_ani");
    assert_eq!(cmp_hdr_cols[7], "red_value");
    assert_eq!(cmp_hdr_cols[8], "classification_method");
    assert_eq!(cmp_hdr_cols[9], "msa_percent");
    assert_eq!(cmp_hdr_cols[10], "warnings");
}

#[test]
fn test_six_frame_orf_caller_recovers_embedded_cds() {
    // 24 bp 6-frame stop barriers (`TAAGTAAGTAAG` stops all 3 forward frames;
    // `TTACTTACTTAC` has revcomp `GTAAGTAAGTAA`, stopping all 3 reverse frames).
    // Codon `TTC` (Phe) + `GAA` (Glu) creates `TCG`/`CGA`/`AAT` with no internal start codons
    // in out-of-frame shifts and `TTC`/`GAA` revcomp = `TTC`/`GAA`.
    let mut seq = Vec::new();
    seq.extend_from_slice(b"TAAGTAAGTAAGTTACTTACTTAC");
    seq.extend_from_slice(b"ATG");
    for _ in 0..99 {
        seq.extend_from_slice(b"TTC");
    }
    seq.extend_from_slice(b"TAAGTAAGTAAGTTACTTACTTAC");

    let recs = vec![FastaRecord {
        id: "c1".to_string(),
        seq,
    }];
    let called = call_orfs(&recs, 80);
    assert_eq!(called.proteins.len(), 1);
    assert_eq!(called.proteins[0].len(), 100);
    assert_eq!(called.proteins[0][0], b'M');
    assert!(called.proteins[0][1..].iter().all(|&b| b == b'F'));
}

#[test]
fn test_red_calibration_and_rank_cutoffs() {
    let t = gtdb_place_rs::taxonomy::RankThresholds::default();
    assert_eq!(t.max_rank_for_aai(80.0), 5); // genus (never species in Tier 2)
    assert_eq!(t.max_rank_for_aai(65.0), 5); // genus
    assert_eq!(t.max_rank_for_aai(55.0), 4); // family
    assert_eq!(t.max_rank_for_aai(45.0), 3); // order
    assert_eq!(t.max_rank_for_aai(40.0), 2); // class
    assert_eq!(t.max_rank_for_aai(34.0), 1); // phylum
    assert_eq!(t.max_rank_for_aai(28.0), 0); // domain only

    // RED must increase monotonically with AAI across [25, 95] for both Bacteria and Archaea.
    for domain in [Domain::Bacteria, Domain::Archaea] {
        let mut prev = -1.0;
        for aai in [25.0, 32.0, 38.0, 42.0, 50.0, 65.0, 80.0, 95.0] {
            let red = t.estimate_red(aai, domain);
            assert!(red >= 0.0 && red <= 1.0);
            assert!(red > prev, "RED not monotonic at AAI={}: {} <= {}", aai, red, prev);
            prev = red;
        }
    }
}

#[test]
fn test_taxonomy_parsing_and_truncation() {
    let raw = "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Limosilactobacillus;s__Limosilactobacillus fermentum";
    let lin = TaxLineage::parse(raw).unwrap();
    assert_eq!(lin.domain(), Domain::Bacteria);
    assert_eq!(lin.to_gtdb_string(), raw);
    assert_eq!(
        lin.truncate_to_rank(5),
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Limosilactobacillus;s__"
    );
    assert_eq!(
        lin.truncate_to_rank(3),
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__;g__;s__"
    );
    let other = TaxLineage::parse(
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Enterococcaceae;g__Enterococcus;s__Enterococcus faecalis",
    )
    .unwrap();
    assert_eq!(lin.lca_rank(&other), Some(3)); // o__Lactobacillales
}

#[test]
fn test_gzip_fasta_reading_via_libz() {
    // Create a small gzipped FASTA via system gzip and read it back via libz GzReader.
    let dir = std::env::temp_dir();
    let plain = dir.join(format!("gtdb_place_test_{}.fa", std::process::id()));
    let gz = dir.join(format!("gtdb_place_test_{}.fa.gz", std::process::id()));
    fs::write(&plain, b">contig_1 desc\nacgtACGT\nTTAA\n>contig_2\nGGGGCCCC\n").unwrap();

    let status = std::process::Command::new("gzip")
        .args(["-f", "-c", plain.to_str().unwrap()])
        .output()
        .expect("gzip command");
    assert!(status.status.success());
    fs::write(&gz, &status.stdout).unwrap();

    let recs = read_fasta(&gz).expect("read gzipped FASTA");
    let _ = fs::remove_file(&plain);
    let _ = fs::remove_file(&gz);

    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].id, "contig_1");
    assert_eq!(recs[0].seq, b"ACGTACGTTTAA");
    assert_eq!(recs[1].id, "contig_2");
    assert_eq!(recs[1].seq, b"GGGGCCCC");
}

/// Builds a compact synthetic `GtdbR232Database` (v2 `.gtdb232`) for unit testing.
fn make_synthetic_r232_db(
    bac_specs: &[(&str, &str, f32, Vec<u8>, Vec<FastaRecord>)],
    arc_specs: &[(&str, &str, f32, Vec<u8>, Vec<FastaRecord>)],
    dna_sub: u64,
    aa_scale_bac: u64,
    aa_scale_arc: u64,
) -> gtdb_place_rs::r232::GtdbR232Database {
    use gtdb_place_rs::db::GtdbRefEntry;
    use gtdb_place_rs::r232::{
        extract_canonical_21mers_subsampled, BucketedDnaIndex, CompactU32Index, GtdbR232Database,
    };
    use gtdb_place_rs::sketch::sketch_proteins_compact;

    let mut refs = Vec::new();
    let mut dna_pairs: Vec<u64> = Vec::new();
    let mut bac7_pairs: Vec<u64> = Vec::new();
    let mut bac9_pairs: Vec<u64> = Vec::new();
    let mut arc7_pairs: Vec<u64> = Vec::new();
    let mut arc9_pairs: Vec<u64> = Vec::new();

    for (local_idx, (gid, tax, radius, dna_seq, prots)) in bac_specs.iter().enumerate() {
        let rid = refs.len();
        let contigs = vec![FastaRecord {
            id: format!("{}_c1", gid),
            seq: dna_seq.clone(),
        }];
        let (kmers, total_bp) = extract_canonical_21mers_subsampled(&contigs, 1000, dna_sub);
        for &k in &kmers {
            dna_pairs.push((k << 22) | (rid as u64));
        }
        let pslices: Vec<&[u8]> = prots.iter().map(|r| r.seq.as_slice()).collect();
        let psk = sketch_proteins_compact(&pslices, aa_scale_bac);
        for &c in &psk.exact7 {
            bac7_pairs.push(((c as u64) << 32) | (local_idx as u64));
        }
        for &c in &psk.red9 {
            bac9_pairs.push(((c as u64) << 32) | (local_idx as u64));
        }
        refs.push(GtdbRefEntry {
            genome_id: (*gid).to_string(),
            taxonomy: TaxLineage::parse(tax).unwrap(),
            domain: Domain::Bacteria,
            ani_radius: *radius,
            genome_bp: total_bp,
            protein_aa: psk.total_aa,
            dna_sketch_len: kmers.len() as u32,
            aa_exact_len: psk.exact7.len() as u32,
            aa_red_len: psk.red9.len() as u32,
        });
    }

    let num_bac = bac_specs.len();
    for (local_idx, (gid, tax, radius, dna_seq, prots)) in arc_specs.iter().enumerate() {
        let rid = refs.len();
        let contigs = vec![FastaRecord {
            id: format!("{}_c1", gid),
            seq: dna_seq.clone(),
        }];
        let (kmers, total_bp) = extract_canonical_21mers_subsampled(&contigs, 1000, dna_sub);
        for &k in &kmers {
            dna_pairs.push((k << 22) | (rid as u64));
        }
        let pslices: Vec<&[u8]> = prots.iter().map(|r| r.seq.as_slice()).collect();
        let psk = sketch_proteins_compact(&pslices, aa_scale_arc);
        for &c in &psk.exact7 {
            arc7_pairs.push(((c as u64) << 32) | (local_idx as u64));
        }
        for &c in &psk.red9 {
            arc9_pairs.push(((c as u64) << 32) | (local_idx as u64));
        }
        refs.push(GtdbRefEntry {
            genome_id: (*gid).to_string(),
            taxonomy: TaxLineage::parse(tax).unwrap(),
            domain: Domain::Archaea,
            ani_radius: *radius,
            genome_bp: total_bp,
            protein_aa: psk.total_aa,
            dna_sketch_len: kmers.len() as u32,
            aa_exact_len: psk.exact7.len() as u32,
            aa_red_len: psk.red9.len() as u32,
        });
    }

    GtdbR232Database {
        dna_k: 21,
        dna_base_scale: 1000,
        dna_sub,
        aa_scale_bac,
        aa_scale_arc,
        num_bac,
        num_arc: arc_specs.len(),
        red_bac: gtdb_place_rs::taxonomy::RED_BAC_R232,
        red_arc: gtdb_place_rs::taxonomy::RED_ARC_R232,
        refs,
        dna_index: BucketedDnaIndex::from_packed_pairs(dna_pairs),
        bac7_index: CompactU32Index::from_packed_pairs(bac7_pairs),
        bac9_index: CompactU32Index::from_packed_pairs(bac9_pairs),
        arc7_index: CompactU32Index::from_packed_pairs(arc7_pairs),
        arc9_index: CompactU32Index::from_packed_pairs(arc9_pairs),
    }
}

#[test]
fn test_r232_metadata_radii_and_skani_id_parsing() {
    use gtdb_place_rs::io::{read_metadata_red, read_radii_tsv};
    use gtdb_place_rs::r232::skani_path_to_gtdb_id;

    let dir = std::env::temp_dir();
    let meta_p = dir.join(format!("gtdb_r232_meta_{}.txt", std::process::id()));
    let radii_p = dir.join(format!("gtdb_r232_radii_{}.tsv", std::process::id()));

    fs::write(
        &meta_p,
        "RED_DIST_BAC_DICT={\"d__\": 0.00, \"p__\":0.3399759686386926,\"c__\":0.4764466993167481,\"o__\":0.6467334973890564,\"f__\":0.7972969419385083,\"g__\":0.9438360803986985}\n\
         RED_DIST_ARC_DICT={\"d__\":0.00,\"p__\":0.2859284763413424,\"c__\":0.42852344844350987,\"o__\":0.5692329378979698,\"f__\":0.758762614031466,\"g__\":0.9250910192387802}\n\
         VERSION_DATA=r232\n",
    )
    .unwrap();
    fs::write(
        &radii_p,
        "s__Dokdonia donghaensis\tRS_GCF_001653755.1\t95.070000\n\
         s__HTCC2207 sp937911225\tGB_GCA_937911225.1\t95.330000\n",
    )
    .unwrap();

    let (bac, arc) = read_metadata_red(&meta_p).unwrap();
    let (by_gid, by_sp) = read_radii_tsv(&radii_p).unwrap();
    let _ = fs::remove_file(&meta_p);
    let _ = fs::remove_file(&radii_p);

    assert!((bac[1] - 0.3399759686).abs() < 1e-6);
    assert!((bac[5] - 0.9438360804).abs() < 1e-6);
    assert!((arc[5] - 0.9250910192).abs() < 1e-6);
    assert!((by_gid["RS_GCF_001653755.1"] - 95.07).abs() < 1e-4);
    assert!((by_sp["s__HTCC2207 sp937911225"] - 95.33).abs() < 1e-4);

    assert_eq!(
        skani_path_to_gtdb_id("/srv/gtdb/database/GCA/964/606/255/GCA_964606255.1_genomic.fna.gz"),
        "GB_GCA_964606255.1"
    );
    assert_eq!(
        skani_path_to_gtdb_id("/srv/gtdb/database/GCF/047/731/275/GCF_047731275.1_genomic.fna.gz"),
        "RS_GCF_047731275.1"
    );
}

#[test]
fn test_r232_binary_roundtrip_and_format_detection() {
    use gtdb_place_rs::r232::{is_v2_database, GtdbR232Database};

    let tax_b = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Porticoccaceae;g__Porticoccus;s__Porticoccus sp905181945";
    let tax_a = "d__Archaea;p__Thermoplasmatota;c__Poseidoniia;o__Poseidoniales;f__Thalassarchaeaceae;g__MGIIb-O1;s__MGIIb-O1 sp002498525";

    let db = make_synthetic_r232_db(
        &[(
            "RS_GCF_047729555.1",
            tax_b,
            95.0,
            random_dna(300_000, 1101),
            random_proteins(120, 280, 1102),
        )],
        &[(
            "GB_GCA_002498525.1",
            tax_a,
            95.0,
            random_dna(300_000, 1103),
            random_proteins(53, 220, 1104),
        )],
        1,
        10,
        5,
    );

    let tmp_path = std::env::temp_dir().join(format!(
        "gtdb_place_r232_rt_{}.gtdb232",
        std::process::id()
    ));
    db.save(&tmp_path).expect("save .gtdb232");
    assert!(is_v2_database(&tmp_path).expect("detect v2"));

    let loaded = GtdbR232Database::load(&tmp_path).expect("load .gtdb232");
    let _ = fs::remove_file(&tmp_path);

    assert_eq!(loaded.num_bac, 1);
    assert_eq!(loaded.num_arc, 1);
    assert_eq!(loaded.refs[0].genome_id, "RS_GCF_047729555.1");
    assert_eq!(loaded.refs[1].genome_id, "GB_GCA_002498525.1");
    assert_eq!(loaded.dna_index.key_lo, db.dna_index.key_lo);
    assert_eq!(loaded.bac7_index.keys, db.bac7_index.keys);
    assert_eq!(loaded.arc7_index.keys, db.arc7_index.keys);
}

#[test]
fn test_r232_stage1_ani_species_hit_and_radius_gating() {
    use gtdb_place_rs::r232::classify_genome_r232;

    let dna_sp = random_dna(1_200_000, 1201);
    let prots_sp = random_proteins(120, 280, 1202);
    let tax_sp = "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;f__Flavobacteriaceae;g__Dokdonia;s__Dokdonia donghaensis";

    let db = make_synthetic_r232_db(
        &[("RS_GCF_001653755.1", tax_sp, 95.5, dna_sp.clone(), prots_sp.clone())],
        &[],
        1,
        10,
        5,
    );

    let cfg = ClassifyConfig::default();

    // 1) ~98% ANI query -> must hit Stage-1 ani_screen exact species.
    let q_hit = vec![FastaRecord {
        id: "q_hit".to_string(),
        seq: mutate_dna(&dna_sp, 0.02, 1203),
    }];
    let res_hit = classify_genome_r232(&db, "mag_dokdonia", &q_hit, Some(&prots_sp), &cfg);
    assert_eq!(res_hit.classification_method, "ani_screen");
    assert_eq!(res_hit.classification, tax_sp);
    assert_eq!(res_hit.closest_genome_reference, "RS_GCF_001653755.1");
    assert!(res_hit.best_ani.unwrap() >= 96.5);
    assert!(res_hit.best_af.unwrap() >= 0.85);

    // 2) ~92.5% ANI query (below 95.5% species radius) -> must abstain from s__ and place at g__Dokdonia;s__.
    let q_novel = vec![FastaRecord {
        id: "q_novel".to_string(),
        seq: mutate_dna(&dna_sp, 0.075, 1204),
    }];
    let q_novel_prots = mutate_proteins(&prots_sp, 0.12, 1205);
    let res_novel = classify_genome_r232(&db, "mag_novel_dokdonia", &q_novel, Some(&q_novel_prots), &cfg);
    assert_ne!(res_novel.classification_method, "ani_screen");
    assert!(
        res_novel.classification.ends_with(";g__Dokdonia;s__"),
        "expected g__Dokdonia;s__, got {}",
        res_novel.classification
    );
}

#[test]
fn test_r232_stage2_novel_species_abstains_from_species_label() {
    use gtdb_place_rs::r232::classify_genome_r232;

    let base_prots = random_proteins(120, 300, 1301);
    let tax1 = "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Nanopelagicales;f__Nanopelagicaceae;g__PALSA-747;s__PALSA-747 sp001";
    let tax2 = "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Nanopelagicales;f__Nanopelagicaceae;g__PALSA-747;s__PALSA-747 sp002";

    let db = make_synthetic_r232_db(
        &[
            ("GB_GCA_0001.1", tax1, 95.0, random_dna(400_000, 1302), base_prots.clone()),
            (
                "GB_GCA_0002.1",
                tax2,
                95.0,
                random_dna(400_000, 1303),
                mutate_proteins(&base_prots, 0.10, 1304),
            ),
        ],
        &[],
        1,
        10,
        5,
    );

    // Unrelated DNA (no Stage-1 ANI hit) + ~80% marker protein AAI -> must assign g__PALSA-747;s__ (blank s__).
    let q_dna = vec![FastaRecord {
        id: "q".to_string(),
        seq: random_dna(400_000, 1305),
    }];
    let q_prots = mutate_proteins(&base_prots, 0.18, 1306);
    let res = classify_genome_r232(&db, "novel_palsa", &q_dna, Some(&q_prots), &ClassifyConfig::default());
    assert_eq!(
        res.classification,
        "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Nanopelagicales;f__Nanopelagicaceae;g__PALSA-747;s__"
    );
    assert!(res.red_numeric.unwrap() >= 0.94 && res.red_numeric.unwrap() <= 1.0);
}

#[test]
fn test_r232_domain_split_archaea_vs_bacteria() {
    use gtdb_place_rs::r232::classify_genome_r232;

    let mut bac_prots = random_proteins(120, 260, 1401);
    bac_prots.push(make_motif_protein(BAC120_MOTIFS, 50));
    let mut arc_prots = random_proteins(53, 210, 1402);
    arc_prots.push(make_motif_protein(AR53_MOTIFS, 50));

    let tax_bac = "d__Bacteria;p__Patescibacteriota;c__Minisyncoccia;o__Phycocordibacterales;f__UBA1550;g__UBA1550;s__UBA1550 sp001";
    let tax_arc = "d__Archaea;p__Thermoplasmatota;c__Poseidoniia;o__Poseidoniales;f__Thalassarchaeaceae;g__MGIIb-O2;s__MGIIb-O2 sp023700255";

    let db = make_synthetic_r232_db(
        &[("GB_GCA_BAC1.1", tax_bac, 95.0, random_dna(650_000, 1403), bac_prots.clone())],
        &[("GB_GCA_ARC1.1", tax_arc, 95.0, random_dna(650_000, 1404), arc_prots.clone())],
        1,
        10,
        5,
    );

    let cfg = ClassifyConfig::default();
    let q_arc_prots = mutate_proteins(&arc_prots, 0.14, 1405);
    let q_arc_dna = vec![FastaRecord {
        id: "qa".to_string(),
        seq: random_dna(300_000, 1406),
    }];
    let res_arc = classify_genome_r232(&db, "novel_mg2", &q_arc_dna, Some(&q_arc_prots), &cfg);
    assert_eq!(res_arc.domain, Domain::Archaea);
    assert_eq!(
        res_arc.classification,
        "d__Archaea;p__Thermoplasmatota;c__Poseidoniia;o__Poseidoniales;f__Thalassarchaeaceae;g__MGIIb-O2;s__"
    );

    let q_bac_prots = mutate_proteins(&bac_prots, 0.14, 1407);
    let q_bac_dna = vec![FastaRecord {
        id: "qb".to_string(),
        seq: random_dna(300_000, 1408),
    }];
    let res_bac = classify_genome_r232(&db, "novel_patesci", &q_bac_dna, Some(&q_bac_prots), &cfg);
    assert_eq!(res_bac.domain, Domain::Bacteria);
    assert_eq!(
        res_bac.classification,
        "d__Bacteria;p__Patescibacteriota;c__Minisyncoccia;o__Phycocordibacterales;f__UBA1550;g__UBA1550;s__"
    );
}

#[test]
fn test_r232_cli_threads_1_vs_2_determinism() {
    let base_dir = std::env::temp_dir().join(format!("gtdb_place_det_{}", std::process::id()));
    let _ = fs::remove_dir_all(&base_dir);
    let q_dir = base_dir.join("queries");
    let out1 = base_dir.join("out1");
    let out2 = base_dir.join("out2");
    fs::create_dir_all(&q_dir).unwrap();

    let dna1 = random_dna(900_000, 1501);
    let dna2 = random_dna(900_000, 1502);
    let tax1 = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Moraxellaceae;g__Psychrobacter;s__Psychrobacter namhaensis";
    let tax2 = "d__Archaea;p__Thermoplasmatota;c__Poseidoniia;o__Poseidoniales;f__Thalassarchaeaceae;g__MGIIb-O1;s__MGIIb-O1 sp002498525";

    let db = make_synthetic_r232_db(
        &[("RS_GCF_016107545.1", tax1, 95.0, dna1.clone(), random_proteins(100, 240, 1503))],
        &[("GB_GCA_002498525.1", tax2, 95.0, dna2.clone(), random_proteins(53, 210, 1504))],
        1,
        10,
        5,
    );
    let db_path = base_dir.join("mini.gtdb232");
    db.save(&db_path).unwrap();

    fs::write(
        q_dir.join("bin_a.fa"),
        format!(">c1\n{}\n", String::from_utf8(mutate_dna(&dna1, 0.02, 1505)).unwrap()),
    )
    .unwrap();
    fs::write(
        q_dir.join("bin_b.fa"),
        format!(">c1\n{}\n", String::from_utf8(mutate_dna(&dna2, 0.02, 1506)).unwrap()),
    )
    .unwrap();
    fs::write(
        q_dir.join("bin_c.fa"),
        format!(">c1\n{}\n", String::from_utf8(random_dna(300_000, 1507)).unwrap()),
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_gtdb-place-rs");
    for (t, out_d) in [("1", &out1), ("2", &out2)] {
        let status = std::process::Command::new(bin)
            .args([
                "classify",
                "--db",
                db_path.to_str().unwrap(),
                "--genome-dir",
                q_dir.to_str().unwrap(),
                "--out-dir",
                out_d.to_str().unwrap(),
                "--threads",
                t,
            ])
            .status()
            .expect("run gtdb-place-rs classify");
        assert!(status.success(), "classify failed with threads={}", t);
    }

    let tsv1 = fs::read_to_string(out1.join("gtdbtk_taxonomy.tsv")).unwrap();
    let tsv2 = fs::read_to_string(out2.join("gtdbtk_taxonomy.tsv")).unwrap();
    assert_eq!(tsv1, tsv2, "threads=1 and threads=2 outputs must be byte-identical");
    assert!(tsv1.contains("s__Psychrobacter namhaensis"));
    assert!(tsv1.contains("s__MGIIb-O1 sp002498525"));

    let _ = fs::remove_dir_all(&base_dir);
}

/// Generates mutations clustered at 3rd codon positions within variable 300-bp windows
/// (20% conserved / 80% variable), matching prokaryotic codon-3 and rate-heterogeneity clustering
/// while achieving overall base substitution rate `sub_rate`.
fn mutate_dna_codon3_clustered(seq: &[u8], sub_rate: f64, seed: u64) -> Vec<u8> {
    let mut rng = Rng::new(seed);
    let mut out = seq.to_vec();
    let window_bp = 300usize;
    let var_frac = 0.80f64;
    // All substitutions occur on 1 of every 3 bases (codon position 3) in the 80% variable windows.
    let p_codon3 = (sub_rate * 3.0 / var_frac).min(1.0);
    for (w_idx, chunk) in out.chunks_mut(window_bp).enumerate() {
        // 1 in 5 windows (20%) is conserved; 4 in 5 windows (80%) mutate at 3rd codon positions.
        if w_idx % 5 == 0 {
            continue;
        }
        let mut pos = 2usize;
        while pos < chunk.len() {
            if rng.next_f64() < p_codon3 {
                let cur = match chunk[pos] {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                let delta = 1 + ((rng.next_u64() >> 58) as usize % 3);
                chunk[pos] = BASES[(cur + delta) & 3];
            }
            pos += 3;
        }
    }
    out
}

fn exact_identity_pct(a: &[u8], b: &[u8]) -> f64 {
    assert_eq!(a.len(), b.len());
    let same = a.iter().zip(b.iter()).filter(|(x, y)| x == y).count();
    100.0 * (same as f64) / (a.len() as f64)
}

#[test]
fn test_translation_table_4_selection_and_reporting() {
    use gtdb_place_rs::r232::classify_genome_r232;

    // Build a dense table-4 coding genome: 20 ORFs of 180 aa each where every 30th codon is TGA
    // (tryptophan W in table 4, premature stop in table 11).
    let mut rng = Rng::new(2026);
    let sense_codons: [&[u8; 3]; 16] = [
        b"GCT", b"GCC", b"TTC", b"GGA", b"GGC", b"ATC", b"AAG", b"CTG",
        b"AAC", b"CCG", b"CAG", b"CGC", b"TCC", b"ACC", b"GTG", b"TAC",
    ];
    let mut t4_seq = Vec::new();
    let mut t11_seq = Vec::new();
    let barrier = b"TAAGTAAGTAAGTTACTTACTTAC";
    for _ in 0..20 {
        t4_seq.extend_from_slice(barrier);
        t11_seq.extend_from_slice(barrier);
        t4_seq.extend_from_slice(b"ATG");
        t11_seq.extend_from_slice(b"ATG");
        for codon_i in 1..180 {
            let c = sense_codons[(rng.next_u64() >> 56) as usize % sense_codons.len()];
            t11_seq.extend_from_slice(c);
            if codon_i % 30 == 0 {
                t4_seq.extend_from_slice(b"TGA");
            } else {
                t4_seq.extend_from_slice(c);
            }
        }
        t4_seq.extend_from_slice(b"TAA");
        t11_seq.extend_from_slice(b"TAA");
    }
    t4_seq.extend_from_slice(barrier);
    t11_seq.extend_from_slice(barrier);

    let t4_recs = vec![FastaRecord {
        id: "myco_c1".to_string(),
        seq: t4_seq.clone(),
    }];
    let t11_recs = vec![FastaRecord {
        id: "bac_c1".to_string(),
        seq: t11_seq.clone(),
    }];

    // Direct ORF caller verification: table 11 fragments the TGA-rich ORFs, table 4 recovers them with W.
    let p11 = call_orfs_with_table(&t4_recs, 60, 11);
    let p4 = call_orfs_with_table(&t4_recs, 60, 4);
    assert_eq!(p11.translation_table, 11);
    assert_eq!(p4.translation_table, 4);
    assert!(
        p4.coding_density - p11.coding_density > 0.05 && p4.coding_density > 0.7,
        "expected cd4 ({:.3}) > 0.7 and cd4 - cd11 ({:.3}) > 0.05",
        p4.coding_density,
        p4.coding_density - p11.coding_density
    );
    assert_eq!(p4.proteins.len(), 20);
    assert!(p4.proteins.iter().all(|p| p.contains(&b'W')));

    let auto_t4 = call_orfs(&t4_recs, 60);
    assert_eq!(auto_t4.translation_table, 4);
    assert_eq!(auto_t4.proteins.len(), 20);

    let auto_t11 = call_orfs(&t11_recs, 60);
    assert_eq!(auto_t11.translation_table, 11);
    assert_eq!(auto_t11.proteins.len(), 20);

    // End-to-end v1 and v2 classification must emit translation_table "4" for table-4 genomes
    // and "11" for table-11 genomes (never hardcoded "11").
    let tax_myco = "d__Bacteria;p__Bacillota;c__Bacilli;o__Mycoplasmatales;f__Mycoplasmataceae;g__Mycoplasma;s__Mycoplasma genitalium";
    let ref_prots: Vec<FastaRecord> = auto_t4
        .proteins
        .iter()
        .enumerate()
        .map(|(i, s)| FastaRecord {
            id: format!("p_{}", i),
            seq: s.clone(),
        })
        .collect();

    // v1 DB Stage-2 placement (mutated DNA so Tier 1 does not match; built-in ORF caller runs).
    let v1_db = GtdbDatabase::build(
        31,
        100,
        5,
        vec![build_ref("ref_myco", tax_myco, random_dna(200_000, 2101), &ref_prots, 100, 5)],
    );
    let res_v1_t4 = classify_genome(&v1_db, "mag_myco", &t4_recs, None, &ClassifyConfig::default());
    assert_eq!(res_v1_t4.domain, Domain::Bacteria);
    assert_eq!(res_v1_t4.translation_table, "4");

    let res_v1_t11 = classify_genome(&v1_db, "mag_bac11", &t11_recs, None, &ClassifyConfig::default());
    assert_eq!(res_v1_t11.translation_table, "11");

    // v2 r232 DB Stage-2 placement (built-in ORF caller translates TGA->W and emits "4").
    let r232_db = make_synthetic_r232_db(
        &[("RS_GCF_MYCO.1", tax_myco, 95.0, random_dna(250_000, 2102), ref_prots)],
        &[],
        1,
        2,
        2,
    );
    let res_r232_t4 = classify_genome_r232(&r232_db, "mag_myco_r232", &t4_recs, None, &ClassifyConfig::default());
    assert_eq!(res_r232_t4.domain, Domain::Bacteria);
    assert_eq!(res_r232_t4.translation_table, "4");
    assert!(
        res_r232_t4.classification.contains("g__Mycoplasma"),
        "table-4 ORF translation should recover marker AAI placement, got {}",
        res_r232_t4.classification
    );
}

#[test]
fn test_r232_stage1_ani_boundary_codon3_clustered_and_uniform() {
    use gtdb_place_rs::r232::classify_genome_r232;

    let dna_ref = random_dna(2_500_000, 2401);
    let prots_ref = random_proteins(120, 280, 2402);
    let tax_ref = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli";

    let db = make_synthetic_r232_db(
        &[("RS_GCF_BOUNDARY.1", tax_ref, 95.0, dna_ref.clone(), prots_ref.clone())],
        &[],
        1,
        10,
        5,
    );
    let cfg = ClassifyConfig::default();
    let targets = [94.0f64, 94.8, 95.3, 96.0];

    // 1) 3rd-codon-clustered rate-heterogeneous mutations: closely matches K_EFF_DNA21 = 18.2
    //    across the 95.0% species radius boundary.
    let mut prev_ani_c3 = 0.0f64;
    for (idx, &target_ani) in targets.iter().enumerate() {
        let sub_rate = (100.0 - target_ani) / 100.0;
        let mutated = mutate_dna_codon3_clustered(&dna_ref, sub_rate, 2500 + idx as u64);
        let emp_id = exact_identity_pct(&dna_ref, &mutated);
        assert!(
            (emp_id - target_ani).abs() <= 0.25,
            "codon3 empirical identity {:.2}% drifted from target {:.2}%",
            emp_id,
            target_ani
        );

        let q_dna = vec![FastaRecord {
            id: format!("q_c3_{}", idx),
            seq: mutated,
        }];
        let q_prots = mutate_proteins(&prots_ref, 0.12, 2600 + idx as u64);
        let res = classify_genome_r232(&db, "mag_c3", &q_dna, Some(&q_prots), &cfg);
        let est_ani = res.best_ani.expect("expected ANI estimate for codon3 query");
        assert!(
            est_ani > prev_ani_c3,
            "codon3 ANI not monotonic: {:.2} <= {:.2} at target {:.1}%",
            est_ani,
            prev_ani_c3,
            target_ani
        );
        prev_ani_c3 = est_ani;
        assert!(
            (est_ani - target_ani).abs() <= 0.8,
            "codon3 estimated ANI {:.2}% too far from true {:.1}%",
            est_ani,
            target_ani
        );

        if target_ani < 95.0 {
            assert_ne!(
                res.classification_method, "ani_screen",
                "codon3 {:.1}% should abstain from 95.0% species radius (est={:.2}%)",
                target_ani, est_ani
            );
            assert!(res.classification.ends_with(";g__Escherichia;s__"));
        } else {
            assert_eq!(
                res.classification_method, "ani_screen",
                "codon3 {:.1}% should pass 95.0% species radius (est={:.2}%)",
                target_ani, est_ani
            );
            assert_eq!(res.classification, tax_ref);
        }
    }

    // 2) Uniform i.i.d. mutations: under K_EFF_DNA21 = 18.2, expected estimate is 100 * a^(21/18.2)
    //    (~0.7 points below true ANI), pinning the exact k-mer survival model behavior.
    let mut prev_ani_uni = 0.0f64;
    for (idx, &target_ani) in targets.iter().enumerate() {
        let sub_rate = (100.0 - target_ani) / 100.0;
        let mutated = mutate_dna(&dna_ref, sub_rate, 2700 + idx as u64);
        let emp_id = exact_identity_pct(&dna_ref, &mutated);
        assert!(
            (emp_id - target_ani).abs() <= 0.20,
            "uniform empirical identity {:.2}% drifted from target {:.2}%",
            emp_id,
            target_ani
        );

        let q_dna = vec![FastaRecord {
            id: format!("q_uni_{}", idx),
            seq: mutated,
        }];
        let q_prots = mutate_proteins(&prots_ref, 0.12, 2800 + idx as u64);
        let res = classify_genome_r232(&db, "mag_uni", &q_dna, Some(&q_prots), &cfg);
        let est_ani = res.best_ani.expect("expected ANI estimate for uniform query");
        assert!(
            est_ani > prev_ani_uni,
            "uniform ANI not monotonic: {:.2} <= {:.2} at target {:.1}%",
            est_ani,
            prev_ani_uni,
            target_ani
        );
        prev_ani_uni = est_ani;

        let expected_est = 100.0 * (emp_id / 100.0).powf(21.0 / 18.2);
        assert!(
            (est_ani - expected_est).abs() <= 0.6,
            "uniform estimated ANI {:.2}% diverged from analytical {:.2}% at true {:.1}%",
            est_ani,
            expected_est,
            target_ani
        );

        if target_ani <= 95.3 {
            // 95.3% uniform maps to ~94.6% under K_EFF_DNA21=18.2, abstaining from ani_screen.
            assert_ne!(
                res.classification_method, "ani_screen",
                "uniform {:.1}% expected to abstain (est={:.2}%)",
                target_ani, est_ani
            );
        } else {
            // 96.0% uniform maps to ~95.4%, passing 95.0% radius.
            assert_eq!(
                res.classification_method, "ani_screen",
                "uniform {:.1}% expected to pass ani_screen (est={:.2}%)",
                target_ani, est_ani
            );
            assert_eq!(res.classification, tax_ref);
        }
    }
}

#[test]
fn test_pplacer_taxonomy_na_by_default_compat_opt_in_and_red_warning() {
    use gtdb_place_rs::r232::classify_genome_r232;

    let dna_ref = random_dna(600_000, 3101);
    let prots_ref = random_proteins(120, 280, 3102);
    let tax_ref = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Klebsiella;s__Klebsiella pneumoniae";

    // v1 DB checks (Tier 1 & Tier 2)
    let v1_db = GtdbDatabase::build(
        31,
        100,
        5,
        vec![build_ref("ref_kp", tax_ref, dna_ref.clone(), &prots_ref, 100, 5)],
    );
    let q_t1 = vec![FastaRecord {
        id: "q_t1".to_string(),
        seq: mutate_dna(&dna_ref, 0.02, 3103),
    }];
    let q_t2_dna = vec![FastaRecord {
        id: "q_t2".to_string(),
        seq: random_dna(400_000, 3104),
    }];
    let q_t2_prots = mutate_proteins(&prots_ref, 0.20, 3105);

    let default_cfg = ClassifyConfig::default();
    let mut compat_cfg = ClassifyConfig::default();
    compat_cfg.compat_pplacer_col = true;

    let v1_t1 = classify_genome(&v1_db, "m1", &q_t1, Some(&prots_ref), &default_cfg);
    assert_eq!(v1_t1.pplacer_taxonomy, "N/A");
    assert_eq!(v1_t1.red_value, "N/A");
    assert!(!v1_t1.warnings.contains(RED_AAI_WARNING));

    let v1_t2 = classify_genome(&v1_db, "m2", &q_t2_dna, Some(&q_t2_prots), &default_cfg);
    assert_eq!(v1_t2.pplacer_taxonomy, "N/A");
    assert_ne!(v1_t2.red_value, "N/A");
    assert!(v1_t2.warnings.contains(RED_AAI_WARNING));

    let v1_t2_compat = classify_genome(&v1_db, "m2", &q_t2_dna, Some(&q_t2_prots), &compat_cfg);
    assert_eq!(v1_t2_compat.pplacer_taxonomy, v1_t2_compat.classification);
    assert!(v1_t2_compat.warnings.contains(RED_AAI_WARNING));

    // v2 r232 DB checks (Stage 1 & Stage 2)
    let r232_db = make_synthetic_r232_db(
        &[("RS_GCF_KP.1", tax_ref, 95.0, dna_ref.clone(), prots_ref.clone())],
        &[],
        1,
        10,
        5,
    );

    let v2_s1 = classify_genome_r232(&r232_db, "m3", &q_t1, Some(&prots_ref), &default_cfg);
    assert_eq!(v2_s1.classification_method, "ani_screen");
    assert_eq!(v2_s1.pplacer_taxonomy, "N/A");
    assert_eq!(v2_s1.red_value, "N/A");
    assert!(!v2_s1.warnings.contains(RED_AAI_WARNING));

    let v2_s2 = classify_genome_r232(&r232_db, "m4", &q_t2_dna, Some(&q_t2_prots), &default_cfg);
    assert_eq!(v2_s2.pplacer_taxonomy, "N/A");
    assert_ne!(v2_s2.red_value, "N/A");
    assert!(v2_s2.warnings.contains(RED_AAI_WARNING));

    let v2_s2_compat = classify_genome_r232(&r232_db, "m4", &q_t2_dna, Some(&q_t2_prots), &compat_cfg);
    assert_eq!(v2_s2_compat.pplacer_taxonomy, v2_s2_compat.classification);
    assert!(v2_s2_compat.warnings.contains(RED_AAI_WARNING));

    // CLI end-to-end check for default vs --compat-pplacer-col.
    let base_dir = std::env::temp_dir().join(format!("gtdb_place_compat_{}", std::process::id()));
    let _ = fs::remove_dir_all(&base_dir);
    let q_dir = base_dir.join("queries");
    let p_dir = base_dir.join("prots");
    let out_def = base_dir.join("out_def");
    let out_cmp = base_dir.join("out_cmp");
    fs::create_dir_all(&q_dir).unwrap();
    fs::create_dir_all(&p_dir).unwrap();

    let db_path = base_dir.join("mini.gtdb232");
    r232_db.save(&db_path).unwrap();
    fs::write(
        q_dir.join("novel_bin.fa"),
        format!(">c1\n{}\n", String::from_utf8(q_t2_dna[0].seq.clone()).unwrap()),
    )
    .unwrap();
    let mut faa = String::new();
    for p in &q_t2_prots {
        faa.push_str(&format!(">{}\n{}\n", p.id, String::from_utf8(p.seq.clone()).unwrap()));
    }
    fs::write(p_dir.join("novel_bin.faa"), faa).unwrap();

    let bin = env!("CARGO_BIN_EXE_gtdb-place-rs");
    for (extra, out_d) in [(&[][..], &out_def), (&["--compat-pplacer-col"][..], &out_cmp)] {
        let mut cmd = std::process::Command::new(bin);
        cmd.args([
            "classify",
            "--db",
            db_path.to_str().unwrap(),
            "--genome-dir",
            q_dir.to_str().unwrap(),
            "--proteins-dir",
            p_dir.to_str().unwrap(),
            "--out-dir",
            out_d.to_str().unwrap(),
            "--threads",
            "1",
        ]);
        cmd.args(extra);
        let status = cmd.status().expect("run gtdb-place-rs classify");
        assert!(status.success());
    }

    let def_tsv = fs::read_to_string(out_def.join("gtdbtk_taxonomy.tsv")).unwrap();
    let def_cols: Vec<&str> = def_tsv.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(def_cols[12], "N/A");
    assert!(def_cols[19].contains(RED_AAI_WARNING));

    let cmp_tsv = fs::read_to_string(out_cmp.join("gtdbtk_taxonomy.tsv")).unwrap();
    let cmp_cols: Vec<&str> = cmp_tsv.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(cmp_cols[12], cmp_cols[1]);
    assert!(cmp_cols[19].contains(RED_AAI_WARNING));

    let _ = fs::remove_dir_all(&base_dir);
}
