//! Unit tests for `quickclade-rs`: offline/zero-network audit, `.qcdb` roundtrip,
//! composition RC invariance, novel-species composition classification, SSU boost & domain override,
//! shortlist acceleration, and intra-bin contamination detection.

use std::fs;
use std::path::PathBuf;

use crate::classify::{
    check_bin_consistency, classify_sequences, run_classify, write_consistency_tsv, ClassifyConfig,
    ClassifyMode,
};
use crate::db::{
    build_db, load_dir_with_taxonomy, parse_taxonomy, BuildEntry, QuickCladeDb,
};
use crate::fastx::{read_all_records, SeqRecord};
use crate::sketch::{
    containment_to_ani, finalize_sketch_u64, sketch_dna_25mers_into, DEFAULT_SCALE,
};
use crate::spectra::{comp_distance, revcomp, SpectrumCounter};
use crate::ssu::{extract_ssu_from_contig, SsuDomain};

/// Deterministic LCG PRNG for reproducible synthetic genomes.
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0
    }
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

/// Generate a synthetic genome with a clade-specific 1st-order Markov dinucleotide transition matrix.
fn gen_markov_dna(len: usize, probs: &[[f64; 4]; 4], seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut rng = Rng::new(seed);
    let mut seq = Vec::with_capacity(len);
    let mut prev = (rng.next_u64() % 4) as usize;
    seq.push(BASES[prev]);
    for _ in 1..len {
        let u = rng.next_f64();
        let row = &probs[prev];
        let mut acc = 0.0;
        let mut chosen = 3;
        for b in 0..4 {
            acc += row[b];
            if u <= acc {
                chosen = b;
                break;
            }
        }
        seq.push(BASES[chosen]);
        prev = chosen;
    }
    seq
}

/// Mutate a DNA sequence at rate `p` (substitutions only).
fn mutate_dna(seq: &[u8], rate: f64, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut rng = Rng::new(seed);
    let mut out = seq.to_vec();
    for b in &mut out {
        if rng.next_f64() < rate {
            let alt = BASES[(rng.next_u64() % 4) as usize];
            if alt != *b {
                *b = alt;
            }
        }
    }
    out
}

/// Synthesize a realistic 16S or 18S SSU gene carrying canonical conserved motifs at model positions.
fn synth_ssu_gene(domain: SsuDomain, seed: u64) -> Vec<u8> {
    let probs = [[0.25; 4]; 4];
    let mut seq = gen_markov_dna(1850, &probs, seed);
    let motifs: &[(usize, &[u8])] = match domain {
        SsuDomain::Bacteria => &[
            (48, b"TAACACATGCAAGTCG"),
            (338, b"CTACGGGAGGCAGCAG"),
            (504, b"GTGCCAGCAGCCGCGG"),
            (770, b"AACAGGATTAGATACC"),
            (896, b"AAACTCAAAGGAATTG"),
            (1054, b"TCAGCTCGTGTCGTGA"),
            (1383, b"TACACACCGCCCGTCA"),
            (1482, b"AAGTCGTAACAAGGTA"),
        ],
        SsuDomain::Archaea => &[
            (41, b"GATTAGCCATGCACGA"),
            (318, b"GGCCCTACGGGGCACA"),
            (459, b"AGCCGCCGCGGTAAUA"),
            (725, b"GGATTAGATACCCGGG"),
            (851, b"AAACTTAAAGGAATTG"),
            (1338, b"GCACACAGCGCCCGTC"),
            (1429, b"AAGTCGTAACAAGGTA"),
        ],
        SsuDomain::Eukaryota => &[
            (65, b"AAACTGCGAATGGCTC"),
            (356, b"GGGTTCGATTCCGGAG"),
            (401, b"GGAAGGCAGCAGGCGC"),
            (554, b"CCGCGGTAATTCCAGC"),
            (953, b"ATCAAGAACGAAAGTT"),
            (1111, b"TGAAACTTAAAGGAAT"),
            (1161, b"GGCTTAATTTGACTCA"),
            (1261, b"CGTTCTTAGTTGGTGG"),
            (1617, b"TTGTACACACCGCCCG"),
        ],
        SsuDomain::None => &[],
    };
    for &(pos, m) in motifs {
        let end = (pos + m.len()).min(seq.len());
        for (k, &b) in m[..(end - pos)].iter().enumerate() {
            seq[pos + k] = if b == b'U' { b'T' } else { b };
        }
    }
    seq
}

fn write_fasta(path: &PathBuf, records: &[(&str, &[u8])]) {
    let mut buf = String::new();
    for (id, seq) in records {
        buf.push('>');
        buf.push_str(id);
        buf.push('\n');
        buf.push_str(std::str::from_utf8(seq).unwrap());
        buf.push('\n');
    }
    fs::write(path, buf).unwrap();
}

#[test]
fn test_strictly_zero_network_code_and_zero_deps() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let cargo_toml = fs::read_to_string(manifest_dir.join("Cargo.toml")).unwrap();
    // Verify [dependencies] section has zero external crate dependencies.
    let deps_block = cargo_toml
        .split("[dependencies]")
        .nth(1)
        .unwrap()
        .split('[')
        .next()
        .unwrap();
    for line in deps_block.lines() {
        let t = line.trim();
        assert!(
            t.is_empty() || t.starts_with('#'),
            "unexpected external dependency in Cargo.toml: {t}"
        );
    }

    // Verify zero network/socket/HTTP code in all non-test source files.
    let forbidden = [
        "std::net",
        "TcpStream",
        "UdpSocket",
        "TcpListener",
        "ToSocketAddrs",
        "http://",
        "https://",
        "reqwest",
        "ureq",
    ];
    let src_dir = manifest_dir.join("src");
    for entry in fs::read_dir(&src_dir).unwrap() {
        let p = entry.unwrap().path();
        if p.extension().and_then(|s| s.to_str()) != Some("rs") {
            continue;
        }
        if p.file_name().and_then(|s| s.to_str()) == Some("tests.rs") {
            continue;
        }
        let body = fs::read_to_string(&p).unwrap();
        for tok in forbidden {
            assert!(
                !body.contains(tok),
                "forbidden network symbol '{tok}' found in {}",
                p.display()
            );
        }
    }
}

#[test]
fn test_spectra_reverse_complement_invariance() {
    let probs = [
        [0.42, 0.18, 0.25, 0.15],
        [0.15, 0.35, 0.10, 0.40],
        [0.30, 0.20, 0.35, 0.15],
        [0.20, 0.28, 0.22, 0.30],
    ];
    let seq = gen_markov_dna(40_000, &probs, 101);
    let rc = revcomp(&seq);

    let mut c1 = SpectrumCounter::new();
    c1.accumulate(&seq);
    let s1 = c1.finalize();

    let mut c2 = SpectrumCounter::new();
    c2.accumulate(&rc);
    let s2 = c2.finalize();

    assert!((s1.gc - s2.gc).abs() < 1e-7);
    for i in 0..s1.k2.len() {
        assert!((s1.k2[i] - s2.k2[i]).abs() < 1e-7);
    }
    for i in 0..s1.k3.len() {
        assert!((s1.k3[i] - s2.k3[i]).abs() < 1e-7);
    }
    for i in 0..s1.k4.len() {
        assert!((s1.k4[i] - s2.k4[i]).abs() < 1e-7);
    }
    for i in 0..s1.k5.len() {
        assert!((s1.k5[i] - s2.k5[i]).abs() < 1e-7);
    }
    let d = comp_distance(&s1, &s2, seq.len() as u64);
    assert!(d.total < 1e-6, "RC composition distance should be ~0, got {}", d.total);
}

#[test]
fn test_sketch_25mer_rc_invariance_and_ani() {
    let probs = [[0.25; 4]; 4];
    let seq = gen_markov_dna(200_000, &probs, 202);
    let rc = revcomp(&seq);

    let mut h_fwd = Vec::new();
    sketch_dna_25mers_into(&seq, DEFAULT_SCALE, &mut h_fwd);
    finalize_sketch_u64(&mut h_fwd);

    let mut h_rc = Vec::new();
    sketch_dna_25mers_into(&rc, DEFAULT_SCALE, &mut h_rc);
    finalize_sketch_u64(&mut h_rc);

    assert_eq!(h_fwd, h_rc, "25-mer FracMinHash sketch must be RC-invariant");
    assert!(h_fwd.len() > 250, "expected ~400 hashes at scale=500");

    // 3% substitution rate -> expected ANI ~97%.
    let mut_seq = mutate_dna(&seq, 0.03, 203);
    let mut h_mut = Vec::new();
    sketch_dna_25mers_into(&mut_seq, DEFAULT_SCALE, &mut h_mut);
    finalize_sketch_u64(&mut h_mut);

    let mut shared = 0u32;
    for h in &h_mut {
        if h_fwd.binary_search(h).is_ok() {
            shared += 1;
        }
    }
    let ani = containment_to_ani(shared, h_mut.len(), 25);
    assert!(
        (0.955..=0.985).contains(&ani),
        "expected ~97% ANI on 3% mutated genome, got {:.4}",
        ani
    );
}

#[test]
fn test_qcdb_build_save_load_roundtrip() {
    let tmp = std::env::temp_dir().join("quickclade_test_roundtrip");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let p_a = [[0.40, 0.15, 0.15, 0.30]; 4];
    let p_b = [[0.15, 0.35, 0.35, 0.15]; 4];
    let mut g_a = gen_markov_dna(60_000, &p_a, 11);
    g_a.extend_from_slice(&synth_ssu_gene(SsuDomain::Bacteria, 12));
    let mut g_b = gen_markov_dna(60_000, &p_b, 13);
    g_b.extend_from_slice(&synth_ssu_gene(SsuDomain::Eukaryota, 14));

    let fa_a = tmp.join("ref_a.fa");
    let fa_b = tmp.join("ref_b.fa");
    write_fasta(&fa_a, &[("c1", &g_a)]);
    write_fasta(&fa_b, &[("c1", &g_b)]);

    let entries = vec![
        BuildEntry {
            genome_id: "RefA".to_string(),
            fasta_path: fa_a,
            taxonomy: "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus alpha".to_string(),
        },
        BuildEntry {
            genome_id: "RefB".to_string(),
            fasta_path: fa_b,
            taxonomy: "d__Eukaryota;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Saccharomyces;s__Saccharomyces beta".to_string(),
        },
    ];

    let db = build_db(&entries, DEFAULT_SCALE, 2).unwrap();
    let db_path = tmp.join("test.qcdb");
    db.save(&db_path).unwrap();
    let loaded = QuickCladeDb::load(&db_path).unwrap();

    assert_eq!(db.refs.len(), loaded.refs.len());
    assert_eq!(db.centroids.len(), loaded.centroids.len());
    assert_eq!(db.dna_index.keys, loaded.dna_index.keys);
    assert_eq!(db.dna_index.postings, loaded.dna_index.postings);
    assert_eq!(db.ssu_index.keys, loaded.ssu_index.keys);
    assert_eq!(db.ssu_index.postings, loaded.ssu_index.postings);
    assert_eq!(loaded.refs[0].ssu_domain, SsuDomain::Bacteria);
    assert_eq!(loaded.refs[1].ssu_domain, SsuDomain::Eukaryota);
    assert!(loaded.ssu_index.keys.len() > 2000);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_novel_species_composition_classification_zero_25mer_overlap() {
    let tmp = std::env::temp_dir().join("quickclade_test_novel_comp");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    // Three distinct clades with characteristic dinucleotide Markov signatures.
    let p_bac1 = [
        [0.42, 0.14, 0.16, 0.28],
        [0.32, 0.18, 0.12, 0.38],
        [0.36, 0.16, 0.18, 0.30],
        [0.38, 0.14, 0.16, 0.32],
    ];
    let p_bac2 = [
        [0.14, 0.34, 0.38, 0.14],
        [0.18, 0.30, 0.36, 0.16],
        [0.12, 0.38, 0.32, 0.18],
        [0.16, 0.36, 0.34, 0.14],
    ];
    let p_euk = [
        [0.30, 0.20, 0.18, 0.32],
        [0.28, 0.26, 0.06, 0.40], // strong CpG depletion typical of eukaryotic genomes
        [0.26, 0.24, 0.24, 0.26],
        [0.30, 0.22, 0.22, 0.26],
    ];

    let fa1 = tmp.join("g1.fa");
    let fa2 = tmp.join("g2.fa");
    let fa3 = tmp.join("g3.fa");
    write_fasta(&fa1, &[("c1", &gen_markov_dna(120_000, &p_bac1, 301))]);
    write_fasta(&fa2, &[("c1", &gen_markov_dna(120_000, &p_bac2, 302))]);
    write_fasta(&fa3, &[("c1", &gen_markov_dna(120_000, &p_euk, 303))]);

    let entries = vec![
        BuildEntry {
            genome_id: "BacAT".to_string(),
            fasta_path: fa1,
            taxonomy: "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus one".to_string(),
        },
        BuildEntry {
            genome_id: "BacGC".to_string(),
            fasta_path: fa2,
            taxonomy: "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Actinomycetales;f__Bifidobacteriaceae;g__Bifidobacterium;s__Bifidobacterium two".to_string(),
        },
        BuildEntry {
            genome_id: "EukCpG".to_string(),
            fasta_path: fa3,
            taxonomy: "d__Eukaryota;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Saccharomyces;s__Saccharomyces three".to_string(),
        },
    ];
    let db = build_db(&entries, DEFAULT_SCALE, 2).unwrap();

    // Generate a completely independent novel genome from the `p_bac1` Markov model (0 shared 25-mers!).
    let novel_query = gen_markov_dna(50_000, &p_bac1, 9999);
    let cfg = ClassifyConfig {
        mode: ClassifyMode::Bin,
        ..ClassifyConfig::default()
    };
    let res = classify_sequences(&db, "novel_bac1", &[novel_query.as_slice()], &cfg);

    assert_eq!(res.sketch_hits, 0, "independent novel genome must have 0 25-mer overlap");
    assert_eq!(res.method, "comp_only");
    assert_eq!(res.nearest_ref_id, "BacAT");
    assert_eq!(res.assigned_ranks[0], "d__Bacteria");
    assert_eq!(res.assigned_ranks[4], "f__Bacillaceae");
    assert_eq!(res.assigned_ranks[5], "g__Bacillus");
    // Confidence must be monotonic from domain to species.
    for r in 1..7 {
        assert!(
            res.conf[r] <= res.conf[r - 1] + 1e-6,
            "non-monotonic conf at rank {r}: {:?}",
            res.conf
        );
    }

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_ssu_extraction_boost_and_missing_domain_override() {
    let tmp = std::env::temp_dir().join("quickclade_test_ssu");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let ssu_bac = synth_ssu_gene(SsuDomain::Bacteria, 401);
    let ssu_arc = synth_ssu_gene(SsuDomain::Archaea, 402);
    let ssu_euk = synth_ssu_gene(SsuDomain::Eukaryota, 403);

    // Check dual-strand extraction on all three domains.
    let e_bac = extract_ssu_from_contig(&ssu_bac);
    assert_eq!(e_bac.len(), 1);
    assert_eq!(e_bac[0].domain, SsuDomain::Bacteria);

    let e_arc_rc = extract_ssu_from_contig(&revcomp(&ssu_arc));
    assert_eq!(e_arc_rc.len(), 1);
    assert_eq!(e_arc_rc[0].domain, SsuDomain::Archaea);
    assert_eq!(e_arc_rc[0].strand, '-');

    let e_euk = extract_ssu_from_contig(&ssu_euk);
    assert_eq!(e_euk.len(), 1);
    assert_eq!(e_euk[0].domain, SsuDomain::Eukaryota);

    // Build a Bacteria-only DB containing ssu_bac.
    let p_flat = [[0.25; 4]; 4];
    let mut ref_bac = gen_markov_dna(40_000, &p_flat, 410);
    ref_bac.extend_from_slice(&ssu_bac);
    let fa_bac = tmp.join("bac.fa");
    write_fasta(&fa_bac, &[("c1", &ref_bac)]);

    let entries = vec![BuildEntry {
        genome_id: "BacRef".to_string(),
        fasta_path: fa_bac,
        taxonomy: "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli".to_string(),
    }];
    let db = build_db(&entries, DEFAULT_SCALE, 2).unwrap();

    // Case 1: Novel contig with divergent DNA background + conserved 16S -> SSU boosts family without false species call.
    let mut q_ssu_boost = gen_markov_dna(20_000, &[[0.15, 0.35, 0.35, 0.15]; 4], 420);
    q_ssu_boost.extend_from_slice(&mutate_dna(&ssu_bac, 0.015, 421));
    let cfg = ClassifyConfig {
        mode: ClassifyMode::Contig,
        ..ClassifyConfig::default()
    };
    let r_boost = classify_sequences(&db, "q_boost", &[q_ssu_boost.as_slice()], &cfg);
    assert_eq!(r_boost.ssu_gene, "16S_bac");
    assert!(r_boost.ssu_id >= 0.96, "expected high SSU id, got {}", r_boost.ssu_id);
    assert_eq!(r_boost.assigned_ranks[4], "f__Enterobacteriaceae");
    assert!(r_boost.conf[4] >= 0.65, "expected SSU family confidence >= 0.65, got {}", r_boost.conf[4]);
    assert!(r_boost.conf[6] < 0.50, "discordant composition must block false species call");

    // Case 2: Archaeal genome queried against Bacteria-only DB -> zero-DB SSU overrides to d__Archaea!
    let mut q_arc = gen_markov_dna(30_000, &p_flat, 430);
    q_arc.extend_from_slice(&ssu_arc);
    let r_arc = classify_sequences(&db, "q_arc", &[q_arc.as_slice()], &cfg);
    assert_eq!(r_arc.method, "ssu_domain_only");
    assert_eq!(r_arc.assigned_ranks[0], "d__Archaea");
    assert_eq!(r_arc.assigned_rank, "d");
    assert!(r_arc.conf[0] >= 0.90);
    assert_eq!(r_arc.conf[1], 0.0);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_intra_bin_contamination_detection_chimeric_vs_pure() {
    let tmp = std::env::temp_dir().join("quickclade_test_bin_contam");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let p_fam1 = [
        [0.42, 0.14, 0.14, 0.30],
        [0.34, 0.16, 0.14, 0.36],
        [0.36, 0.14, 0.16, 0.34],
        [0.38, 0.14, 0.16, 0.32],
    ];
    let p_fam2 = [
        [0.14, 0.36, 0.36, 0.14],
        [0.16, 0.34, 0.34, 0.16],
        [0.14, 0.38, 0.34, 0.14],
        [0.16, 0.34, 0.36, 0.14],
    ];

    let g1 = gen_markov_dna(120_000, &p_fam1, 501);
    let g2 = gen_markov_dna(120_000, &p_fam2, 502);
    let fa1 = tmp.join("fam1.fa");
    let fa2 = tmp.join("fam2.fa");
    write_fasta(&fa1, &[("r1", &g1)]);
    write_fasta(&fa2, &[("r2", &g2)]);

    let entries = vec![
        BuildEntry {
            genome_id: "Fam1Ref".to_string(),
            fasta_path: fa1,
            taxonomy: "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Lactobacillus;s__Lactobacillus sp1".to_string(),
        },
        BuildEntry {
            genome_id: "Fam2Ref".to_string(),
            fasta_path: fa2,
            taxonomy: "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas;s__Pseudomonas sp2".to_string(),
        },
    ];
    let db = build_db(&entries, DEFAULT_SCALE, 2).unwrap();

    let cfg = ClassifyConfig {
        mode: ClassifyMode::Bin,
        check_bin_consistency: true,
        min_contig_len: 2000,
        ..ClassifyConfig::default()
    };

    // Pure bin: 6 contigs all from Fam1 -> 0 FP!
    let pure_recs: Vec<SeqRecord> = (0..6)
        .map(|i| SeqRecord {
            id: format!("pure_c{i}"),
            seq: g1[i * 15_000..(i + 1) * 15_000].to_vec(),
        })
        .collect();
    let pure_slices: Vec<&[u8]> = pure_recs.iter().map(|r| r.seq.as_slice()).collect();
    let pure_bin_res = classify_sequences(&db, "pure_bin", &pure_slices, &cfg);
    let pure_audit = check_bin_consistency(&db, "pure_bin", &pure_recs, &pure_bin_res, &cfg);
    assert_eq!(pure_audit.status, "CLEAN", "pure bin must have 0 FP");
    assert_eq!(pure_audit.n_conflicting_contigs, 0);
    assert!((pure_audit.dominant_family_bp_frac - 1.0).abs() < 1e-4);

    // Chimeric bin: 5 contigs from Fam1 + 2 foreign contigs from Fam2 -> 100% detected!
    let mut chim_recs = pure_recs[..5].to_vec();
    chim_recs.push(SeqRecord {
        id: "foreign_c1".to_string(),
        seq: g2[0..15_000].to_vec(),
    });
    chim_recs.push(SeqRecord {
        id: "foreign_c2".to_string(),
        seq: g2[15_000..30_000].to_vec(),
    });
    let chim_slices: Vec<&[u8]> = chim_recs.iter().map(|r| r.seq.as_slice()).collect();
    let chim_bin_res = classify_sequences(&db, "chimeric_bin", &chim_slices, &cfg);
    let chim_audit = check_bin_consistency(&db, "chimeric_bin", &chim_recs, &chim_bin_res, &cfg);
    assert_eq!(chim_audit.status, "CONTAMINATED");
    assert_eq!(chim_audit.n_conflicting_contigs, 2);
    assert!(chim_audit.dominant_family_bp_frac < 0.75);
    assert!(chim_audit.contaminant_families.contains("f__Pseudomonadaceae"));
    assert!(chim_audit.contaminant_phyla.contains("p__Pseudomonadota"));

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_gc_prefilter_and_shortlist_on_many_refs() {
    let tmp = std::env::temp_dir().join("quickclade_test_shortlist");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    // Build 80 references spanning GC 25%..75% to exercise GC pre-filter + 4-mer shortlist.
    let mut entries = Vec::new();
    let mut target_seq = Vec::new();
    for idx in 0..80usize {
        let gc = 0.25 + 0.50 * (idx as f64 / 79.0);
        let at = 1.0 - gc;
        let row = [at * 0.5, gc * 0.5, gc * 0.5, at * 0.5];
        let seq = gen_markov_dna(15_000, &[row; 4], 700 + idx as u64);
        if idx == 42 {
            target_seq = seq.clone();
        }
        let fa = tmp.join(format!("r{idx}.fa"));
        write_fasta(&fa, &[("c1", &seq)]);
        entries.push(BuildEntry {
            genome_id: format!("Ref_{idx}"),
            fasta_path: fa,
            taxonomy: format!("d__Bacteria;p__P{idx};c__C{idx};o__O{idx};f__F{idx};g__G{idx};s__S{idx}"),
        });
    }
    let db = build_db(&entries, DEFAULT_SCALE, 2).unwrap();

    // Query with --no-sketch and shortlist=16 to strictly test GC pre-filter + 4-mer shortlist.
    let cfg = ClassifyConfig {
        mode: ClassifyMode::Bin,
        shortlist: 16,
        use_sketch: false,
        use_ssu: false,
        ..ClassifyConfig::default()
    };
    let res = classify_sequences(&db, "q42", &[target_seq.as_slice()], &cfg);
    assert_eq!(res.nearest_ref_id, "Ref_42");
    assert!(res.comp_dist < 1e-4);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_rrna_operon_does_not_trigger_false_species_call() {
    let tmp = std::env::temp_dir().join("quickclade_test_rrna_operon_guard");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let p_g1 = [
        [0.42, 0.14, 0.14, 0.30],
        [0.34, 0.16, 0.14, 0.36],
        [0.36, 0.14, 0.16, 0.34],
        [0.38, 0.14, 0.16, 0.32],
    ];
    let p_g4 = [
        [0.14, 0.36, 0.36, 0.14],
        [0.16, 0.34, 0.34, 0.16],
        [0.14, 0.38, 0.34, 0.14],
        [0.16, 0.34, 0.36, 0.14],
    ];

    // Construct a 5 kb bacterial rRNA operon: 16S (1850 bp) + ITS (450 bp) + 23S (2900 bp).
    let ssu_16s = synth_ssu_gene(SsuDomain::Bacteria, 811);
    let its_23s = gen_markov_dna(3350, &[[0.25; 4]; 4], 812);
    let mut operon = Vec::with_capacity(ssu_16s.len() + its_23s.len());
    operon.extend_from_slice(&ssu_16s);
    operon.extend_from_slice(&its_23s);

    let mut ref_g1 = gen_markov_dna(80_000, &p_g1, 801);
    ref_g1.extend_from_slice(&operon);
    let ref_g4 = gen_markov_dna(80_000, &p_g4, 804);

    let fa1 = tmp.join("g1.fa");
    let fa4 = tmp.join("g4.fa");
    write_fasta(&fa1, &[("c1", &ref_g1)]);
    write_fasta(&fa4, &[("c1", &ref_g4)]);

    let entries = vec![
        BuildEntry {
            genome_id: "G1a".to_string(),
            fasta_path: fa1,
            taxonomy: "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 a".to_string(),
        },
        BuildEntry {
            genome_id: "G4a".to_string(),
            fasta_path: fa4,
            taxonomy: "d__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G4;s__G4 a".to_string(),
        },
    ];
    let db = build_db(&entries, DEFAULT_SCALE, 2).unwrap();
    let cfg = ClassifyConfig {
        mode: ClassifyMode::Contig,
        ..ClassifyConfig::default()
    };

    // Case A: 7 kb contig = 1 kb random flank + 3%-diverged operon + 1 kb random flank.
    let mut q_div3 = gen_markov_dna(1000, &[[0.25; 4]; 4], 820);
    q_div3.extend_from_slice(&mutate_dna(&operon, 0.03, 821));
    q_div3.extend_from_slice(&gen_markov_dna(1000, &[[0.25; 4]; 4], 822));
    let r_div3 = classify_sequences(&db, "q_div3", &[q_div3.as_slice()], &cfg);
    assert_eq!(r_div3.sketch_hits, 0, "operon 25-mers must be excluded from sketch");
    assert_eq!(
        r_div3.assigned_ranks[6], "s__",
        "3%-diverged rRNA operon contig must not get species call (got {}, conf_s={})",
        r_div3.assigned_taxonomy,
        r_div3.conf[6]
    );
    assert!(r_div3.conf[6] < 0.50);

    // Case B: 13.8 kb contig = 8.6 kb unrelated genus G4 + identical G1 operon (both + and - strands).
    for (tag, op_seq) in [("fwd", operon.clone()), ("rev", revcomp(&operon))] {
        let mut q_novel = gen_markov_dna(8600, &p_g4, 830);
        q_novel.extend_from_slice(&op_seq);
        let r_nov = classify_sequences(&db, tag, &[q_novel.as_slice()], &cfg);
        assert_eq!(
            r_nov.sketch_hits, 0,
            "operon ({tag}) 25-mers must not anchor unrelated genus contig"
        );
        assert_ne!(
            r_nov.assigned_ranks[6], "s__G1 a",
            "unrelated genus carrying identical rRNA operon ({tag}) must not be assigned s__G1 a"
        );
        assert!(r_nov.conf[6] < 0.50);
    }

    // Case C: Genuine non-operon 15 kb contig from G1a still gets species call via 25-mer sketch.
    let r_true = classify_sequences(&db, "q_true_g1", &[&ref_g1[0..15_000]], &cfg);
    assert_eq!(r_true.assigned_ranks[6], "s__G1 a");
    assert!(r_true.sketch_hits >= 10);
    assert!(r_true.conf[6] >= 0.70);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_parse_taxonomy_missing_ranks_and_unmatched_genomes() {
    let parsed = parse_taxonomy("d__Bacteria;c__C1;o__O1;f__F2;g__G3;s__G3 a");
    assert_eq!(
        parsed,
        [
            "d__Bacteria",
            "p__",
            "c__C1",
            "o__O1",
            "f__F2",
            "g__G3",
            "s__G3 a",
        ]
    );

    let parsed_k = parse_taxonomy("k__Archaea;p__Halobacteriota;s__Halo sp;t__strain1");
    assert_eq!(parsed_k[0], "d__Archaea");
    assert_eq!(parsed_k[1], "p__Halobacteriota");
    assert_eq!(parsed_k[2], "c__");
    assert_eq!(parsed_k[6], "s__Halo sp");

    let parsed_pos = parse_taxonomy("Bacteria;Bacillota;Bacilli");
    assert_eq!(parsed_pos[0], "d__Bacteria");
    assert_eq!(parsed_pos[1], "p__Bacillota");
    assert_eq!(parsed_pos[2], "c__Bacilli");
    assert_eq!(parsed_pos[3], "o__");

    // Verify GTDB/NCBI filename matching and strict unmatched rejection.
    let tmp = std::env::temp_dir().join("quickclade_test_dir_tax");
    let _ = fs::remove_dir_all(&tmp);
    let gdir = tmp.join("genomes");
    fs::create_dir_all(&gdir).unwrap();

    let dna = gen_markov_dna(5000, &[[0.25; 4]; 4], 901);
    write_fasta(&gdir.join("GCF_000005845.2_ASM584v2_genomic.fna"), &[("c1", &dna)]);
    write_fasta(&gdir.join("GCF_B_genomic.fna"), &[("c1", &dna)]);

    let tsv = tmp.join("tax.tsv");
    fs::write(
        &tsv,
        "# comment line\n\
         genome_id\ttaxonomy\n\
         RS_GCF_000005845.2\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 a\n\
         GCF_B\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G2;s__G2 b\n",
    )
    .unwrap();

    let entries = load_dir_with_taxonomy(gdir.to_str().unwrap(), &tsv, false).unwrap();
    assert_eq!(entries.len(), 2);

    // Add an unmatched genome: must fail when allow_unmatched=false, succeed when true.
    write_fasta(&gdir.join("unmatched_org.fna"), &[("c1", &dna)]);
    assert!(
        load_dir_with_taxonomy(gdir.to_str().unwrap(), &tsv, false).is_err(),
        "expected error when a genome has no taxonomy entry"
    );
    let entries_allow = load_dir_with_taxonomy(gdir.to_str().unwrap(), &tsv, true).unwrap();
    assert_eq!(entries_allow.len(), 2);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_conflicting_aliases_rejected_and_exact_filename_wins() {
    let tmp = std::env::temp_dir().join("quickclade_test_alias_conflict");
    let _ = fs::remove_dir_all(&tmp);
    let gdir = tmp.join("genomes");
    fs::create_dir_all(&gdir).unwrap();

    let dna = gen_markov_dna(4000, &[[0.25; 4]; 4], 911);
    write_fasta(&gdir.join("x_genomic.fa"), &[("c1", &dna)]);

    // Two mapping rows collapsing to alias "x" must fail in both row orders.
    let tsv_ab = tmp.join("alias_ab.tsv");
    fs::write(
        &tsv_ab,
        "x_protein\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__Alpha\n\
         RS_x\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G2;s__Beta\n",
    )
    .unwrap();
    let tsv_ba = tmp.join("alias_ba.tsv");
    fs::write(
        &tsv_ba,
        "RS_x\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G2;s__Beta\n\
         x_protein\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__Alpha\n",
    )
    .unwrap();
    assert!(
        load_dir_with_taxonomy(gdir.to_str().unwrap(), &tsv_ab, false).is_err(),
        "conflicting aliases (order AB) must fail"
    );
    assert!(
        load_dir_with_taxonomy(gdir.to_str().unwrap(), &tsv_ba, false).is_err(),
        "conflicting aliases (order BA) must fail"
    );

    // Literal filename must win over derived alias in both row orders.
    let exact_ab = tmp.join("exact_ab.tsv");
    fs::write(
        &exact_ab,
        "x\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__Alpha\n\
         x_genomic.fa\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G2;s__Beta\n",
    )
    .unwrap();
    let exact_ba = tmp.join("exact_ba.tsv");
    fs::write(
        &exact_ba,
        "x_genomic.fa\td__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G2;s__Beta\n\
         x\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__Alpha\n",
    )
    .unwrap();
    for tsv in [&exact_ab, &exact_ba] {
        let entries = load_dir_with_taxonomy(gdir.to_str().unwrap(), tsv, false).unwrap();
        assert_eq!(entries.len(), 1);
        assert_eq!(entries[0].genome_id, "x_genomic.fa");
        assert!(entries[0].taxonomy.contains("s__Beta"));
    }

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_bin_consistency_unevaluated_when_no_contigs_pass_min_len() {
    let tmp = std::env::temp_dir().join("quickclade_test_unevaluated");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let ref_fa = tmp.join("ref.fa");
    let ref_dna = gen_markov_dna(40_000, &[[0.25; 4]; 4], 921);
    write_fasta(&ref_fa, &[("r1", &ref_dna)]);
    let db = build_db(
        &[BuildEntry {
            genome_id: "Ref1".to_string(),
            fasta_path: ref_fa,
            taxonomy: "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 a".to_string(),
        }],
        DEFAULT_SCALE,
        1,
    )
    .unwrap();

    let tiny_fa = tmp.join("tiny.fa");
    write_fasta(&tiny_fa, &[("short1", b"ACGT")]);
    let cfg = ClassifyConfig {
        mode: ClassifyMode::Bin,
        check_bin_consistency: true,
        min_contig_len: 2000,
        threads: 1,
        ..ClassifyConfig::default()
    };
    let (_res, cons) = run_classify(&db, &[tiny_fa.to_string_lossy().into_owned()], None, &cfg).unwrap();
    assert_eq!(cons.len(), 1);
    assert_eq!(cons[0].n_contigs_evaluated, 0);
    assert_eq!(cons[0].evaluated_bp, 0);
    assert_eq!(cons[0].status, "UNEVALUATED");
    assert!(cons[0].dominant_family_bp_frac.is_nan());
    assert!(cons[0].conflicting_bp_frac.is_nan());

    let cons_tsv = tmp.join("tiny.consistency.tsv");
    write_consistency_tsv(&cons_tsv, &cons).unwrap();
    let txt = fs::read_to_string(&cons_tsv).unwrap();
    let row = txt.lines().nth(1).unwrap();
    let cols: Vec<&str> = row.split('\t').collect();
    assert_eq!(cols[1], "UNEVALUATED");
    assert_eq!(cols[9], "NA");
    assert_eq!(cols[12], "NA");

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_truncated_and_malformed_fastq_rejected() {
    let tmp = std::env::temp_dir().join("quickclade_test_bad_fastq");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let cases = [
        ("missing_plus_and_qual.fq", "@r1\nACGT\n"),
        ("missing_qual.fq", "@r1\nACGT\n+\n"),
        ("missing_seq.fq", "@r1\n"),
        ("bad_separator.fq", "@r1\nACGT\n-\nIIII\n"),
        ("mismatched_qual_len.fq", "@r1\nACGT\n+\nIII\n"),
    ];
    for (name, body) in cases {
        let p = tmp.join(name);
        fs::write(&p, body).unwrap();
        assert!(
            read_all_records(&p).is_err(),
            "malformed/truncated FASTQ '{name}' must return an error"
        );
    }

    let ok_fq = tmp.join("good.fq");
    fs::write(&ok_fq, "@r1 desc\nACGTACGT\n+\nIIIIIIII\n").unwrap();
    let recs = read_all_records(&ok_fq).unwrap();
    assert_eq!(recs.len(), 1);
    assert_eq!(recs[0].id, "r1");
    assert_eq!(recs[0].seq, b"ACGTACGT");

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_sketch_tiebreak_prefers_exact_composition_match() {
    let tmp = std::env::temp_dir().join("quickclade_test_sketch_tiebreak");
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    // Exact genome (listed second) vs superset genome containing all of exact's k-mers plus
    // extra divergent sequence (listed first). Both achieve 100% query containment, so tie-breaking
    // must select the exact composition match rather than the earlier-indexed superset.
    let exact_dna = gen_markov_dna(60_000, &[[0.25; 4]; 4], 101);
    let extra_gc = gen_markov_dna(
        40_000,
        &[
            [0.10, 0.40, 0.40, 0.10],
            [0.10, 0.40, 0.40, 0.10],
            [0.10, 0.40, 0.40, 0.10],
            [0.10, 0.40, 0.40, 0.10],
        ],
        202,
    );
    let mut superset_dna = exact_dna.clone();
    superset_dna.extend_from_slice(&extra_gc);

    let sup_fa = tmp.join("superset.fa");
    let exact_fa = tmp.join("exact.fa");
    write_fasta(&sup_fa, &[("s1", &superset_dna)]);
    write_fasta(&exact_fa, &[("e1", &exact_dna)]);

    let db = build_db(
        &[
            BuildEntry {
                genome_id: "SupersetRef".to_string(),
                fasta_path: sup_fa,
                taxonomy: "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__Superset".to_string(),
            },
            BuildEntry {
                genome_id: "ExactRef".to_string(),
                fasta_path: exact_fa,
                taxonomy: "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__Exact".to_string(),
            },
        ],
        DEFAULT_SCALE,
        1,
    )
    .unwrap();

    let cfg = ClassifyConfig {
        mode: ClassifyMode::Bin,
        threads: 1,
        ..ClassifyConfig::default()
    };
    let res = classify_sequences(&db, "query_exact", &[exact_dna.as_slice()], &cfg);
    assert_eq!(res.nearest_ref_id, "ExactRef");
    assert!(res.comp_dist < 1e-5, "expected exact comp_dist, got {}", res.comp_dist);

    let _ = fs::remove_dir_all(&tmp);
}
