//! Unit & integration tests for `busco-euk-rs`.

use std::fs;
use std::path::PathBuf;

use busco_euk_rs::assess::{evaluate_hits, format_busco_notation, MarkerStatus};
use busco_euk_rs::fasta::{
    compute_assembly_stats, read_fasta, FastaRecord, AA_CHARS, ALPH_SIZE,
};
use busco_euk_rs::hmm::{build_profile_from_orthologs, consensus_ascii};
use busco_euk_rs::odb::{build_odb, BuildOdbConfig, EukOdb};
use busco_euk_rs::output::{
    render_busco_svg, write_full_table_tsv, write_summary_json, write_summary_tsv,
};
use busco_euk_rs::search::{
    pairwise_aa_identity, search_genome_spliced, search_proteins, PreparedOdb,
};
use busco_euk_rs::zlib::compress_gzip_bytes;

fn unique_tmp_dir(tag: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!(
        "busco_euk_test_{}_{}_{}",
        tag,
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    fs::create_dir_all(&p).unwrap();
    p
}

/// Deterministic PRNG for reproducible synthetic sequences.
struct Lcg(u64);
impl Lcg {
    fn next_u32(&mut self) -> u32 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 32) as u32
    }
    fn aa_seq(&mut self, len: usize) -> Vec<u8> {
        (0..len)
            .map(|_| AA_CHARS[(self.next_u32() as usize) % ALPH_SIZE])
            .collect()
    }
}

/// Reverse-translates an amino acid sequence into standard-code DNA using GC-controlled codons.
fn reverse_translate(aa: &[u8], high_gc: bool) -> Vec<u8> {
    let mut dna = Vec::with_capacity(aa.len() * 3);
    for &c in aa {
        let codon: &[u8; 3] = match (c, high_gc) {
            (b'A', false) => b"GCT",
            (b'A', true) => b"GCG",
            (b'C', false) => b"TGT",
            (b'C', true) => b"TGC",
            (b'D', false) => b"GAT",
            (b'D', true) => b"GAC",
            (b'E', false) => b"GAA",
            (b'E', true) => b"GAG",
            (b'F', false) => b"TTT",
            (b'F', true) => b"TTC",
            (b'G', false) => b"GGT",
            (b'G', true) => b"GGC",
            (b'H', false) => b"CAT",
            (b'H', true) => b"CAC",
            (b'I', false) => b"ATT",
            (b'I', true) => b"ATC",
            (b'K', false) => b"AAA",
            (b'K', true) => b"AAG",
            (b'L', false) => b"TTA",
            (b'L', true) => b"CTG",
            (b'M', _) => b"ATG",
            (b'N', false) => b"AAT",
            (b'N', true) => b"AAC",
            (b'P', false) => b"CCT",
            (b'P', true) => b"CCG",
            (b'Q', false) => b"CAA",
            (b'Q', true) => b"CAG",
            (b'R', false) => b"AGA",
            (b'R', true) => b"CGC",
            (b'S', false) => b"TCT",
            (b'S', true) => b"AGC",
            (b'T', false) => b"ACT",
            (b'T', true) => b"ACC",
            (b'V', false) => b"GTT",
            (b'V', true) => b"GTG",
            (b'W', _) => b"TGG",
            (b'Y', false) => b"TAT",
            (b'Y', true) => b"TAC",
            _ => b"GCT",
        };
        dna.extend_from_slice(codon);
    }
    dna
}

/// Mutates a fraction of amino acid positions deterministically.
fn mutate_aa(seq: &[u8], frac: f64, rng: &mut Lcg) -> Vec<u8> {
    let mut out = seq.to_vec();
    let n_mut = ((seq.len() as f64) * frac).round() as usize;
    let step = (seq.len() / n_mut.max(1)).max(1);
    let mut changed = 0usize;
    let mut pos = 0usize;
    while changed < n_mut && pos < out.len() {
        let cur = out[pos];
        let mut alt = AA_CHARS[(rng.next_u32() as usize) % ALPH_SIZE];
        if alt == cur {
            alt = if cur == b'A' { b'L' } else { b'A' };
        }
        out[pos] = alt;
        changed += 1;
        pos += step;
    }
    out
}

/// Builds a compact synthetic ODB of `n_markers` distinct 160-aa markers for fast unit tests.
fn synthetic_odb(n_markers: usize) -> (EukOdb, Vec<Vec<u8>>) {
    let mut rng = Lcg(42);
    let mut markers = Vec::with_capacity(n_markers);
    let mut seqs_ascii = Vec::with_capacity(n_markers);
    for i in 0..n_markers {
        let asc = rng.aa_seq(160);
        let idx: Vec<u8> = asc
            .iter()
            .map(|&b| busco_euk_rs::fasta::aa_to_idx(b))
            .collect();
        let prof = build_profile_from_orthologs(
            format!("SYN{:03}", i + 1),
            format!("SYN{:03}", i + 1),
            format!("Synthetic eukaryotic core marker {}", i + 1),
            &[idx],
            Some(90.0),
        );
        seqs_ascii.push(asc);
        markers.push(prof);
    }
    (
        EukOdb {
            name: "synthetic_euk".to_string(),
            version: "0.1.0".to_string(),
            markers,
        },
        seqs_ascii,
    )
}

#[test]
fn test_busco_sdfm_arithmetic_and_notation() {
    let s = format_busco_notation(57, 1, 1, 1, 60);
    assert_eq!(s, "C:96.7%[S:95.0%,D:1.7%],F:1.7%,M:1.7%,n:60");
    let z = format_busco_notation(0, 0, 0, 72, 72);
    assert_eq!(z, "C:0.0%[S:0.0%,D:0.0%],F:0.0%,M:100.0%,n:72");
    let full = format_busco_notation(70, 2, 0, 0, 72);
    assert_eq!(full, "C:100.0%[S:97.2%,D:2.8%],F:0.0%,M:0.0%,n:72");
}

#[test]
fn test_partial_genome_linear_completeness() {
    let (odb, seqs) = synthetic_odb(20);
    let prepared = PreparedOdb::from_odb(&odb);

    // Build 20 contigs (each carrying 1 complete marker gene surrounded by AT-rich flank)
    let mut full_contigs = Vec::new();
    for (i, aa) in seqs.iter().enumerate() {
        let mut dna = b"ATATATATATAAATG".to_vec();
        dna.extend_from_slice(&reverse_translate(aa, false));
        dna.extend_from_slice(b"TAAATATATATAT");
        full_contigs.push(FastaRecord {
            id: format!("contig_{}", i + 1),
            desc: String::new(),
            seq: dna,
        });
    }

    let hits_full = search_genome_spliced(&prepared, &full_contigs, 2);
    let res_full = evaluate_hits(
        "full20",
        "genome",
        &odb,
        &hits_full,
        compute_assembly_stats(&full_contigs, true),
        Some(&full_contigs),
        true,
        0.01,
    );
    assert_eq!(res_full.n_single, 20);
    assert_eq!(res_full.n_missing, 0);
    assert!((res_full.completeness_pct - 100.0).abs() < 1e-6);

    // Delete 50% of contigs -> expect exact 50% completeness
    let half_contigs = &full_contigs[..10];
    let hits_half = search_genome_spliced(&prepared, half_contigs, 2);
    let res_half = evaluate_hits(
        "half10",
        "genome",
        &odb,
        &hits_half,
        compute_assembly_stats(half_contigs, true),
        Some(half_contigs),
        true,
        0.01,
    );
    assert_eq!(res_half.n_single, 10);
    assert_eq!(res_half.n_missing, 10);
    assert!((res_half.completeness_pct - 50.0).abs() < 1e-6);
    assert_eq!(
        res_half.busco_notation,
        "C:50.0%[S:50.0%,D:0.0%],F:0.0%,M:50.0%,n:20"
    );
}

#[test]
fn test_diploid_vs_interspecies_chimera_discriminator() {
    let (odb, seqs) = synthetic_odb(20);
    let prepared = PreparedOdb::from_odb(&odb);
    let mut rng = Lcg(999);

    // 1. Simulated diploid: 98% identical allelic copies on GC-matched contigs
    let mut diploid_prots = Vec::new();
    for (i, aa) in seqs.iter().enumerate() {
        diploid_prots.push(FastaRecord {
            id: format!("hapA_{}", i),
            desc: String::new(),
            seq: aa.clone(),
        });
        let allele_b = mutate_aa(aa, 0.02, &mut rng);
        assert!(pairwise_aa_identity(aa, &allele_b) >= 0.96);
        diploid_prots.push(FastaRecord {
            id: format!("hapB_{}", i),
            desc: String::new(),
            seq: allele_b,
        });
    }
    let dip_hits = search_proteins(&prepared, &diploid_prots, 2, true);
    let dip_res = evaluate_hits(
        "sim_diploid",
        "proteins",
        &odb,
        &dip_hits,
        compute_assembly_stats(&diploid_prots, false),
        None,
        true,
        0.01,
    );
    assert_eq!(dip_res.n_duplicated, 20);
    assert_eq!(dip_res.diploid_flag, "diploid");
    assert!(dip_res.est_contamination_pct < 5.0);
    assert!(dip_res.ploidy.median_dup_aa_identity >= 0.96);

    // 2. Simulated inter-species chimera: ~65% identical foreign copies
    let mut chimera_prots = Vec::new();
    for (i, aa) in seqs.iter().enumerate() {
        chimera_prots.push(FastaRecord {
            id: format!("sp1_{}", i),
            desc: String::new(),
            seq: aa.clone(),
        });
        let foreign = mutate_aa(aa, 0.35, &mut rng);
        let id_val = pairwise_aa_identity(aa, &foreign);
        assert!(id_val < 0.80 && id_val > 0.50);
        chimera_prots.push(FastaRecord {
            id: format!("sp2_{}", i),
            desc: String::new(),
            seq: foreign,
        });
    }
    let chi_hits = search_proteins(&prepared, &chimera_prots, 2, true);
    let chi_res = evaluate_hits(
        "sim_chimera",
        "proteins",
        &odb,
        &chi_hits,
        compute_assembly_stats(&chimera_prots, false),
        None,
        true,
        0.01,
    );
    assert!(chi_res.n_duplicated >= 18);
    assert_eq!(chi_res.diploid_flag, "contaminated");
    assert!(chi_res.est_contamination_pct >= 80.0);
    assert!(chi_res.ploidy.median_dup_aa_identity < 0.85);
}

#[test]
fn test_bacterial_negative_control_zero_completeness() {
    let (odb, _) = synthetic_odb(24);
    let prepared = PreparedOdb::from_odb(&odb);
    let mut rng = Lcg(12345);

    // Generate 200 synthetic non-eukaryotic bacterial-like proteins (200-400 aa)
    let mut bact_prots = Vec::new();
    for i in 0..200 {
        bact_prots.push(FastaRecord {
            id: format!("bact_orf_{}", i),
            desc: String::new(),
            seq: rng.aa_seq(250 + (i % 150)),
        });
    }
    let hits = search_proteins(&prepared, &bact_prots, 2, true);
    let res = evaluate_hits(
        "sim_bacteria",
        "proteins",
        &odb,
        &hits,
        compute_assembly_stats(&bact_prots, false),
        None,
        true,
        0.01,
    );
    assert_eq!(res.n_complete, 0);
    assert_eq!(res.n_fragmented, 0);
    assert_eq!(res.completeness_pct, 0.0);
    assert_eq!(res.domain_call, "Non_Eukarya");
    assert_eq!(res.diploid_flag, "non_eukarya");
}

#[test]
fn test_spliced_multi_exon_gene_recovery_genome_mode() {
    let (odb, seqs) = synthetic_odb(3);
    let prepared = PreparedOdb::from_odb(&odb);
    let aa = &seqs[0]; // 160 aa -> split into 3 exons (55 + 55 + 50 aa) separated by GT..AG introns
    let e1 = reverse_translate(&aa[..55], false);
    let e2 = reverse_translate(&aa[55..110], false);
    let e3 = reverse_translate(&aa[110..], false);

    // Canonical GT..AG introns containing in-frame stop codons (`TAA`/`TAG`) to force splicing
    let intron1 = b"GTAAGTTACTAATGACTAGCTGACTGACTAACTGACTAGCTGACTGATTTTACTAACTTTTTCAG";
    let intron2 = b"GTACGTAGCTAATGACTAGCTGACTGACTAACTGACTAGCTGACTGATTTTACTAACTTTTTCAG";

    let mut contig_dna = b"AAAAAAAAAATG".to_vec();
    contig_dna.extend_from_slice(&e1);
    contig_dna.extend_from_slice(intron1);
    contig_dna.extend_from_slice(&e2);
    contig_dna.extend_from_slice(intron2);
    contig_dna.extend_from_slice(&e3);
    contig_dna.extend_from_slice(b"TAAAAAAAAA");

    let contigs = vec![FastaRecord {
        id: "spliced_contig_1".to_string(),
        desc: String::new(),
        seq: contig_dna,
    }];
    let hits = search_genome_spliced(&prepared, &contigs, 1);
    let res = evaluate_hits(
        "spliced_test",
        "genome",
        &odb,
        &hits,
        compute_assembly_stats(&contigs, true),
        Some(&contigs),
        true,
        0.01,
    );
    assert_eq!(res.n_single, 1);
    assert_eq!(res.rows[0].status, MarkerStatus::CompleteSingle);
    assert!(res.rows[0].aligned_len >= 130);
}

#[test]
fn test_eukodb_save_load_roundtrip() {
    let (odb, _) = synthetic_odb(20);
    assert_eq!(odb.markers.len(), 20);

    let tmp = unique_tmp_dir("roundtrip");
    let out_path = tmp.join("copy.eukodb");
    odb.save(&out_path).unwrap();
    let loaded = EukOdb::load(&out_path).unwrap();
    let _ = fs::remove_dir_all(&tmp);

    assert_eq!(odb.name, loaded.name);
    assert_eq!(odb.version, loaded.version);
    assert_eq!(odb.markers.len(), loaded.markers.len());
    for (a, b) in odb.markers.iter().zip(loaded.markers.iter()) {
        assert_eq!(a.id, b.id);
        assert_eq!(a.length, b.length);
        assert_eq!(a.score_cutoff, b.score_cutoff);
        assert_eq!(a.length_mean, b.length_mean);
        assert_eq!(a.consensus, b.consensus);
        assert_eq!(a.em_lod_q, b.em_lod_q);
        assert_eq!(a.trans_q, b.trans_q);
    }
}

#[test]
fn test_build_odb_from_proteomes_with_neg_calibration() {
    let tmp = unique_tmp_dir("build_prots");
    let mut rng = Lcg(777);

    // 5 shared single-copy eukaryotic proteins + 1 shared prokaryotic protein
    let euk_ancestors: Vec<Vec<u8>> = (0..5).map(|_| rng.aa_seq(150)).collect();
    let prok_shared = rng.aa_seq(150);

    let mut prot_files = Vec::new();
    for g in 0..3 {
        let p = tmp.join(format!("euk_{}.faa", g));
        let mut content = String::new();
        for (k, anc) in euk_ancestors.iter().enumerate() {
            let var = mutate_aa(anc, 0.05, &mut rng);
            content.push_str(&format!(
                ">g{}_m{}\n{}\n",
                g,
                k,
                std::str::from_utf8(&var).unwrap()
            ));
        }
        // Also include the prokaryotic homolog in all 3 eukaryotes
        content.push_str(&format!(
            ">g{}_prok_homolog\n{}\n",
            g,
            std::str::from_utf8(&prok_shared).unwrap()
        ));
        fs::write(&p, content).unwrap();
        prot_files.push(p);
    }

    let neg_file = tmp.join("prok_neg.faa");
    fs::write(
        &neg_file,
        format!(">bact_homolog\n{}\n", std::str::from_utf8(&prok_shared).unwrap()),
    )
    .unwrap();

    let out_odb = tmp.join("built.eukodb");
    let cfg = BuildOdbConfig {
        name: "test_prot_odb".to_string(),
        hmms_path: None,
        scores_cutoff: None,
        lengths_cutoff: None,
        ko_list: None,
        proteomes: prot_files,
        neg_proteomes: Some(neg_file),
        min_presence_frac: 0.8,
        max_markers: 50,
        threads: 2,
        out_path: out_odb.clone(),
    };
    let built = build_odb(&cfg).expect("build-odb from proteomes should succeed");
    assert_eq!(built.markers.len(), 5, "prokaryote-shared marker should be excluded by negative filter");
    assert!(out_odb.exists());
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_gzip_input_transparent_reading() {
    let (odb, seqs) = synthetic_odb(6);
    let prepared = PreparedOdb::from_odb(&odb);
    let tmp = unique_tmp_dir("gzip");

    let mut faa_text = String::new();
    for (i, s) in seqs.iter().enumerate() {
        faa_text.push_str(&format!(">p{}\n{}\n", i, std::str::from_utf8(s).unwrap()));
    }
    let plain_p = tmp.join("prots.faa");
    let gz_p = tmp.join("prots.faa.gz");
    fs::write(&plain_p, &faa_text).unwrap();
    let gz_bytes = compress_gzip_bytes(faa_text.as_bytes(), 6).unwrap();
    fs::write(&gz_p, &gz_bytes).unwrap();

    let recs_plain = read_fasta(&plain_p).unwrap();
    let recs_gz = read_fasta(&gz_p).unwrap();
    let _ = fs::remove_dir_all(&tmp);

    assert_eq!(recs_plain.len(), recs_gz.len());
    let h1 = search_proteins(&prepared, &recs_plain, 2, true);
    let h2 = search_proteins(&prepared, &recs_gz, 2, true);
    assert_eq!(h1.len(), 6);
    assert_eq!(h1.len(), h2.len());
    for (a, b) in h1.iter().zip(h2.iter()) {
        assert_eq!(a.marker_idx, b.marker_idx);
        assert_eq!(a.seq_id, b.seq_id);
        assert!((a.bitscore - b.bitscore).abs() < 1e-4);
    }
}

#[test]
fn test_valid_svg_json_tsv_outputs() {
    let (odb, seqs) = synthetic_odb(5);
    let prepared = PreparedOdb::from_odb(&odb);
    let prots: Vec<FastaRecord> = seqs[..4]
        .iter()
        .enumerate()
        .map(|(i, s)| FastaRecord {
            id: format!("p{}", i),
            desc: String::new(),
            seq: s.clone(),
        })
        .collect();
    let hits = search_proteins(&prepared, &prots, 1, true);
    let res = evaluate_hits(
        "mag_alpha",
        "proteins",
        &odb,
        &hits,
        compute_assembly_stats(&prots, false),
        None,
        true,
        0.02,
    );

    let tmp = unique_tmp_dir("outputs");
    let tsv_p = tmp.join("busco_euk_summary.tsv");
    let full_p = tmp.join("full_table.tsv");
    let json_p = tmp.join("summary.json");
    write_summary_tsv(&tsv_p, &[res.clone()]).unwrap();
    write_full_table_tsv(&full_p, &[res.clone()], &odb).unwrap();
    write_summary_json(&json_p, &[res.clone()], &odb).unwrap();

    let tsv = fs::read_to_string(&tsv_p).unwrap();
    let lines: Vec<&str> = tsv.lines().collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(
        lines[0],
        "Name\tDomain_Call\tCompleteness\tSingle_Copy\tDuplicated\tEst_Contamination\tFragmented\tMissing\tN_Markers\tGenome_Size\tGC\tContig_N50\tDiploid_Flag\tBUSCO_Notation"
    );
    assert_eq!(lines[1].split('\t').count(), 14);

    let json = fs::read_to_string(&json_p).unwrap();
    assert!(json.contains("\"busco_notation\": \"C:80.0%[S:80.0%,D:0.0%],F:0.0%,M:20.0%,n:5\""));
    assert!(json.contains("\"diploid_flag\": \"haploid\""));

    let svg = render_busco_svg(&[res], &odb.name);
    assert!(svg.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    assert!(svg.trim_end().ends_with("</svg>"));
    assert!(svg.contains("#56B4E9"));
    assert!(svg.contains("mag_alpha"));

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_multithreaded_determinism_t1_vs_t2() {
    let (odb, _) = synthetic_odb(20);
    let prepared = PreparedOdb::from_odb(&odb);
    // Build proteins directly from the first 12 synthetic marker consensuses (with slight mutations)
    let mut rng = Lcg(314159);
    let mut prots = Vec::new();
    for (i, m) in odb.markers.iter().take(12).enumerate() {
        let cons = consensus_ascii(&m.consensus);
        let seq = mutate_aa(&cons, 0.05, &mut rng);
        prots.push(FastaRecord {
            id: format!("euk_prot_{:02}", i),
            desc: String::new(),
            seq,
        });
    }

    let h1 = search_proteins(&prepared, &prots, 1, true);
    let h2 = search_proteins(&prepared, &prots, 2, true);
    assert_eq!(h1.len(), h2.len());
    assert!(h1.len() >= 10);
    for (a, b) in h1.iter().zip(h2.iter()) {
        assert_eq!(a.marker_idx, b.marker_idx);
        assert_eq!(a.seq_id, b.seq_id);
        assert_eq!(a.bitscore.to_bits(), b.bitscore.to_bits());
        assert_eq!(a.aligned_len, b.aligned_len);
    }
}
