//! Unit & integration tests for `busco-euk-rs`.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

use busco_euk_rs::assess::{
    evaluate_hits, format_busco_notation, hits_from_tblout, min_complete_length, MarkerStatus,
};
use busco_euk_rs::fasta::{
    compute_assembly_stats, read_fasta, FastaRecord, AA_CHARS, ALPH_SIZE,
};
use busco_euk_rs::hmm::{
    build_profile_from_orthologs, consensus_ascii, parse_hmm_reader, parse_hmmer_domtblout_reader,
    parse_hmmer_tblout_reader, parse_ko_list, parse_lengths_cutoff, parse_scores_cutoff, AA_BG,
};
use busco_euk_rs::odb::{build_from_hmms, build_odb, BuildOdbConfig, EukOdb};
use busco_euk_rs::output::{
    render_busco_svg, write_full_table_tsv, write_summary_json, write_summary_tsv,
};
use busco_euk_rs::search::{
    pairwise_aa_identity, search_genome_spliced, search_proteins, PreparedOdb, SearchScratch,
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

/// Generates a minimal valid HMMER3/f ASCII profile whose consensus is `aa_seq` with realistic
/// transition probabilities (including small m->m negative log-probs that would round to 0 in i8).
fn make_hmmer3_text(name: &str, acc: &str, aa_seq: &[u8], with_compo: bool) -> String {
    let m = aa_seq.len();
    let mut s = String::new();
    s.push_str("HMMER3/f [3.4 | Aug 2023]\n");
    s.push_str(&format!("NAME  {}\n", name));
    s.push_str(&format!("ACC   {}\n", acc));
    s.push_str("DESC  Synthetic test marker\n");
    s.push_str(&format!("LENG  {}\n", m));
    s.push_str("ALPH  amino\n");
    s.push_str("STATS LOCAL MSV      -10.0  0.70\n");
    s.push_str("STATS LOCAL VITERBI  -11.0  0.70\n");
    s.push_str("STATS LOCAL FORWARD   -4.0  0.70\n");
    s.push_str("HMM          A        C        D        E        F        G        H        I        K        L        M        N        P        Q        R        S        T        V        W        Y\n");
    s.push_str("            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n");
    if with_compo {
        s.push_str("  COMPO");
        for &bg in &AA_BG {
            s.push_str(&format!("  {:.5}", -bg.ln()));
        }
        s.push('\n');
    }
    // Node 0 insert emissions & transitions
    s.push_str("       ");
    for &bg in &AA_BG {
        s.push_str(&format!("  {:.5}", -bg.ln()));
    }
    s.push('\n');
    s.push_str("        0.01500  4.80000  4.80000  0.69315  0.69315  0.00000        *\n");

    for (k, &ch) in aa_seq.iter().enumerate() {
        let cons_idx = busco_euk_rs::fasta::aa_to_idx(ch) as usize;
        // Strongly peaked emission at consensus residue (0.70) + 0.30 * background
        s.push_str(&format!("{:7}", k + 1));
        for a in 0..ALPH_SIZE {
            let p = if a == cons_idx {
                0.70 + 0.30 * AA_BG[a]
            } else {
                0.30 * AA_BG[a]
            };
            s.push_str(&format!("  {:.5}", -p.ln()));
        }
        s.push_str(&format!("  {} {} - - -\n", k + 1, ch as char));

        // Insert emissions (background)
        s.push_str("       ");
        for &bg in &AA_BG {
            s.push_str(&format!("  {:.5}", -bg.ln()));
        }
        s.push('\n');

        // Core transitions: m->m = exp(-0.015) ~ 0.9851 (rounds to 0.0 in 0.1-nat i8!)
        if k + 1 < m {
            s.push_str("        0.01500  4.90000  4.90000  0.69315  0.69315  0.69315  0.69315\n");
        } else {
            s.push_str("        0.00000        *        *  0.69315  0.69315  0.00000        *\n");
        }
    }
    s.push_str("//\n");
    s
}

#[test]
fn test_busco_v5_min_complete_length_and_truncated_fragmented() {
    let mut rng = Lcg(2026);
    let seq = rng.aa_seq(300);
    let hmm_txt = make_hmmer3_text("famA", "famA", &seq, true);

    let tmp = unique_tmp_dir("busco_v5_len");
    let hmm_p = tmp.join("markers.hmm");
    let sc_p = tmp.join("scores_cutoff");
    let len_p = tmp.join("lengths_cutoff");
    let ko_p = tmp.join("ko_list");
    fs::write(&hmm_p, &hmm_txt).unwrap();
    fs::write(&sc_p, "famA\t100.0\n").unwrap();
    fs::write(&len_p, "famA\t0\t5.0\t300.0\n").unwrap();
    fs::write(&ko_p, "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tdefinition\nfamA\t200.0\tfull\ttrim\t0.9\tRNA polymerase subunit\n").unwrap();

    let scores = parse_scores_cutoff(&sc_p).unwrap();
    assert_eq!(scores.get("famA").copied(), Some(100.0));
    let lengths = parse_lengths_cutoff(&len_p).unwrap();
    assert_eq!(lengths.get("famA").copied(), Some((300.0, 5.0)));
    let ko = parse_ko_list(&ko_p).unwrap();
    assert!(ko.contains_key("famA"));

    let odb = build_from_hmms("test_hmms", &hmm_p, Some(&sc_p), Some(&len_p), Some(&ko_p)).unwrap();
    assert_eq!(odb.markers.len(), 1);
    // BUSCO v5 threshold: mean - 2*sigma = 300 - 10 = 290 (no 0.80*mean cap)
    assert!((min_complete_length(&odb.markers[0]) - 290.0).abs() < 1e-4);

    // sigma = 0 must default to sigma = 1.0 (mean - 2)
    let mut m_zero_sigma = odb.markers[0].clone();
    m_zero_sigma.length_sigma = 0.0;
    assert!((min_complete_length(&m_zero_sigma) - 298.0).abs() < 1e-4);

    // 85% truncated homolog (255/300 aa, zeta = 9 > 2) must be Fragmented under BUSCO v5
    let prepared = PreparedOdb::from_odb(&odb);
    let trunc85 = FastaRecord {
        id: "famA_trunc85".to_string(),
        desc: String::new(),
        seq: mutate_aa(&seq[..255], 0.10, &mut rng),
    };
    let hits = search_proteins(&prepared, &[trunc85.clone()], 1, true);
    assert_eq!(hits.len(), 1);
    let res = evaluate_hits("trunc85", "proteins", &odb, &hits, compute_assembly_stats(&[trunc85], false), None, true, 0.01);
    assert_eq!(res.n_complete, 0);
    assert_eq!(res.n_fragmented, 1);
    assert_eq!(res.rows[0].status, MarkerStatus::Fragmented);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_hmm_parser_no_compo_and_forward_vs_viterbi_indels() {
    let mut rng = Lcg(555);
    let seq = rng.aa_seq(240);
    let hmm_no_compo = make_hmmer3_text("famIndel", "-", &seq, false);
    let parsed = parse_hmm_reader(hmm_no_compo.as_bytes()).unwrap();
    assert_eq!(parsed.len(), 1);
    assert_eq!(parsed[0].length, 240);

    let mp = parsed[0].clone().into_marker_profile(80.0, 240.0, 15.0, "Euk_Core".to_string(), 0.0);
    assert_eq!(mp.em_lod_exact.len(), 240 * ALPH_SIZE);
    assert_eq!(mp.trans_exact.len(), 240 * 7);
    // Exact transition m->m = -0.015 must not be quantized away to 0.0
    assert!((mp.trans_exact[0] - (-0.015)).abs() < 1e-4);

    let odb = EukOdb {
        name: "indel_test".to_string(),
        version: "0.1.0".to_string(),
        markers: vec![mp],
    };
    let prepared = PreparedOdb::from_odb(&odb);
    let prof = &prepared.profiles[0];
    let mut scratch = SearchScratch::new(240);

    // Indel-rich diverged homolog: Forward sums over alignment paths and must exceed single-path Viterbi.
    let mut indel_seq = Vec::new();
    for (i, &ch) in seq.iter().enumerate() {
        if i > 0 && i % 10 == 0 {
            if (i / 10) % 2 == 0 {
                continue; // deletion
            } else {
                indel_seq.push(AA_CHARS[(rng.next_u32() as usize) % ALPH_SIZE]); // insertion
            }
        }
        if (rng.next_u32() % 100) < 35 {
            indel_seq.push(AA_CHARS[(rng.next_u32() as usize) % ALPH_SIZE]);
        } else {
            indel_seq.push(ch);
        }
    }
    let enc: Vec<u8> = indel_seq.iter().map(|&b| busco_euk_rs::fasta::aa_to_idx(b)).collect();
    let vit = prof.viterbi_score_fast(&enc, &mut scratch);
    let fwd = prof.forward_score_fast(&enc, &mut scratch);
    assert!(
        fwd > vit,
        "Forward score ({:.2}) should exceed single-path Viterbi ({:.2}) on indel-rich homolog",
        fwd,
        vit
    );
}

#[test]
fn test_tblout_fusion_domtblout_and_cli_multi_sample() {
    let mut rng = Lcg(808);
    let seq_a = rng.aa_seq(300);
    let seq_b = rng.aa_seq(300);
    let seq_c = rng.aa_seq(300);

    let mut combined_hmm = String::new();
    combined_hmm.push_str(&make_hmmer3_text("famA", "famA", &seq_a, true));
    combined_hmm.push_str(&make_hmmer3_text("famB", "famB", &seq_b, true));
    combined_hmm.push_str(&make_hmmer3_text("famC", "famC", &seq_c, true));

    let tmp = unique_tmp_dir("tblout_fixes");
    let hmm_p = tmp.join("markers.hmm");
    let sc_p = tmp.join("scores_cutoff");
    let len_p = tmp.join("lengths_cutoff");
    fs::write(&hmm_p, &combined_hmm).unwrap();
    fs::write(&sc_p, "famA\t100.0\nfamB\t100.0\nfamC\t100.0\n").unwrap();
    fs::write(&len_p, "famA\t0\t10.0\t300.0\nfamB\t0\t10.0\t300.0\nfamC\t0\t10.0\t300.0\n").unwrap();

    let odb = build_from_hmms("t", &hmm_p, Some(&sc_p), Some(&len_p), None).unwrap();

    // 1. Fusion protein: first 110 aa of famA + 320 random aa.
    let mut fusion_seq = seq_a[..110].to_vec();
    fusion_seq.extend_from_slice(&rng.aa_seq(320));
    let fusion_rec = FastaRecord {
        id: "famA_fusion".to_string(),
        desc: String::new(),
        seq: fusion_seq,
    };
    let tbl_text = "famA_fusion - famA - 1e-60 250.0 0.0 1e-60 250.0 0.0 1.0 1 0 0 1 1 1 1 -\n";
    let tbl_hits = parse_hmmer_tblout_reader(tbl_text.as_bytes()).unwrap();
    assert_eq!(tbl_hits.len(), 1);
    let hits_fusion = hits_from_tblout(&odb, &tbl_hits, Some(&[fusion_rec.clone()]));
    assert_eq!(hits_fusion.len(), 1);
    assert!(
        hits_fusion[0].aligned_len <= 130,
        "fusion aligned_len must reflect matched HMM span, got {}",
        hits_fusion[0].aligned_len
    );
    let res_fusion = evaluate_hits("fusion", "tblout", &odb, &hits_fusion, compute_assembly_stats(&[fusion_rec], false), None, true, 0.01);
    assert_eq!(res_fusion.n_complete, 0);
    assert_eq!(res_fusion.n_fragmented, 1);

    // 2. Plain tblout without -i must NOT invent length_mean = 300.
    let hits_no_prot = hits_from_tblout(&odb, &tbl_hits, None);
    assert_eq!(hits_no_prot[0].aligned_len, 0);
    assert_eq!(hits_no_prot[0].gene_end, 0);

    // 3. domtblout with two non-overlapping domains covering 1..150 and 151..295 -> 295 aa Complete;
    //    single partial domain 1..117 -> Fragmented.
    let dom_text = "\
prot_full - 300 famA - 300 1e-90 400.0 0.0 1 2 1e-45 1e-45 200.0 0.0 1 150 1 150 1 150 0.99 -\n\
prot_full - 300 famA - 300 1e-90 400.0 0.0 2 2 1e-45 1e-45 200.0 0.0 151 295 151 295 151 295 0.99 -\n\
prot_part - 430 famB - 300 1e-40 200.0 0.0 1 1 1e-40 1e-40 200.0 0.0 1 117 1 117 1 117 0.99 -\n";
    let dom_hits = parse_hmmer_domtblout_reader(dom_text.as_bytes()).unwrap();
    assert_eq!(dom_hits.len(), 3);
    // Auto-detection via parse_hmmer_tblout_reader also yields domain coordinates.
    let auto_hits = parse_hmmer_tblout_reader(dom_text.as_bytes()).unwrap();
    assert_eq!(auto_hits[0].hmm_to, Some(150));

    let hits_dom = hits_from_tblout(&odb, &dom_hits, None);
    let res_dom = evaluate_hits("dom", "domtblout", &odb, &hits_dom, Default::default(), None, true, 0.01);
    assert_eq!(res_dom.n_single, 1);
    assert_eq!(res_dom.n_fragmented, 1);
    assert_eq!(res_dom.n_missing, 1);

    // 4. CLI --tblout with three -i inputs must produce 3 separate summary rows, one per sample.
    let s1 = tmp.join("sampleA.faa");
    let s2 = tmp.join("sampleB.faa");
    let s3 = tmp.join("sampleC.faa");
    fs::write(&s1, format!(">pA\n{}\n", std::str::from_utf8(&seq_a).unwrap())).unwrap();
    fs::write(&s2, format!(">pB\n{}\n", std::str::from_utf8(&seq_b).unwrap())).unwrap();
    fs::write(&s3, format!(">pC\n{}\n", std::str::from_utf8(&seq_c).unwrap())).unwrap();
    let multi_tbl = tmp.join("multi.tbl");
    fs::write(
        &multi_tbl,
        "pA - famA - 1e-90 400.0 0.0 1e-90 400.0 0.0 1.0 1 0 0 1 1 1 1 -\n\
         pB - famB - 1e-90 400.0 0.0 1e-90 400.0 0.0 1.0 1 0 0 1 1 1 1 -\n\
         pC - famC - 1e-90 400.0 0.0 1e-90 400.0 0.0 1.0 1 0 0 1 1 1 1 -\n",
    )
    .unwrap();
    let out_dir = tmp.join("cli_multi_out");
    let status = Command::new(env!("CARGO_BIN_EXE_busco-euk-rs"))
        .args([
            "assess",
            "--tblout",
            multi_tbl.to_str().unwrap(),
            "-i",
            s1.to_str().unwrap(),
            "-i",
            s2.to_str().unwrap(),
            "-i",
            s3.to_str().unwrap(),
            "--hmms",
            hmm_p.to_str().unwrap(),
            "--scores-cutoff",
            sc_p.to_str().unwrap(),
            "--lengths-cutoff",
            len_p.to_str().unwrap(),
            "-o",
            out_dir.to_str().unwrap(),
            "-q",
        ])
        .status()
        .expect("failed to execute busco-euk-rs binary");
    assert!(status.success());

    let summary = fs::read_to_string(out_dir.join("busco_euk_summary.tsv")).unwrap();
    let lines: Vec<&str> = summary.lines().collect();
    assert_eq!(lines.len(), 4, "expected header + 3 sample rows, got:\n{}", summary);
    assert!(lines[1].starts_with("sampleA\t"));
    assert!(lines[2].starts_with("sampleB\t"));
    assert!(lines[3].starts_with("sampleC\t"));
    for row in &lines[1..4] {
        // Each sample has exactly 1 of 3 markers Complete (33.33%), 0% Duplicated.
        assert!(row.contains("\t33.33\t33.33\t0.00\t"), "unexpected row: {}", row);
    }

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_cross_sample_table_independence_and_ambiguous_ownership() {
    let mut rng = Lcg(1313);
    let seq = rng.aa_seq(80);
    let hmm_txt = make_hmmer3_text("X1", "X1", &seq, true);

    let tmp = unique_tmp_dir("cross_sample");
    let hmm_p = tmp.join("x1.hmm");
    let sc_p = tmp.join("scores_cutoff");
    let len_p = tmp.join("lengths_cutoff");
    fs::write(&hmm_p, &hmm_txt).unwrap();
    fs::write(&sc_p, "X1\t20.0\n").unwrap();
    fs::write(&len_p, "X1\t0\t5.0\t80.0\n").unwrap();

    let a_faa = tmp.join("a.faa");
    let b_faa = tmp.join("b.faa");
    let c_faa = tmp.join("c.faa");
    let aa_str = std::str::from_utf8(&seq).unwrap();
    fs::write(&a_faa, format!(">x\n{}\n", aa_str)).unwrap();
    fs::write(&b_faa, format!(">x\n{}\n", aa_str)).unwrap();
    fs::write(&c_faa, format!(">z\n{}\n", aa_str)).unwrap();

    let dom_p = tmp.join("rows.dom");
    fs::write(
        &dom_p,
        "x - 80 X1 - 80 1e-30 120.0 0.0 1 1 1e-30 1e-30 120.0 0.0 1 80 1 80 1 80 0.99 -\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_busco-euk-rs");

    // 1. Sample C alone (only protein z) must NOT receive row for x -> Missing.
    let out_c = tmp.join("out_c");
    let st_c = Command::new(bin)
        .args([
            "assess",
            "--hmms",
            hmm_p.to_str().unwrap(),
            "--scores-cutoff",
            sc_p.to_str().unwrap(),
            "--lengths-cutoff",
            len_p.to_str().unwrap(),
            "--domtblout",
            dom_p.to_str().unwrap(),
            "-i",
            c_faa.to_str().unwrap(),
            "-o",
            out_c.to_str().unwrap(),
            "-q",
        ])
        .status()
        .unwrap();
    assert!(st_c.success());
    let ft_c = fs::read_to_string(out_c.join("full_table.tsv")).unwrap();
    assert!(ft_c.contains("c\tX1\tMissing\t"), "c alone full_table:\n{}", ft_c);

    // 2. Sample A + Sample C -> A is Complete, C remains Missing (independent of peers).
    let out_ac = tmp.join("out_ac");
    let st_ac = Command::new(bin)
        .args([
            "assess",
            "--hmms",
            hmm_p.to_str().unwrap(),
            "--scores-cutoff",
            sc_p.to_str().unwrap(),
            "--lengths-cutoff",
            len_p.to_str().unwrap(),
            "--domtblout",
            dom_p.to_str().unwrap(),
            "-i",
            a_faa.to_str().unwrap(),
            "-i",
            c_faa.to_str().unwrap(),
            "-o",
            out_ac.to_str().unwrap(),
            "-q",
        ])
        .status()
        .unwrap();
    assert!(st_ac.success());
    let ft_ac = fs::read_to_string(out_ac.join("full_table.tsv")).unwrap();
    assert!(ft_ac.contains("a\tX1\tComplete\t"), "a+c full_table:\n{}", ft_ac);
    assert!(ft_ac.contains("c\tX1\tMissing\t"), "a+c full_table:\n{}", ft_ac);

    // 3. Sample A + Sample B sharing local ID x -> must fail with ambiguous ownership error.
    let out_ab = tmp.join("out_ab");
    let res_ab = Command::new(bin)
        .args([
            "assess",
            "--hmms",
            hmm_p.to_str().unwrap(),
            "--scores-cutoff",
            sc_p.to_str().unwrap(),
            "--lengths-cutoff",
            len_p.to_str().unwrap(),
            "--domtblout",
            dom_p.to_str().unwrap(),
            "-i",
            a_faa.to_str().unwrap(),
            "-i",
            b_faa.to_str().unwrap(),
            "-o",
            out_ab.to_str().unwrap(),
            "-q",
        ])
        .output()
        .unwrap();
    assert!(!res_ab.status.success(), "ambiguous ownership must fail");
    let stderr = String::from_utf8_lossy(&res_ab.stderr);
    assert!(
        stderr.contains("Ambiguous table target ownership"),
        "stderr:\n{}",
        stderr
    );

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_invalid_domain_and_tblout_tables_are_rejected_and_empty_tables_preserved() {
    // Valid empty (comment-only) domtblout and tblout tables must succeed with 0 hits.
    let empty = "# comment line\n\n";
    assert!(parse_hmmer_domtblout_reader(empty.as_bytes()).unwrap().is_empty());
    assert!(parse_hmmer_tblout_reader(empty.as_bytes()).unwrap().is_empty());

    // Out-of-bounds domain coordinates (11..18 with declared lengths 8) must fail with line number.
    let oob = "x - 8 X1 - 8 1e-10 40.0 0.0 1 1 1e-10 1e-10 40.0 0.0 11 18 11 18 11 18 0.99 -\n";
    let err_oob = parse_hmmer_domtblout_reader(oob.as_bytes()).unwrap_err();
    assert!(err_oob.to_string().contains("line 1"), "err: {}", err_oob);

    // Infinite score must fail.
    let inf_row = "x - 8 X1 - 8 1e-10 inf 0.0 1 1 1e-10 1e-10 40.0 0.0 1 8 1 8 1 8 0.99 -\n";
    assert!(parse_hmmer_domtblout_reader(inf_row.as_bytes()).is_err());

    // NA score must fail (not silently return empty / Missing).
    let na_row = "x - 8 X1 - 8 1e-10 NA 0.0 1 1 1e-10 1e-10 40.0 0.0 1 8 1 8 1 8 0.99 -\n";
    let err_na = parse_hmmer_domtblout_reader(na_row.as_bytes()).unwrap_err();
    assert!(err_na.to_string().contains("line 1"), "err: {}", err_na);

    // Ordinary tblout passed under explicit domtblout parser must fail (not silently return Missing).
    let plain_tbl = "x - X1 - 1e-10 40.0 0.0 1e-10 40.0 0.0 1.0 1 0 0 1 1 1 1 -\n";
    assert!(parse_hmmer_domtblout_reader(plain_tbl.as_bytes()).is_err());

    // Plain tblout with NA score or inf E-value must also fail.
    let bad_tbl = "x - X1 - 1e-10 NA 0.0 1e-10 40.0 0.0 1.0 1 0 0 1 1 1 1 -\n";
    assert!(parse_hmmer_tblout_reader(bad_tbl.as_bytes()).is_err());
    let inf_tbl = "x - X1 - inf 40.0 0.0 1e-10 40.0 0.0 1.0 1 0 0 1 1 1 1 -\n";
    assert!(parse_hmmer_tblout_reader(inf_tbl.as_bytes()).is_err());
}

#[test]
fn test_unknown_length_never_passes_zero_cutoff_as_complete() {
    let mut rng = Lcg(1616);
    let seq = rng.aa_seq(8);
    let hmm_txt = make_hmmer3_text("X1", "X1", &seq, true);
    let parsed = parse_hmm_reader(hmm_txt.as_bytes()).unwrap();
    // length_mean = 8.0, length_sigma = 5.0 -> (8 - 2*5).max(0) == 0.0 cutoff.
    let mp = parsed[0]
        .clone()
        .into_marker_profile(20.0, 8.0, 5.0, "Euk_Core".to_string(), 0.0);
    assert_eq!(min_complete_length(&mp), 0.0);
    let odb = EukOdb {
        name: "zero_cutoff".to_string(),
        version: "0.1.0".to_string(),
        markers: vec![mp],
    };

    // Coordinate-free tblout without -i produces aligned_len == 0 (unknown) -> must NOT be Complete.
    let tbl_txt = "x - X1 - 1e-10 40.0 0.0 1e-10 40.0 0.0 1.0 1 0 0 1 1 1 1 -\n";
    let tbl_hits = parse_hmmer_tblout_reader(tbl_txt.as_bytes()).unwrap();
    let hits_unk = hits_from_tblout(&odb, &tbl_hits, None);
    assert_eq!(hits_unk.len(), 1);
    assert_eq!(hits_unk[0].aligned_len, 0);

    let res_unk = evaluate_hits("zero_unk", "tblout", &odb, &hits_unk, Default::default(), None, true, 0.01);
    assert_eq!(res_unk.n_complete, 0, "unknown length must never be Complete");
    assert_eq!(res_unk.n_fragmented, 1);
    assert_eq!(res_unk.rows[0].status, MarkerStatus::Fragmented);

    // Coordinate-complete domtblout hit with aligned_len = 8 still qualifies as Complete.
    let dom_txt = "x - 8 X1 - 8 1e-10 40.0 0.0 1 1 1e-10 1e-10 40.0 0.0 1 8 1 8 1 8 0.99 -\n";
    let dom_hits = parse_hmmer_domtblout_reader(dom_txt.as_bytes()).unwrap();
    let hits_dom = hits_from_tblout(&odb, &dom_hits, None);
    let res_dom = evaluate_hits("zero_dom", "domtblout", &odb, &hits_dom, Default::default(), None, true, 0.01);
    assert_eq!(res_dom.n_single, 1);
    assert_eq!(res_dom.rows[0].status, MarkerStatus::CompleteSingle);
}
