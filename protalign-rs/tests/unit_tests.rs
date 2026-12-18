use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::PathBuf;
use std::process;

use protalign_rs::align::{
    banded_gotoh_align, banded_gotoh_align_scalar, banded_gotoh_max_score,
    banded_gotoh_score_only, banded_gotoh_score_only_scalar, ungapped_extend, AlignScratch,
};
use protalign_rs::blosum::{
    bitscore, blosum62_score, encode_aa, encode_seq, evalue, evalue_spouge, ALPHABET_SIZE,
    BLOSUM62, GAP_EXTEND, GAP_OPEN, KA_K, KA_LAMBDA,
};
use protalign_rs::complexity::{
    cbs_adjust_score, compositional_ungapped_lambda, mask_low_complexity, BLOSUM62_BG,
    BLOSUM62_UNGAPPED_LAMBDA, MASK_AA_IDX,
};
use protalign_rs::fasta::{read_fasta_file, ProteinRecord};
use protalign_rs::index::{build_index, PdbIndexMeta};
use protalign_rs::marferret::{
    build_marferret_rollup, extract_contig_id, load_pfam, load_taxonomy, write_marferret_contigs,
    write_marferret_proteins,
};
use protalign_rs::search::{
    default_outfmt_fields, format_outfmt6_line, search_queries, OutField, SearchOptions,
};
use protalign_rs::seeds::{
    default_shapes, mix34, reduce_seq, sensitive_shapes, split_seed_key, SpacedSeed, REDUCED_AA,
};

fn tmp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("protalign_test_{}_{}", tag, process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Deterministic xorshift64 PRNG for reproducible simulation tests.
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
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
}

/// Mutates a protein sequence to a target amino-acid identity using BLOSUM62-weighted
/// evolutionary substitutions (conservative mutations are more probable than radical ones).
fn mutate_protein_blosum(seq: &[u8], target_identity: f64, rng: &mut Rng) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &aa in seq {
        if rng.next_f64() < target_identity {
            out.push(aa);
        } else {
            // Sample a different amino acid weighted by exp(0.35 * BLOSUM62[aa][alt]).
            let mut weights = [0.0f64; 20];
            let mut sum = 0.0f64;
            for alt in 0..20usize {
                if alt == aa as usize {
                    continue;
                }
                let w = (0.35 * (BLOSUM62[aa as usize][alt] as f64)).exp();
                weights[alt] = w;
                sum += w;
            }
            let mut r = rng.next_f64() * sum;
            let mut chosen = ((aa as usize + 1) % 20) as u8;
            for alt in 0..20usize {
                if weights[alt] == 0.0 {
                    continue;
                }
                r -= weights[alt];
                if r <= 0.0 {
                    chosen = alt as u8;
                    break;
                }
            }
            out.push(chosen);
        }
    }
    out
}

#[test]
fn test_blosum62_symmetry_and_karlin_altschul() {
    for i in 0..ALPHABET_SIZE {
        for j in 0..ALPHABET_SIZE {
            assert_eq!(
                BLOSUM62[i][j], BLOSUM62[j][i],
                "BLOSUM62 asymmetric at ({}, {})",
                i, j
            );
        }
    }
    // Check canonical BLOSUM62 entries
    assert_eq!(blosum62_score(encode_aa(b'W'), encode_aa(b'W')), 11);
    assert_eq!(blosum62_score(encode_aa(b'C'), encode_aa(b'C')), 9);
    assert_eq!(blosum62_score(encode_aa(b'H'), encode_aa(b'H')), 8);
    assert_eq!(blosum62_score(encode_aa(b'D'), encode_aa(b'E')), 2);
    assert_eq!(blosum62_score(encode_aa(b'I'), encode_aa(b'V')), 3);
    assert_eq!(blosum62_score(encode_aa(b'W'), encode_aa(b'D')), -4);
    assert_eq!(blosum62_score(encode_aa(b'X'), encode_aa(b'A')), -1);

    // Exact Karlin-Altschul bitscore: (0.267 * 374 - ln(0.041)) / ln(2) = 148.67
    let bs = bitscore(374);
    let expected_bs = (KA_LAMBDA * 374.0 - KA_K.ln()) / std::f64::consts::LN_2;
    assert!((bs - expected_bs).abs() < 1e-12);
    assert!((bs - 148.67).abs() < 0.05);

    // E-value monotonicity with raw score and DB size
    let e_low = evalue(200, 300, 10_000_000, 30_000);
    let e_high = evalue(400, 300, 10_000_000, 30_000);
    assert!(e_high < e_low);
    assert!(e_high < 1e-35);
    assert!(evalue(200, 300, 20_000_000, 60_000) > e_low);
}

#[test]
fn test_murphy11_classes_and_mix34_bijection() {
    // Verify exact Murphy-11 equivalence groups
    assert_eq!(REDUCED_AA[encode_aa(b'K') as usize], REDUCED_AA[encode_aa(b'R') as usize]);
    let ednq = REDUCED_AA[encode_aa(b'E') as usize];
    for aa in [b'D', b'N', b'Q'] {
        assert_eq!(REDUCED_AA[encode_aa(aa) as usize], ednq);
    }
    assert_eq!(REDUCED_AA[encode_aa(b'S') as usize], REDUCED_AA[encode_aa(b'T') as usize]);
    let ilvm = REDUCED_AA[encode_aa(b'I') as usize];
    for aa in [b'L', b'V', b'M'] {
        assert_eq!(REDUCED_AA[encode_aa(aa) as usize], ilvm);
    }
    let fyw = REDUCED_AA[encode_aa(b'F') as usize];
    for aa in [b'Y', b'W'] {
        assert_eq!(REDUCED_AA[encode_aa(aa) as usize], fyw);
    }
    // Singletons are distinct from each other and from multi-member groups
    let classes: HashSet<u8> = [b'K', b'E', b'S', b'A', b'G', b'P', b'C', b'I', b'F', b'H']
        .iter()
        .map(|&aa| REDUCED_AA[encode_aa(aa) as usize])
        .collect();
    assert_eq!(classes.len(), 10);
    assert_eq!(REDUCED_AA[encode_aa(b'X') as usize], 10);

    // Check zero collisions across 50,000 consecutive keys under mix34 + split_seed_key
    let mut seen = HashSet::with_capacity(50_000);
    for k in 0u64..50_000 {
        let pair = split_seed_key(k, 18);
        assert!(seen.insert(pair), "collision at key {}", k);
        assert!(mix34(k) < (1u64 << 34));
    }
}

#[test]
fn test_murphy11_spaced_seed_sensitivity_100_70_50_40_percent() {
    let shapes = default_shapes();
    let sens_shapes = sensitive_shapes();
    assert_eq!(shapes.len(), 4);
    for s in &shapes {
        assert_eq!(s.weight, 10);
        assert!(s.span >= 14 && s.span <= 16);
    }

    let mut rng = Rng(0x2026_1211_CAFE_BABE);
    let n_trials = 200usize;
    let prot_len = 250usize;

    let mut measure_sensitivity = |id_frac: f64, test_shapes: &[SpacedSeed]| -> f64 {
        let mut hits = 0usize;
        let mut red_ref = Vec::new();
        let mut red_q = Vec::new();
        for _ in 0..n_trials {
            let ref_seq: Vec<u8> = (0..prot_len).map(|_| rng.next_usize(20) as u8).collect();
            let q_seq = mutate_protein_blosum(&ref_seq, id_frac, &mut rng);
            reduce_seq(&ref_seq, &mut red_ref);
            reduce_seq(&q_seq, &mut red_q);

            let mut matched = false;
            'shape_loop: for sh in test_shapes {
                let span = sh.span as usize;
                for pos in 0..=(prot_len - span) {
                    if sh.extract(&red_ref, pos) == sh.extract(&red_q, pos) {
                        matched = true;
                        break 'shape_loop;
                    }
                }
            }
            if matched {
                hits += 1;
            }
        }
        hits as f64 / n_trials as f64
    };

    let s100 = measure_sensitivity(1.00, &shapes);
    let s70 = measure_sensitivity(0.70, &shapes);
    let s50 = measure_sensitivity(0.50, &shapes);
    let s40 = measure_sensitivity(0.40, &shapes);
    let s40_sens = measure_sensitivity(0.40, &sens_shapes);

    assert_eq!(s100, 1.0, "100% identity must achieve 100% seed hit rate");
    assert!(s70 >= 0.99, "70% identity sensitivity too low: {:.3}", s70);
    assert!(s50 >= 0.92, "50% identity sensitivity too low: {:.3}", s50);
    assert!(
        s40 >= 0.50,
        "40% identity i.i.d. sensitivity too low: {:.3} (exact 20-AA 10-mer baseline is ~0.025)",
        s40
    );
    assert!(
        s40_sens >= 0.70,
        "40% identity sensitive-mode sensitivity too low: {:.3}",
        s40_sens
    );
    assert!(s40_sens > s40, "sensitive weight-9 shapes must exceed weight-10 recall at 40% id");
}

#[test]
fn test_ungapped_and_gapped_gotoh_exact_scores_and_indels() {
    // 1. Exact ungapped alignment
    let q_str = b"MKVLAIGTGPVGRTVAQLARELGHEVTVVERDP";
    let s_str = b"MKVLAIGTGPVGRTVAQLARELGHEVTVVERDP";
    let q = encode_seq(q_str);
    let s = encode_seq(s_str);

    let expected_self_score: i32 = q.iter().map(|&a| blosum62_score(a, a)).sum();
    let uh = ungapped_extend(&q, &s, 10, 10, 20);
    assert_eq!(uh.score, expected_self_score);
    assert_eq!(uh.q_start, 0);
    assert_eq!(uh.q_end as usize, q.len());

    let mut scratch = AlignScratch::default();
    let aln = banded_gotoh_align(&q, &s, -32, 32, &mut scratch).unwrap();
    assert_eq!(aln.score, expected_self_score);
    assert_eq!(aln.aln_len, q.len());
    assert_eq!(aln.ident, q.len());
    assert_eq!(aln.mismatches, 0);
    assert_eq!(aln.gap_opens, 0);
    assert!((aln.pident() - 100.0).abs() < 1e-9);

    // 2. Gapped alignment with a 3-residue deletion in query (gap in query) + a 2-residue insertion in query (gap in subject)
    let left = b"MKVLAIGTGPVGRTVAQLARELGHEVTV";
    let mid = b"VERDPKAFWYNQSTILVMCH";
    let right = b"GAKDLFPWYRQSTVMLKCHDE";

    let mut s_bytes = Vec::new();
    s_bytes.extend_from_slice(left);
    s_bytes.extend_from_slice(b"AAA"); // 3-aa insertion in subject (gap in query: cost = 11 + 3*1 = 14)
    s_bytes.extend_from_slice(mid);
    s_bytes.extend_from_slice(right);

    let mut q_bytes = Vec::new();
    q_bytes.extend_from_slice(left);
    q_bytes.extend_from_slice(mid);
    q_bytes.extend_from_slice(b"GG"); // 2-aa insertion in query (gap in subject: cost = 11 + 2*1 = 13)
    q_bytes.extend_from_slice(right);

    let q_enc = encode_seq(&q_bytes);
    let s_enc = encode_seq(&s_bytes);

    let expected_match_score: i32 = [left.as_slice(), mid.as_slice(), right.as_slice()]
        .iter()
        .flat_map(|seg| seg.iter())
        .map(|&b| {
            let a = encode_aa(b);
            blosum62_score(a, a)
        })
        .sum();
    let expected_gapped_score =
        expected_match_score - (GAP_OPEN + 3 * GAP_EXTEND) - (GAP_OPEN + 2 * GAP_EXTEND);

    let (score_only, end_i, end_j) = banded_gotoh_score_only(&q_enc, &s_enc, -32, 32, &mut scratch);
    let gapped = banded_gotoh_align(&q_enc, &s_enc, -32, 32, &mut scratch).unwrap();

    assert_eq!(score_only, expected_gapped_score);
    assert_eq!(gapped.score, expected_gapped_score);
    assert_eq!(end_i, gapped.q_end);
    assert_eq!(end_j, gapped.s_end);
    assert_eq!(gapped.gap_opens, 2);
    assert_eq!(gapped.mismatches, 0);
    assert_eq!(gapped.ident, left.len() + mid.len() + right.len());
    assert_eq!(gapped.aln_len, gapped.ident + 5);
    let expected_pident = 100.0 * (gapped.ident as f64) / (gapped.aln_len as f64);
    assert!((gapped.pident() - expected_pident).abs() < 1e-9);

    // 3. Fuzz-verify banded_gotoh_score_only == banded_gotoh_align across varied bands and offsets
    let mut rng = Rng(0xDEAD_BEEF_1234_5678);
    for _ in 0..40 {
        let m = 25 + rng.next_usize(60);
        let n = 25 + rng.next_usize(60);
        let rq: Vec<u8> = (0..m).map(|_| rng.next_usize(20) as u8).collect();
        let rs: Vec<u8> = (0..n).map(|_| rng.next_usize(20) as u8).collect();
        let center = rng.next_usize(41) as i32 - 20;
        let half = 8 + rng.next_usize(20) as i32;
        let d_lo = center - half;
        let d_hi = center + half;
        let (sc_only, ei, ej) = banded_gotoh_score_only(&rq, &rs, d_lo, d_hi, &mut scratch);
        let aln_opt = banded_gotoh_align(&rq, &rs, d_lo, d_hi, &mut scratch);
        if sc_only == 0 {
            assert!(aln_opt.is_none());
        } else {
            let a = aln_opt.unwrap();
            assert_eq!(a.score, sc_only, "score mismatch for band [{}, {}]", d_lo, d_hi);
            assert_eq!(a.q_end, ei);
            assert_eq!(a.s_end, ej);
        }
    }
}

#[test]
fn test_pdbidx_roundtrip_and_end_to_end_search() {
    let dir = tmp_dir("roundtrip");
    let ref_faa = dir.join("refs.faa");
    let idx_path = dir.join("refs.pdbidx");

    let seq1 = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE";
    let seq2 = "MTRPEQILVAFWGYHCKRNDSPTALVMEQFKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRN";
    let seq3 = "MSQPTGLVIKRDFWYHCEANQSTPVGLIMKRDFWYHCEANQSTPVGLIMKRDFWYHCEANQSTPVGLIM";

    fs::write(
        &ref_faa,
        format!(
            ">ref_001 Catalase-peroxidase [E. coli]\n{}\n>ref_002 Pyruvate kinase [B. subtilis]\n{}\n>ref_003 ATP synthase [S. cerevisiae]\n{}\n",
            seq1, seq2, seq3
        ),
    )
    .unwrap();

    let records = read_fasta_file(&ref_faa).unwrap();
    assert_eq!(records.len(), 3);
    assert_eq!(records[0].id, "ref_001");
    assert_eq!(records[0].title, "ref_001 Catalase-peroxidase [E. coli]");

    let shapes = default_shapes();
    let (total_res, total_seeds) = build_index(&records, &shapes, 2000, &idx_path).unwrap();
    assert_eq!(total_res, (seq1.len() + seq2.len() + seq3.len()) as u64);
    assert!(total_seeds > 0);

    // Reload and verify metadata + exact sequence bytes + CSR lookups
    let meta = PdbIndexMeta::open(&idx_path).unwrap();
    assert_eq!(meta.num_seqs, 3);
    assert_eq!(meta.total_residues, total_res);
    assert_eq!(meta.shapes.len(), shapes.len());
    assert_eq!(meta.id(1), "ref_002");
    assert_eq!(meta.title(1), "ref_002 Pyruvate kinase [B. subtilis]");
    assert_eq!(meta.seq(2), records[2].seq.as_slice());

    // Query with a mutated + indel version of seq2
    let q_seq_mut = "MTRPEQILVAFWGYHCKRNDSPTALVMEQFAAKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRN";
    let queries = vec![ProteinRecord {
        id: "contig_7|gene_1".to_string(),
        title: "contig_7|gene_1 query".to_string(),
        seq: encode_seq(q_seq_mut.as_bytes()),
    }];

    let opts = SearchOptions {
        max_target_seqs: 1,
        max_evalue: 1e-5,
        threads: 2,
        ..Default::default()
    };
    let hits = search_queries(&meta, &idx_path, &queries, &opts).unwrap();
    assert_eq!(hits.len(), 1);
    assert_eq!(meta.id(hits[0].subject_idx), "ref_002");
    assert!(hits[0].pident > 95.0);
    assert_eq!(hits[0].gap_opens, 1);
    assert!(hits[0].bitscore > 100.0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_marferret_per_contig_rollup() {
    let dir = tmp_dir("marferret");
    let ref_faa = dir.join("refs.faa");
    let idx_path = dir.join("refs.pdbidx");
    let tax_path = dir.join("taxonomies.tab");
    let pfam_path = dir.join("pfam.csv");
    let out_prot = dir.join("marferret_proteins.tsv");
    let out_contigs = dir.join("marferret_contigs.tsv");

    assert_eq!(extract_contig_id("contig_42|pred_1|+"), "contig_42");
    assert_eq!(extract_contig_id("plain_id"), "plain_id");

    let s1 = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE";
    let s2 = "MTRPEQILVAFWGYHCKRNDSPTALVMEQFKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRN";
    let s3 = "MSQPTGLVIKRDFWYHCEANQSTPVGLIMKRDFWYHCEANQSTPVGLIMKRDFWYHCEANQSTPVGLIM";

    fs::write(
        &ref_faa,
        format!(">MF_001 Diatom protA\n{}\n>MF_002 Diatom protB\n{}\n>MF_003 Dino protC\n{}\n", s1, s2, s3),
    )
    .unwrap();
    fs::write(
        &tax_path,
        "ref_name\ttaxon_id\tlineage\n\
         MF_001\t2836\tEukaryota;Stramenopiles;Bacillariophyta\n\
         MF_002\t2836\tEukaryota;Stramenopiles;Bacillariophyta\n\
         MF_003\t2864\tEukaryota;Alveolata;Dinophyceae\n",
    )
    .unwrap();
    fs::write(
        &pfam_path,
        "ref_name,best_pfam\n\
         MF_001,PF00005;PF00100\n\
         MF_002,PF00005\n\
         MF_003,PF00200\n",
    )
    .unwrap();

    let records = read_fasta_file(&ref_faa).unwrap();
    build_index(&records, &default_shapes(), 2000, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();

    // Contig A has 2 diatom hits and 1 dino hit -> majority vote = Bacillariophyta, Pfams = PF00005;PF00100;PF00200
    // Contig B has 1 dino hit -> top_taxonomy = Dinophyceae
    let queries = vec![
        ProteinRecord {
            id: "contig_A|prot_1".to_string(),
            title: "contig_A|prot_1".to_string(),
            seq: encode_seq(s1.as_bytes()),
        },
        ProteinRecord {
            id: "contig_A|prot_2".to_string(),
            title: "contig_A|prot_2".to_string(),
            seq: encode_seq(s2.as_bytes()),
        },
        ProteinRecord {
            id: "contig_A|prot_3".to_string(),
            title: "contig_A|prot_3".to_string(),
            seq: encode_seq(s3.as_bytes()),
        },
        ProteinRecord {
            id: "contig_B|prot_1".to_string(),
            title: "contig_B|prot_1".to_string(),
            seq: encode_seq(s3.as_bytes()),
        },
    ];

    let opts = SearchOptions {
        max_target_seqs: 1,
        max_evalue: 1e-5,
        threads: 2,
        ..Default::default()
    };
    let hits = search_queries(&meta, &idx_path, &queries, &opts).unwrap();
    assert_eq!(hits.len(), 4);

    let tax_map = load_taxonomy(&tax_path).unwrap();
    let pfam_map = load_pfam(&pfam_path).unwrap();
    let (prot_rows, contig_rows) =
        build_marferret_rollup(&hits, &queries, &meta, &tax_map, &pfam_map);

    assert_eq!(prot_rows.len(), 4);
    assert_eq!(contig_rows.len(), 2);

    let by_cid: HashMap<&str, _> = contig_rows
        .iter()
        .map(|r| (r.contig_id.as_str(), r))
        .collect();
    let ca = by_cid["contig_A"];
    assert_eq!(ca.n_proteins, 3);
    assert_eq!(ca.n_classified, 3);
    assert_eq!(ca.top_taxonomy, "Eukaryota;Stramenopiles;Bacillariophyta");
    assert_eq!(ca.pfam_domains, "PF00005;PF00100;PF00200");

    let cb = by_cid["contig_B"];
    assert_eq!(cb.n_proteins, 1);
    assert_eq!(cb.n_classified, 1);
    assert_eq!(cb.top_taxonomy, "Eukaryota;Alveolata;Dinophyceae");
    assert_eq!(cb.pfam_domains, "PF00200");

    write_marferret_proteins(&out_prot, &prot_rows).unwrap();
    write_marferret_contigs(&out_contigs, &contig_rows).unwrap();

    let contigs_tsv = fs::read_to_string(&out_contigs).unwrap();
    let lines: Vec<&str> = contigs_tsv.lines().collect();
    assert_eq!(
        lines[0],
        "contig_id\tn_proteins\tn_classified\ttop_taxonomy\tpfam_domains"
    );
    assert_eq!(
        lines[1],
        "contig_A\t3\t3\tEukaryota;Stramenopiles;Bacillariophyta\tPF00005;PF00100;PF00200"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_default_outfmt6_is_standard_12_blast_diamond_columns() {
    let fields = default_outfmt_fields();
    assert_eq!(
        fields,
        vec![
            OutField::Qseqid,
            OutField::Sseqid,
            OutField::Pident,
            OutField::Length,
            OutField::Mismatch,
            OutField::Gapopen,
            OutField::Qstart,
            OutField::Qend,
            OutField::Sstart,
            OutField::Send,
            OutField::Evalue,
            OutField::Bitscore,
        ]
    );

    let dir = tmp_dir("outfmt12");
    let ref_faa = dir.join("refs.faa");
    let idx_path = dir.join("refs.pdbidx");
    let seq = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE";
    fs::write(&ref_faa, format!(">ref_001 Catalase [E. coli]\n{}\n", seq)).unwrap();

    let records = read_fasta_file(&ref_faa).unwrap();
    build_index(&records, &default_shapes(), 2000, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();

    let queries = vec![ProteinRecord {
        id: "qry_1".to_string(),
        title: "qry_1 test".to_string(),
        seq: encode_seq(seq.as_bytes()),
    }];
    let opts = SearchOptions {
        max_target_seqs: 1,
        max_evalue: 1e-5,
        threads: 1,
        ..Default::default()
    };
    let hits = search_queries(&meta, &idx_path, &queries, &opts).unwrap();
    assert_eq!(hits.len(), 1);

    let line = format_outfmt6_line(&hits[0], &queries, &meta, &fields);
    let cols: Vec<&str> = line.split('\t').collect();
    assert_eq!(cols.len(), 12, "default -f 6 must emit 12 columns: {}", line);
    assert_eq!(cols[0], "qry_1");
    assert_eq!(cols[1], "ref_001");
    assert!((cols[2].parse::<f64>().unwrap() - 100.0).abs() < 1e-6);
    assert_eq!(cols[3].parse::<usize>().unwrap(), seq.len());
    assert_eq!(cols[4].parse::<usize>().unwrap(), 0);
    assert_eq!(cols[5].parse::<usize>().unwrap(), 0);
    assert_eq!(cols[6].parse::<usize>().unwrap(), 1);
    assert_eq!(cols[7].parse::<usize>().unwrap(), seq.len());
    assert_eq!(cols[8].parse::<usize>().unwrap(), 1);
    assert_eq!(cols[9].parse::<usize>().unwrap(), seq.len());
    assert!(cols[10].parse::<f64>().unwrap() < 1e-5);
    assert!(cols[11].parse::<f64>().unwrap() > 100.0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_spouge_fsc_evalue_matches_blastp_and_diamond_references() {
    // Verified reference outputs from both NCBI BLAST+ 2.12 (`blastp -comp_based_stats 0 -seg no`)
    // and DIAMOND 2.1 (`--masking 0 --comp-based-stats 0`) for BLOSUM62 (11, 1), db_residues = 1630.
    let cases: &[(usize, usize, i32, u64, f64, f64)] = &[
        (80, 80, 475, 1630, 3.82e-68, 0.02),
        (150, 150, 878, 1630, 2.24e-127, 0.02),
        (150, 150, 365, 1630, 3.13e-49, 0.02),
        (150, 150, 274, 1630, 1.86e-35, 0.02),
        (400, 400, 1175, 1630, 1.72e-164, 0.02),
        (400, 400, 707, 1630, 9.00e-94, 0.02),
        (80, 150, 35, 1630, 0.20, 0.05),
        (80, 1000, 35, 1630, 0.23, 0.05),
    ];

    for &(qlen, slen, raw_score, db_res, expected_ev, rel_tol) in cases {
        let got = evalue_spouge(raw_score, qlen, slen, db_res);
        let rel_err = (got - expected_ev).abs() / expected_ev;
        assert!(
            rel_err <= rel_tol,
            "Spouge FSC mismatch for (qlen={}, slen={}, S={}, db={}): got={:.3e}, ref={:.3e}, rel_err={:.4}",
            qlen,
            slen,
            raw_score,
            db_res,
            got,
            expected_ev,
            rel_err
        );
    }

    // Triage report reference score regime: 84.3 bits (raw=207) -> ~5.7e-26, 341 bits (raw=875) -> ~1.1e-126.
    assert!((bitscore(207) - 84.3).abs() < 0.3);
    assert!((bitscore(875) - 341.7).abs() < 0.8);
    let ev_207 = evalue_spouge(207, 150, 150, 425);
    let ev_875 = evalue_spouge(875, 179, 179, 314);
    assert!(
        (ev_207 - 5.68e-26).abs() / 5.68e-26 < 0.05,
        "84.3-bit FSC E-value got={:.3e} expected ~5.68e-26",
        ev_207
    );
    assert!(
        (ev_875 - 1.12e-126).abs() / 1.12e-126 < 0.05,
        "341-bit FSC E-value got={:.3e} expected ~1.12e-126",
        ev_875
    );

    // Subject length dependence: at identical score and db_residues, shorter subject gets smaller E-value.
    let ev_short_subj = evalue_spouge(150, 150, 150, 10_000);
    let ev_long_subj = evalue_spouge(150, 150, 1000, 10_000);
    assert!(
        ev_short_subj < ev_long_subj,
        "shorter subject ({:.3e}) must have tighter FSC E-value than longer subject ({:.3e})",
        ev_short_subj,
        ev_long_subj
    );
}

#[test]
fn test_seg_masking_and_cbs_reduce_low_complexity_and_biased_scores() {
    // 1. SEG + short-period repeat masking leaves normal globular proteins untouched
    //    while masking homopolymers and simple repeats to X (MASK_AA_IDX).
    let globular = encode_seq(b"MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE");
    let masked_glob = mask_low_complexity(&globular);
    assert_eq!(masked_glob, globular, "high-complexity globular protein must remain unmasked");

    let low_comp = encode_seq(b"MKVLAIGTGPVGRTVAQLARELGHQQQQQQQQQQQQQQQQQQQQGSGSGSGSGSGSGSGSGSGSVERDPKAFWYNQSTILVM");
    let masked_lc = mask_low_complexity(&low_comp);
    let n_masked = masked_lc.iter().filter(|&&b| b == MASK_AA_IDX).count();
    assert!(
        n_masked >= 35,
        "poly-Q and GS-repeat stretches must be masked (masked {} residues)",
        n_masked
    );

    let short_rep = encode_seq(b"VIGAGTVIGAGTVIGAGTVIGAGTVIGAGTVIGAGTVIGAGTVIGAGT");
    let masked_rep = mask_low_complexity(&short_rep);
    assert!(
        masked_rep.iter().filter(|&&b| b == MASK_AA_IDX).count() >= 30,
        "6-aa tandem repeat must be masked"
    );

    // 2. CBS ungapped lambda recovers canonical 0.3176 on standard background and drops on biased seqs.
    let bg_sum: f64 = BLOSUM62_BG.iter().sum();
    let mut bg_norm = [0.0_f64; 20];
    for i in 0..20 {
        bg_norm[i] = BLOSUM62_BG[i] / bg_sum;
    }
    let lam_std = compositional_ungapped_lambda(&bg_norm, &bg_norm);
    assert!(
        (lam_std - BLOSUM62_UNGAPPED_LAMBDA).abs() < 1e-6,
        "standard BLOSUM62 ungapped lambda got {:.6}",
        lam_std
    );

    let biased = encode_seq(
        b"AGPAGPGGAPAGPPGAAGAGPAGPGGAPAGPPGAAGAGPAGPGGAPAGPPGAAGAGPAGPGGAPAGPPGAAGAGPAGPGGAPAGPPGAAG",
    );
    let adj_glob = cbs_adjust_score(300, &globular, &globular);
    let adj_bias = cbs_adjust_score(300, &biased, &biased);
    assert!(
        adj_glob >= 260 && adj_glob <= 300,
        "CBS must preserve normal globular score: {}",
        adj_glob
    );
    assert!(
        adj_bias < 180,
        "CBS must strongly penalize compositionally biased self-hit: {}",
        adj_bias
    );

    // 3. End-to-end search: repetitive 180-aa protein scores much lower under default masking + CBS
    //    than with masking=false, comp_based_stats=false.
    let dir = tmp_dir("mask_cbs");
    let ref_faa = dir.join("refs.faa");
    let idx_path = dir.join("refs.pdbidx");

    let anchor = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE"; // 69 aa
    let rep_tail = "QQQQQQQQQQQQQQQQQQQQGSGSGSGSGSGSGSGSGSGSAAAAAAGGGGGGGGGGGGGGEEEEEEEEEEPPPPPPPPPPSSSSSSSSSSQQQQQQQQQQQQQQQQQQQQ"; // 110 aa
    let rep_prot = format!("{}{}", anchor, rep_tail); // 179 aa
    let norm_prot = "MTRPEQILVAFWGYHCKRNDSPTALVMEQFKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRN";

    fs::write(
        &ref_faa,
        format!(">rep_ref\n{}\n>norm_ref\n{}\n", rep_prot, norm_prot),
    )
    .unwrap();
    let records = read_fasta_file(&ref_faa).unwrap();
    build_index(&records, &default_shapes(), 2000, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();

    let queries = vec![
        ProteinRecord {
            id: "q_rep".to_string(),
            title: "q_rep".to_string(),
            seq: encode_seq(rep_prot.as_bytes()),
        },
        ProteinRecord {
            id: "q_norm".to_string(),
            title: "q_norm".to_string(),
            seq: encode_seq(norm_prot.as_bytes()),
        },
    ];

    let opts_raw = SearchOptions {
        max_target_seqs: 1,
        max_evalue: 1e-5,
        masking: false,
        comp_based_stats: false,
        threads: 1,
        ..Default::default()
    };
    let opts_default = SearchOptions {
        max_target_seqs: 1,
        max_evalue: 1e-5,
        threads: 1,
        ..Default::default()
    };
    assert!(opts_default.masking && opts_default.comp_based_stats);

    let hits_raw = search_queries(&meta, &idx_path, &queries, &opts_raw).unwrap();
    let hits_def = search_queries(&meta, &idx_path, &queries, &opts_default).unwrap();

    let raw_rep = hits_raw.iter().find(|h| h.query_idx == 0).expect("unmasked rep hit");
    let def_rep = hits_def.iter().find(|h| h.query_idx == 0).expect("masked anchor hit");
    assert!(
        raw_rep.bitscore > 300.0,
        "unmasked 179-aa repetitive self-hit should exceed 300 bits, got {:.1}",
        raw_rep.bitscore
    );
    assert!(
        def_rep.bitscore < raw_rep.bitscore * 0.60,
        "default masking+CBS must slash repetitive hit bitscore: default={:.1} vs raw={:.1}",
        def_rep.bitscore,
        raw_rep.bitscore
    );

    let raw_norm = hits_raw.iter().find(|h| h.query_idx == 1).expect("unmasked norm hit");
    let def_norm = hits_def.iter().find(|h| h.query_idx == 1).expect("default norm hit");
    assert!(
        def_norm.bitscore > raw_norm.bitscore * 0.85,
        "default masking+CBS must preserve normal globular hit: default={:.1} vs raw={:.1}",
        def_norm.bitscore,
        raw_norm.bitscore
    );

    let _ = fs::remove_dir_all(&dir);
}

fn make_stored_gzip_member(data: &[u8]) -> Vec<u8> {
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
    out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0xff]);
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
fn gzip_reader_rejects_partial_and_trailerless_members() {
    use protalign_rs::zlib::open_maybe_gzip;
    use std::io::Read;

    let dir = tmp_dir("gz_strict");
    let payload: Vec<u8> = b"row1\n".repeat(100);
    let gz_500 = make_stored_gzip_member(&payload);
    let gz_3 = make_stored_gzip_member(b"abc");

    // 1. Valid single member (500 bytes).
    let p_ok = dir.join("ok.gz");
    fs::write(&p_ok, &gz_500).unwrap();
    let mut out = Vec::new();
    open_maybe_gzip(&p_ok).unwrap().read_to_end(&mut out).unwrap();
    assert_eq!(out, payload);

    // 2. First 18 compressed bytes must error.
    let p_18 = dir.join("p18.gz");
    fs::write(&p_18, &gz_500[..18]).unwrap();
    let mut out2 = Vec::new();
    assert!(open_maybe_gzip(&p_18).unwrap().read_to_end(&mut out2).is_err());

    // 3. Missing 8-byte trailer must error.
    let p_notrail = dir.join("notrail.gz");
    fs::write(&p_notrail, &gz_500[..gz_500.len() - 8]).unwrap();
    let mut out3 = Vec::new();
    assert!(open_maybe_gzip(&p_notrail).unwrap().read_to_end(&mut out3).is_err());

    // 4. Complete 3-byte member followed by trailerless 500-byte member must error.
    let mut bad_concat = gz_3.clone();
    bad_concat.extend_from_slice(&gz_500[..gz_500.len() - 8]);
    let p_bad = dir.join("bad_concat.gz");
    fs::write(&p_bad, &bad_concat).unwrap();
    let mut out4 = Vec::new();
    assert!(open_maybe_gzip(&p_bad).unwrap().read_to_end(&mut out4).is_err());

    // 5. Complete concatenated members (3 + 500 = 503 bytes) succeed.
    let mut good_concat = gz_3;
    good_concat.extend_from_slice(&gz_500);
    let p_good = dir.join("good_concat.gz");
    fs::write(&p_good, &good_concat).unwrap();
    let mut out5 = Vec::new();
    open_maybe_gzip(&p_good).unwrap().read_to_end(&mut out5).unwrap();
    assert_eq!(out5.len(), 503);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn zero_and_negative_limits_rejected_consistently_on_empty_and_nonempty_inputs() {
    use std::process::Command;

    let dir = tmp_dir("zero_limits");
    let seq = "MKALIVLGLVLLSVTVQGKVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRDVRQYVQGCGV";
    let ref_fa = dir.join("ref.faa");
    let qry_fa = dir.join("qry.faa");
    let empty_fa = dir.join("empty.faa");
    let idx_path = dir.join("ref.pdbidx");
    fs::write(&ref_fa, format!(">s1\n{}\n", seq)).unwrap();
    fs::write(&qry_fa, format!(">q1\n{}\n", seq)).unwrap();
    fs::write(&empty_fa, "").unwrap();

    let records = protalign_rs::fasta::read_fasta_file(&ref_fa).unwrap();
    let shapes = default_shapes();
    protalign_rs::index::build_index_parallel(&records, &shapes, 2000, 1, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();
    let nonempty_q = protalign_rs::fasta::read_fasta_file(&qry_fa).unwrap();
    let empty_q: Vec<ProteinRecord> = Vec::new();

    // Library API rejects -k 0, -e 0, -e -1, -e NaN on both empty and nonempty query slices.
    let bad_opts = [
        SearchOptions {
            max_target_seqs: 0,
            ..Default::default()
        },
        SearchOptions {
            max_evalue: 0.0,
            ..Default::default()
        },
        SearchOptions {
            max_evalue: -1.0,
            ..Default::default()
        },
        SearchOptions {
            max_evalue: f64::NAN,
            ..Default::default()
        },
    ];
    for opts in &bad_opts {
        assert!(
            search_queries(&meta, &idx_path, &empty_q, opts).is_err(),
            "empty queries must reject {:?}",
            (opts.max_target_seqs, opts.max_evalue)
        );
        assert!(
            search_queries(&meta, &idx_path, &nonempty_q, opts).is_err(),
            "nonempty queries must reject {:?}",
            (opts.max_target_seqs, opts.max_evalue)
        );
    }

    // CLI rejects -k 0, -e 0, -e -1e-5, -e NaN before reading files on both empty and nonempty queries.
    let bin = env!("CARGO_BIN_EXE_protalign-rs");
    for qpath in [&empty_fa, &qry_fa] {
        for bad_flags in [
            &["-k", "0"][..],
            &["-e", "0"][..],
            &["-e", "-1e-5"][..],
            &["-e", "NaN"][..],
        ] {
            let out = Command::new(bin)
                .args(["blastp", "-d"])
                .arg(&idx_path)
                .arg("-q")
                .arg(qpath)
                .args(bad_flags)
                .output()
                .unwrap();
            assert!(
                !out.status.success(),
                "CLI must reject {:?} on {:?}",
                bad_flags,
                qpath
            );
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn fasta_invalid_utf8_preserves_ids_and_stitle_normalizes_tabs() {
    use protalign_rs::fasta::read_fasta_reader;
    use protalign_rs::search::{format_outfmt6_line, OutField, SearchHit};

    // 1. Valid ASCII IDs with 0xFF in description stay nonempty and distinct.
    let mut raw = Vec::new();
    raw.extend_from_slice(b">zz desc ");
    raw.push(0xff);
    raw.extend_from_slice(b"\nACDEFGHIKLMNPQRSTVWY\n>yy other ");
    raw.push(0xfe);
    raw.extend_from_slice(b"\nWYVTSRQPNMLKIHGFEDCA\n");

    let recs = read_fasta_reader(std::io::Cursor::new(raw)).unwrap();
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].id, "zz");
    assert_eq!(recs[1].id, "yy");
    assert_ne!(recs[0].id, recs[1].id);

    // 2. Tab in FASTA header (`>id\tdesc`) must not shift tabular outfmt 6 columns.
    let dir = tmp_dir("stitle_tabs");
    let idx_path = dir.join("tab.pdbidx");
    let tab_recs = read_fasta_reader(std::io::Cursor::new(
        b">id\tdesc\textra\nMKALIVLGLVLLSVTVQGKVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGY\n".as_slice(),
    ))
    .unwrap();
    assert_eq!(tab_recs[0].id, "id");
    assert!(!tab_recs[0].title.contains('\t'));

    let shapes = default_shapes();
    protalign_rs::index::build_index_parallel(&tab_recs, &shapes, 2000, 1, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();

    // Also test format_outfmt6_line directly when metadata title contains a raw tab.
    let mut meta_raw_tab = PdbIndexMeta::open(&idx_path).unwrap();
    meta_raw_tab.title_bytes = b"id\tdesc".to_vec();
    meta_raw_tab.title_offsets = vec![0, 7];

    let mock_hit = SearchHit {
        query_idx: 0,
        subject_idx: 0,
        raw_score: 100,
        bitscore: 50.0,
        evalue: 1.0,
        pident: 100.0,
        aln_len: 50,
        mismatches: 0,
        gap_opens: 0,
        qstart: 1,
        qend: 50,
        sstart: 1,
        send: 50,
        qlen: 50,
        slen: 50,
        qcovhsp: 100.0,
        scovhsp: 100.0,
    };
    let fields = [OutField::Qseqid, OutField::Stitle, OutField::Evalue];
    for m in [&meta, &meta_raw_tab] {
        let line = format_outfmt6_line(&mock_hit, &tab_recs, m, &fields);
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(
            cols.len(),
            3,
            "stitle with tabs must not shift outfmt 6 columns: {:?}",
            line
        );
        assert_eq!(cols[0], "id");
        assert!(!cols[1].contains('\t'));
        assert_eq!(cols[2], "1.0000");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_banded_gotoh_simd_matches_scalar_exactly() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let mut scratch_simd = AlignScratch::default();
    let mut scratch_scalar = AlignScratch::default();

    // Test a wide matrix of sequence lengths, alphabets (including X/*), indels, and band edges
    // covering widths both below, equal to, and non-multiples of 16.
    for case in 0..400usize {
        let q_len = match case {
            0 => 0,
            1 => 1,
            2 => 16,
            3 => 17,
            4 => 31,
            5 => 32,
            6 => 33,
            _ => 5 + rng.next_usize(180),
        };
        let mut q = Vec::with_capacity(q_len);
        for _ in 0..q_len {
            q.push(rng.next_usize(ALPHABET_SIZE) as u8);
        }

        // Mix homologous mutated+indel pairs with unrelated random pairs.
        let s = if case % 2 == 0 && q_len > 0 {
            let mut base = mutate_protein_blosum(&q, 0.35 + 0.55 * rng.next_f64(), &mut rng);
            // Inject random insertions/deletions to exercise E and F gap states + affine extensions.
            if base.len() > 20 {
                let del_pos = rng.next_usize(base.len() - 10);
                let del_len = 1 + rng.next_usize(8);
                base.drain(del_pos..del_pos + del_len);
            }
            if base.len() > 10 {
                let ins_pos = rng.next_usize(base.len());
                let ins_len = 1 + rng.next_usize(10);
                for _ in 0..ins_len {
                    base.insert(ins_pos, rng.next_usize(20) as u8);
                }
            }
            base
        } else {
            let s_len = if case == 0 { 10 } else { 1 + rng.next_usize(180) };
            (0..s_len).map(|_| rng.next_usize(ALPHABET_SIZE) as u8).collect()
        };

        let center = (rng.next_usize(41) as i32) - 20;
        let half_w = match case % 7 {
            0 => 0,
            1 => 7,
            2 => 15,
            3 => 16,
            4 => 17,
            5 => 31,
            _ => 1 + rng.next_usize(60) as i32,
        };
        let d_lo = center - half_w;
        let d_hi = center + half_w + (case as i32 % 3);

        let expected_sc = banded_gotoh_score_only_scalar(&q, &s, d_lo, d_hi, &mut scratch_scalar);
        let got_sc = banded_gotoh_score_only(&q, &s, d_lo, d_hi, &mut scratch_simd);
        let got_max = banded_gotoh_max_score(&q, &s, d_lo, d_hi, &mut scratch_simd);
        assert_eq!(
            got_sc, expected_sc,
            "score_only mismatch on case {} (m={}, n={}, d=[{}, {}])",
            case, q.len(), s.len(), d_lo, d_hi
        );
        assert_eq!(
            got_max, expected_sc.0,
            "max_score mismatch on case {} (m={}, n={}, d=[{}, {}])",
            case, q.len(), s.len(), d_lo, d_hi
        );

        let expected_aln = banded_gotoh_align_scalar(&q, &s, d_lo, d_hi, &mut scratch_scalar);
        let got_aln = banded_gotoh_align(&q, &s, d_lo, d_hi, &mut scratch_simd);
        assert_eq!(
            got_aln, expected_aln,
            "align mismatch on case {} (m={}, n={}, d=[{}, {}])",
            case, q.len(), s.len(), d_lo, d_hi
        );
    }
}

#[test]
fn test_makedb_parallel_matches_single_thread_bytes() {
    let mut rng = Rng(0x1234_5678_9abc_def0);
    let mut records = Vec::with_capacity(320);
    for i in 0..320usize {
        let len = 40 + rng.next_usize(120);
        let seq: Vec<u8> = (0..len).map(|_| rng.next_usize(20) as u8).collect();
        records.push(ProteinRecord {
            id: format!("prot_{}", i),
            title: format!("prot_{} synthetic", i),
            seq,
        });
    }
    let dir = tmp_dir("makedb_det");
    let p1 = dir.join("t1.pdbidx");
    let p4 = dir.join("t4.pdbidx");
    let shapes = default_shapes();
    let r1 = protalign_rs::index::build_index_parallel(&records, &shapes, 2000, 1, &p1).unwrap();
    let r4 = protalign_rs::index::build_index_parallel(&records, &shapes, 2000, 4, &p4).unwrap();
    assert_eq!(r1, r4);
    assert_eq!(fs::read(&p1).unwrap(), fs::read(&p4).unwrap());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_seed_only_soft_masking_preserves_pident_and_blocks_pure_repeat_seeds() {
    let dir = tmp_dir("soft_mask");
    let ref_faa = dir.join("refs.faa");
    let idx_path = dir.join("refs.pdbidx");

    // Protein with globular flanks and an internal homopolymer tract:
    // seeding happens on the flanks, while alignment keeps the unmasked sequence (100% identity).
    let flank_a = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE";
    let poly_q = "QQQQQQQQQQQQQQQQQQQQ";
    let flank_b = "MTRPEQILVAFWGYHCKRNDSPTALVMEQFKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRN";
    let mixed = format!("{}{}{}", flank_a, poly_q, flank_b);
    let pure_rep = "QQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQ";

    fs::write(
        &ref_faa,
        format!(">mixed_ref\n{}\n>pure_rep_ref\n{}\n", mixed, pure_rep),
    )
    .unwrap();
    let records = read_fasta_file(&ref_faa).unwrap();
    build_index(&records, &default_shapes(), 2000, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();

    let queries = vec![
        ProteinRecord {
            id: "q_mixed".to_string(),
            title: "q_mixed".to_string(),
            seq: encode_seq(mixed.as_bytes()),
        },
        ProteinRecord {
            id: "q_pure_rep".to_string(),
            title: "q_pure_rep".to_string(),
            seq: encode_seq(pure_rep.as_bytes()),
        },
    ];

    let opts = SearchOptions {
        max_target_seqs: 5,
        max_evalue: 1e-5,
        masking: true,
        comp_based_stats: true,
        threads: 1,
        ..Default::default()
    };
    let hits = search_queries(&meta, &idx_path, &queries, &opts).unwrap();

    let mixed_hit = hits
        .iter()
        .find(|h| h.query_idx == 0)
        .expect("mixed protein with globular flanks must be found");
    assert!(
        (mixed_hit.pident - 100.0).abs() < 1e-6,
        "seed-only soft-masking must preserve 100% identity across internal low-complexity tract, got {:.2}%",
        mixed_hit.pident
    );
    assert!(
        !hits.iter().any(|h| h.query_idx == 1),
        "purely low-complexity query must generate zero seeds under masking=true"
    );

    let _ = fs::remove_dir_all(&dir);
}


#[test]
fn test_batched_and_duplicate_queries_match_single_searches() {
    let dir = tmp_dir("batches");
    let ref_faa = dir.join("refs.faa");
    let idx_path = dir.join("refs.pdbidx");
    let aa = b"ACDEFGHIKLMNPQRSTVWY";
    let mut x = 12345u64;
    let mut next = |n: usize| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x % n as u64) as usize
    };
    let refs: Vec<Vec<u8>> = (0..200)
        .map(|_| (0..80).map(|_| aa[next(20)]).collect())
        .collect();
    let mut fa = String::new();
    for (i, r) in refs.iter().enumerate() {
        fa += &format!(">r{}\n{}\n", i, std::str::from_utf8(r).unwrap());
    }
    fs::write(&ref_faa, fa).unwrap();
    build_index(&read_fasta_file(&ref_faa).unwrap(), &default_shapes(), 2000, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();

    // More distinct queries than the first batch holds, then repeats of earlier ones.
    let mut queries: Vec<ProteinRecord> = (0..19_000)
        .map(|i| {
            let mut s = refs[next(200)].clone();
            for _ in 0..6 {
                s[next(80)] = aa[next(20)];
            }
            ProteinRecord { id: format!("q{}", i), title: String::new(), seq: encode_seq(&s) }
        })
        .collect();
    for i in 0..500 {
        let mut q = queries[i * 37].clone();
        q.id = format!("dup{}", i);
        queries.push(q);
    }
    let opts = SearchOptions { max_target_seqs: 3, threads: 4, max_candidate_bytes: 1, ..Default::default() };
    let hits = search_queries(&meta, &idx_path, &queries, &opts).unwrap();
    assert!(hits.windows(2).all(|w| w[0].query_idx <= w[1].query_idx));
    let key = |h: &protalign_rs::search::SearchHit| (h.subject_idx, h.raw_score, h.qstart, h.qend, h.sstart, h.send);
    for qi in (0..queries.len()).step_by(97).chain([16_383, 16_384, 17_408, 19_499]) {
        let alone = search_queries(&meta, &idx_path, &queries[qi..qi + 1], &opts).unwrap();
        let batched: Vec<_> = hits.iter().filter(|h| h.query_idx == qi).map(key).collect();
        assert!(!alone.is_empty());
        assert_eq!(batched, alone.iter().map(key).collect::<Vec<_>>(), "query {}", qi);
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_family_larger_than_seed_cap_is_still_found() {
    let dir = tmp_dir("thin");
    let (ref_faa, idx_path) = (dir.join("refs.faa"), dir.join("refs.pdbidx"));
    let core = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE";
    let other = "MTRPEQILVAFWGYHCKRNDSPTALVMEQFKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRN";
    let mut fa: String = (0..300).map(|i| format!(">fam{}\n{}\n", i, core)).collect();
    fa += &format!(">single\n{}\n", other);
    fs::write(&ref_faa, fa).unwrap();
    build_index(&read_fasta_file(&ref_faa).unwrap(), &default_shapes(), 20, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();
    let q = |s: &str| ProteinRecord { id: "q".into(), title: "q".into(), seq: encode_seq(s.as_bytes()) };
    let opts = SearchOptions { max_target_seqs: 100, ..Default::default() };
    let hits = search_queries(&meta, &idx_path, &[q(core), q(other)], &opts).unwrap();
    // The cap bounds the family to the same 20 members at every seed.
    assert_eq!(hits.iter().filter(|h| h.query_idx == 0).count(), 20);
    assert_eq!(hits.iter().filter(|h| h.query_idx == 1).count(), 1);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_coverage_cutoff_reaches_past_better_scoring_long_subjects() {
    let dir = tmp_dir("coverage");
    let (ref_faa, idx_path) = (dir.join("refs.faa"), dir.join("refs.pdbidx"));
    let q = "MKVLAIGTGPVGRTVAQLARELGHEVTVVERDPKAFWYNQSTILVMCHGAKDLFPWYRQSTVMLKCHDE";
    let pad = "TRPEQILVAFWGYHCKRNDSPTALVMEQFKWYGHPCDRSNTILVMQAKRWYFGHCPEDSTALVMIKRNGSTPLIVEQRAKDNWYF";
    // Same length as the query but a weaker match than every long protein containing it exactly.
    let mut weak = q.as_bytes().to_vec();
    for i in (5..65).step_by(9) {
        weak[i] = if weak[i] == b'A' { b'S' } else { b'A' };
    }
    let mut fa: String = (0..200).map(|i| format!(">long{}\n{}{}{}\n", i, pad, q, pad)).collect();
    fa += &format!(">fits\n{}\n", String::from_utf8(weak).unwrap());
    fs::write(&ref_faa, fa).unwrap();
    build_index(&read_fasta_file(&ref_faa).unwrap(), &default_shapes(), 2000, &idx_path).unwrap();
    let meta = PdbIndexMeta::open(&idx_path).unwrap();
    let query = [ProteinRecord { id: "q".into(), title: "q".into(), seq: encode_seq(q.as_bytes()) }];
    let top = |min_scov| {
        let opts = SearchOptions { max_target_seqs: 1, min_qcov: 80.0, min_scov, ..Default::default() };
        let hits = search_queries(&meta, &idx_path, &query, &opts).unwrap();
        hits.iter().map(|h| meta.id(h.subject_idx).to_string()).collect::<Vec<_>>()
    };
    assert_eq!(top(80.0), ["fits"]);
    assert!(top(0.0)[0].starts_with("long"));
    let _ = fs::remove_dir_all(&dir);
}
