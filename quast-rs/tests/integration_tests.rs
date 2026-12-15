//! Comprehensive unit and integration tests for `quast-rs`.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use quast_rs::cli::Config;
use quast_rs::gz::write_gzip_file;
use quast_rs::run_pipeline;
use quast_rs::seq::FastaRecord;
use quast_rs::stats::compute_ref_free_from_records;

static TMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn make_temp_dir(tag: &str) -> PathBuf {
    let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "quast_rs_test_{}_{}_{}",
        std::process::id(),
        id,
        tag
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create temp test dir");
    dir
}

/// Deterministic xorshift64 pseudo-random DNA generator.
fn gen_dna(len: usize, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut x = seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        seq.push(BASES[(x & 3) as usize]);
    }
    seq
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        })
        .collect()
}

fn write_fasta(path: &Path, recs: &[(&str, &[u8])]) {
    let mut buf = Vec::new();
    for (name, seq) in recs {
        buf.extend_from_slice(b">");
        buf.extend_from_slice(name.as_bytes());
        buf.push(b'\n');
        for chunk in seq.chunks(80) {
            buf.extend_from_slice(chunk);
            buf.push(b'\n');
        }
    }
    fs::write(path, buf).expect("write fasta");
}

fn mutate_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        b'T' => b'A',
        _ => b'A',
    }
}

#[test]
fn test_ref_free_exact_metrics() {
    // Contig lengths: 60000, 30000, 10000, 300 (filtered by min_contig=500).
    // Kept total = 100000.
    // N50: cum(60000) >= 50000 -> N50 = 60000, L50 = 1.
    // N75: cum(60000+30000=90000) >= 75000 -> N75 = 30000, L75 = 2.
    // N90: cum(90000) >= 90000 -> N90 = 30000, L90 = 2.
    // auN = (60000^2 + 30000^2 + 10000^2) / 100000 = 46000.0.
    let mut c1 = vec![b'G'; 30_000];
    c1.extend(vec![b'A'; 29_900]);
    c1.extend(vec![b'N'; 100]); // 100 Ns total -> 100.0 N's per 100 kbp
    let mut c2 = vec![b'C'; 15_000];
    c2.extend(vec![b'T'; 15_000]);
    let mut c3 = vec![b'G'; 5_000];
    c3.extend(vec![b'A'; 5_000]);
    let c4 = vec![b'A'; 300]; // below min_contig=500

    let recs = vec![
        FastaRecord {
            name: "c1".into(),
            desc: "circular=true".into(),
            seq: c1,
        },
        FastaRecord {
            name: "c2".into(),
            desc: "".into(),
            seq: c2,
        },
        FastaRecord {
            name: "c3".into(),
            desc: "".into(),
            seq: c3,
        },
        FastaRecord {
            name: "c4_short".into(),
            desc: "".into(),
            seq: c4,
        },
    ];

    let st = compute_ref_free_from_records(&recs, "test_asm", 500);
    assert_eq!(st.num_contigs, 3);
    assert_eq!(st.total_length, 100_000);
    assert_eq!(st.largest_contig, 60_000);
    assert_eq!(st.contigs_ge, [4, 3, 3, 3, 3, 2, 1]);
    assert_eq!(
        st.length_ge,
        [100_300, 100_000, 100_000, 100_000, 100_000, 90_000, 60_000]
    );
    assert_eq!(st.n50, 60_000);
    assert_eq!(st.l50, 1);
    assert_eq!(st.n75, 30_000);
    assert_eq!(st.l75, 2);
    assert_eq!(st.n90, 30_000);
    assert_eq!(st.l90, 2);
    assert!((st.aun - 46_000.0).abs() < 1e-6);
    // GC = (30000 + 15000 + 5000) / (100000 - 100) = 50000 / 99900 * 100
    let expected_gc = 100.0 * 50_000.0 / 99_900.0;
    assert!((st.gc_percent - expected_gc).abs() < 1e-6);
    assert_eq!(st.n_count, 100);
    assert!((st.ns_per_100kbp - 100.0).abs() < 1e-6);
    assert_eq!(st.circular_header_contigs, 1);
    assert!(st.homopolymer_runs_ge10 >= 6);
}

#[test]
fn test_planted_clean_genome_fraction_and_nga50() {
    let dir = make_temp_dir("clean");
    let ref_seq = gen_dna(60_000, 101);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Split cleanly into 3 contigs: 35 kb (+), 15 kb (- RC), 10 kb (+).
    let c1 = &ref_seq[0..35_000];
    let c2 = revcomp(&ref_seq[35_000..50_000]);
    let c3 = &ref_seq[50_000..60_000];
    let asm_path = dir.join("asm.fa");
    write_fasta(&asm_path, &[("ctg1", c1), ("ctg2_rc", &c2), ("ctg3", c3)]);

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["clean_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline clean");
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert!((ev.genome_fraction - 100.0).abs() < 1e-4, "GF={}", ev.genome_fraction);
    assert!((ev.duplication_ratio - 1.0).abs() < 1e-4, "dup={}", ev.duplication_ratio);
    assert_eq!(ev.extensive_misassemblies, 0);
    assert_eq!(ev.local_misassemblies, 0);
    assert_eq!(ev.nga50, 35_000);
    assert_eq!(ev.na50, 35_000);
    assert_eq!(ev.lga50, 1);
    assert_eq!(ev.total_mismatches, 0);
    assert_eq!(ev.total_indels, 0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_planted_relocation() {
    let dir = make_temp_dir("relocation");
    let ref_seq = gen_dna(50_000, 202);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Contig joins [0..15000) + [17500..32500): 2500 bp deletion/relocation (> 1000 bp).
    let mut reloc_ctg = Vec::with_capacity(30_000);
    reloc_ctg.extend_from_slice(&ref_seq[0..15_000]);
    reloc_ctg.extend_from_slice(&ref_seq[17_500..32_500]);
    let clean_ctg = &ref_seq[32_500..50_000];

    let asm_path = dir.join("asm.fa");
    write_fasta(&asm_path, &[("reloc_ctg", &reloc_ctg), ("clean_ctg", clean_ctg)]);

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["reloc_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline reloc");
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert_eq!(ev.relocations, 1);
    assert_eq!(ev.inversions, 0);
    assert_eq!(ev.translocations, 0);
    assert_eq!(ev.extensive_misassemblies, 1);
    assert_eq!(ev.misassembled_contigs, 1);
    assert_eq!(ev.local_misassemblies, 0);
    // Breaking 30 kb contig into two 15 kb blocks drops NA50 from 30000 to 15000.
    assert_eq!(results[0].ref_free.n50, 30_000);
    assert!(ev.na50 <= 17_500 && ev.na50 >= 14_990, "NA50={}", ev.na50);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_planted_inversion() {
    let dir = make_temp_dir("inversion");
    let ref_seq = gen_dna(40_000, 303);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Contig joins [0..20000) forward + RC([20000..40000)).
    let mut inv_ctg = Vec::with_capacity(40_000);
    inv_ctg.extend_from_slice(&ref_seq[0..20_000]);
    inv_ctg.extend_from_slice(&revcomp(&ref_seq[20_000..40_000]));

    let asm_path = dir.join("asm.fa");
    write_fasta(&asm_path, &[("inv_ctg", &inv_ctg)]);

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["inv_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline inv");
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert_eq!(ev.inversions, 1);
    assert_eq!(ev.relocations, 0);
    assert_eq!(ev.translocations, 0);
    assert_eq!(ev.extensive_misassemblies, 1);
    assert!((ev.genome_fraction - 100.0).abs() < 0.1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_planted_translocation() {
    let dir = make_temp_dir("translocation");
    let chr1 = gen_dna(30_000, 404);
    let chr2 = gen_dna(30_000, 505);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &chr1), ("chr2", &chr2)]);

    // Single-species multi-chromosome chimeric contig: chr1[0..15000) + chr2[0..15000).
    let mut trans_ctg = Vec::with_capacity(30_000);
    trans_ctg.extend_from_slice(&chr1[0..15_000]);
    trans_ctg.extend_from_slice(&chr2[0..15_000]);

    let asm_path = dir.join("asm.fa");
    write_fasta(&asm_path, &[("trans_ctg", &trans_ctg)]);

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["trans_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline trans");
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert_eq!(ev.translocations, 1);
    assert_eq!(ev.interspecies_translocations, 0);
    assert_eq!(ev.extensive_misassemblies, 1);
    assert_eq!(ev.relocations, 0);
    assert_eq!(ev.inversions, 0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_planted_local_misassembly() {
    let dir = make_temp_dir("local_mis");
    let ref_seq = gen_dna(50_000, 606);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Contig 1: 300 bp deletion (85 < 300 <= 1000).
    let mut ctg_del = Vec::new();
    ctg_del.extend_from_slice(&ref_seq[0..10_000]);
    ctg_del.extend_from_slice(&ref_seq[10_300..22_000]);

    // Contig 2: 300 bp foreign insertion (85 < 300 <= 1000).
    let ins_seq = gen_dna(300, 777);
    let mut ctg_ins = Vec::new();
    ctg_ins.extend_from_slice(&ref_seq[25_000..35_000]);
    ctg_ins.extend_from_slice(&ins_seq);
    ctg_ins.extend_from_slice(&ref_seq[35_000..48_000]);

    let asm_path = dir.join("asm.fa");
    write_fasta(&asm_path, &[("ctg_del300", &ctg_del), ("ctg_ins300", &ctg_ins)]);

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["local_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline local");
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert_eq!(ev.extensive_misassemblies, 0);
    assert_eq!(ev.local_misassemblies, 2, "events={:?}", ev.events);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_planted_snps_and_indels_rate() {
    let dir = make_temp_dir("snps_indels");
    let ref_seq = gen_dna(100_000, 808);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Introduce 1% SNPs (1 every 100 bp, skipping boundaries) + 40 2-bp deletions every 2500 bp.
    let mut mutated = Vec::with_capacity(100_000);
    let mut planted_snps = 0usize;
    let mut planted_indels = 0usize;
    let mut i = 0usize;
    while i < ref_seq.len() {
        if i >= 1000 && i + 1000 < ref_seq.len() && i % 2500 == 50 {
            // 2-bp deletion.
            i += 2;
            planted_indels += 1;
            continue;
        }
        let mut b = ref_seq[i];
        if i >= 50 && i + 50 < ref_seq.len() && i % 100 == 0 {
            b = mutate_base(b);
            planted_snps += 1;
        }
        mutated.push(b);
        i += 1;
    }

    let asm_path = dir.join("asm.fa");
    write_fasta(&asm_path, &[("mut_ctg", &mutated)]);

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["mut_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline snps");
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert_eq!(ev.extensive_misassemblies, 0);
    assert!(ev.genome_fraction > 99.5, "GF={}", ev.genome_fraction);
    let expected_mm_rate = (planted_snps as f64) * 100_000.0 / 100_000.0;
    let expected_ind_rate = (planted_indels as f64) * 100_000.0 / 100_000.0;
    assert!(
        (ev.mismatches_per_100kbp - expected_mm_rate).abs() < 40.0,
        "got mm_rate={:.2}, expected ~{:.2}",
        ev.mismatches_per_100kbp,
        expected_mm_rate
    );
    assert!(
        (ev.indels_per_100kbp - expected_ind_rate).abs() < 5.0,
        "got ind_rate={:.2}, expected ~{:.2}",
        ev.indels_per_100kbp,
        expected_ind_rate
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_metaquast_interspecies_chimera_and_matrices() {
    let dir = make_temp_dir("metaquast");
    let refs_dir = dir.join("refs");
    fs::create_dir_all(&refs_dir).unwrap();

    let sp_a = gen_dna(40_000, 901);
    let sp_b = gen_dna(40_000, 902);
    write_fasta(&refs_dir.join("Species_Alpha.fasta"), &[("alpha_chr", &sp_a)]);
    write_fasta(&refs_dir.join("Species_Beta.fasta"), &[("beta_chr", &sp_b)]);

    // Contig 1: clean Species_Alpha[0..25000).
    // Contig 2: clean Species_Beta[0..25000).
    // Contig 3: interspecies chimera Alpha[25000..40000) + Beta[25000..40000).
    let mut chimera = Vec::new();
    chimera.extend_from_slice(&sp_a[25_000..40_000]);
    chimera.extend_from_slice(&sp_b[25_000..40_000]);

    let asm_path = dir.join("meta_asm.fa");
    write_fasta(
        &asm_path,
        &[
            ("alpha_clean", &sp_a[0..25_000]),
            ("beta_clean", &sp_b[0..25_000]),
            ("chimera_ab", &chimera),
        ],
    );

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["meta_asm".into()];
    cfg.refs_dir = Some(refs_dir);
    cfg.output_dir = dir.join("out");

    let (results, idx_opt) = run_pipeline(&cfg).expect("pipeline metaquast");
    assert!(idx_opt.as_ref().unwrap().is_metaquast());
    let ev = results[0].ref_eval.as_ref().expect("ref_eval");

    assert_eq!(ev.interspecies_translocations, 1);
    assert_eq!(ev.extensive_misassemblies, 1);
    assert_eq!(ev.per_species.len(), 2);
    for sp in &ev.per_species {
        assert!((sp.genome_fraction - 100.0).abs() < 0.2, "sp={} GF={}", sp.species_name, sp.genome_fraction);
        assert_eq!(sp.interspecies_translocations, 1);
    }

    // Verify metaQUAST combined_reference matrix files exist and list both species.
    let comb = cfg.output_dir.join("combined_reference");
    for f in &[
        "genome_fraction.tsv",
        "misassemblies.tsv",
        "nga50.tsv",
        "duplication_ratio.tsv",
        "summary.tsv",
    ] {
        let content = fs::read_to_string(comb.join(f)).expect(f);
        assert!(content.contains("Species_Alpha"), "missing Alpha in {}", f);
        assert!(content.contains("Species_Beta"), "missing Beta in {}", f);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_input_valid_svg_and_json() {
    let dir = make_temp_dir("gzip_svg_json");
    let ref_seq = gen_dna(30_000, 1234);
    let mut ref_fa = Vec::new();
    ref_fa.extend_from_slice(b">ref1\n");
    ref_fa.extend_from_slice(&ref_seq);
    ref_fa.push(b'\n');
    let ref_gz = dir.join("ref.fa.gz");
    write_gzip_file(&ref_gz, &ref_fa).expect("write ref.fa.gz");

    let mut asm_fa = Vec::new();
    asm_fa.extend_from_slice(b">ctg1\n");
    asm_fa.extend_from_slice(&ref_seq[0..18_000]);
    asm_fa.extend_from_slice(b"\n>ctg2\n");
    asm_fa.extend_from_slice(&ref_seq[18_000..30_000]);
    asm_fa.push(b'\n');
    let asm_gz = dir.join("asm.fa.gz");
    write_gzip_file(&asm_gz, &asm_fa).expect("write asm.fa.gz");

    let svg_out = dir.join("custom_plot.svg");
    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_gz];
    cfg.labels = vec!["gz_asm".into()];
    cfg.references = vec![ref_gz];
    cfg.output_dir = dir.join("out");
    cfg.svg_path = Some(svg_out.clone());

    let (results, _) = run_pipeline(&cfg).expect("pipeline gzip");
    let ev = results[0].ref_eval.as_ref().unwrap();
    assert!((ev.genome_fraction - 100.0).abs() < 1e-4);
    assert_eq!(ev.nga50, 18_000);

    // Validate standalone SVG has zero external URLs (only standard SVG XML namespace).
    let svg = fs::read_to_string(&svg_out).expect("read svg");
    assert!(svg.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    assert!(svg.trim_end().ends_with("</svg>"));
    let stripped = svg.replace("xmlns=\"http://www.w3.org/2000/svg\"", "");
    assert!(!stripped.contains("http://"), "unexpected external http URL in SVG");
    assert!(!stripped.contains("https://"), "unexpected external https URL in SVG");
    assert!(svg.contains("gz_asm"));

    // Validate JSON report structure and balanced delimiters.
    let json = fs::read_to_string(cfg.output_dir.join("report.json")).expect("read report.json");
    assert!(json.starts_with('{') && json.trim_end().ends_with('}'));
    assert!(json.contains("\"tool\": \"quast-rs\""));
    assert!(json.contains("\"genome_fraction\": 100.0000"));
    assert!(json.contains("\"nga50\": 18000"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_thread_determinism_t1_vs_t2() {
    let dir = make_temp_dir("determinism");
    let refs_dir = dir.join("refs");
    fs::create_dir_all(&refs_dir).unwrap();

    let sp1 = gen_dna(50_000, 5001);
    let sp2 = gen_dna(50_000, 5002);
    write_fasta(&refs_dir.join("Sp1.fa"), &[("sp1_chr", &sp1)]);
    write_fasta(&refs_dir.join("Sp2.fa"), &[("sp2_chr", &sp2)]);

    let mut c_mut = sp1[0..25_000].to_vec();
    for pos in (200..24_800).step_by(200) {
        c_mut[pos] = mutate_base(c_mut[pos]);
    }
    let mut c_reloc = Vec::new();
    c_reloc.extend_from_slice(&sp1[25_000..35_000]);
    c_reloc.extend_from_slice(&sp1[38_000..49_000]);
    let mut c_chim = Vec::new();
    c_chim.extend_from_slice(&sp1[40_000..50_000]);
    c_chim.extend_from_slice(&sp2[0..15_000]);
    let c_rc = revcomp(&sp2[15_000..48_000]);
    let c_unaligned = gen_dna(2_000, 9999);

    let asm_path = dir.join("asm.fa");
    write_fasta(
        &asm_path,
        &[
            ("c_mut", &c_mut),
            ("c_reloc", &c_reloc),
            ("c_chim", &c_chim),
            ("c_rc", &c_rc),
            ("c_unaligned", &c_unaligned),
        ],
    );

    let out1 = dir.join("out_t1");
    let out2 = dir.join("out_t2");

    for (t, out) in [(1usize, &out1), (2usize, &out2)] {
        let mut cfg = Config::default();
        cfg.assemblies = vec![asm_path.clone()];
        cfg.labels = vec!["det_asm".into()];
        cfg.refs_dir = Some(refs_dir.clone());
        cfg.output_dir = out.clone();
        cfg.threads = t;
        run_pipeline(&cfg).expect("pipeline det");
    }

    for rel in &[
        "report.tsv",
        "transposed_report.tsv",
        "misassemblies.tsv",
        "report.svg",
        "combined_reference/genome_fraction.tsv",
        "combined_reference/misassemblies.tsv",
        "combined_reference/nga50.tsv",
        "combined_reference/summary.tsv",
    ] {
        let b1 = fs::read_to_string(out1.join(rel)).expect(rel);
        let b2 = fs::read_to_string(out2.join(rel)).expect(rel);
        assert_eq!(b1, b2, "mismatch between --threads 1 and --threads 2 in {}", rel);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_unaligned_and_partially_unaligned_contigs() {
    let dir = make_temp_dir("unaligned");
    let ref_seq = gen_dna(30_000, 7001);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // 1 clean contig, 1 fully unaligned contig (3000 bp), 1 partially unaligned contig (10 kb ref + 2 kb foreign).
    let unaligned = gen_dna(3_000, 7002);
    let mut partial = Vec::new();
    partial.extend_from_slice(&ref_seq[0..10_000]);
    partial.extend_from_slice(&gen_dna(2_000, 7003));

    let asm_path = dir.join("asm.fa");
    write_fasta(
        &asm_path,
        &[
            ("clean", &ref_seq[10_000..30_000]),
            ("fully_unaligned", &unaligned),
            ("partially_unaligned", &partial),
        ],
    );

    let mut cfg = Config::default();
    cfg.assemblies = vec![asm_path];
    cfg.labels = vec!["unaligned_asm".into()];
    cfg.references = vec![ref_path];
    cfg.output_dir = dir.join("out");

    let (results, _) = run_pipeline(&cfg).expect("pipeline unaligned");
    let ev = results[0].ref_eval.as_ref().unwrap();

    assert_eq!(ev.fully_unaligned_contigs, 1);
    assert_eq!(ev.partially_unaligned_contigs, 1);
    assert!(
        ev.unaligned_length >= 4_950 && ev.unaligned_length <= 5_050,
        "unaligned_length={}",
        ev.unaligned_length
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_multi_assembly_and_transposed_report() {
    let dir = make_temp_dir("cli_multi");
    let a1 = dir.join("a1.fa");
    let a2 = dir.join("a2.fa");
    write_fasta(&a1, &[("c1", &gen_dna(12_000, 81)), ("c2", &gen_dna(8_000, 82))]);
    write_fasta(&a2, &[("c1", &gen_dna(20_000, 83))]);

    let out_dir = dir.join("out");
    let svg_path = dir.join("multi.svg");
    let args = vec![
        "quast-rs".to_string(),
        "-o".into(),
        out_dir.to_string_lossy().into_owned(),
        "-l".into(),
        "AsmOne,AsmTwo".into(),
        "-m".into(),
        "500".into(),
        "-t".into(),
        "2".into(),
        "--svg".into(),
        svg_path.to_string_lossy().into_owned(),
        a1.to_string_lossy().into_owned(),
        a2.to_string_lossy().into_owned(),
    ];
    let cfg = quast_rs::cli::parse_args(args)
        .expect("parse_args")
        .expect("config");
    run_pipeline(&cfg).expect("pipeline multi");

    let report = fs::read_to_string(out_dir.join("report.tsv")).unwrap();
    let transposed = fs::read_to_string(out_dir.join("transposed_report.tsv")).unwrap();
    let r_lines: Vec<Vec<&str>> = report.lines().map(|l| l.split('\t').collect()).collect();
    let t_lines: Vec<Vec<&str>> = transposed.lines().map(|l| l.split('\t').collect()).collect();

    assert_eq!(r_lines[0], vec!["Assembly", "AsmOne", "AsmTwo"]);
    assert_eq!(t_lines.len(), 3);
    assert_eq!(t_lines[0].len(), r_lines.len());
    for (ri, row) in r_lines.iter().enumerate() {
        for (ci, &cell) in row.iter().enumerate() {
            assert_eq!(t_lines[ci][ri], cell);
        }
    }

    let svg = fs::read_to_string(&svg_path).unwrap();
    assert!(svg.contains("AsmOne") && svg.contains("AsmTwo"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_circular_reference_origin_span_forward_and_rc() {
    let dir = make_temp_dir("circular_origin");
    let ref_seq = gen_dna(100_000, 4242);
    let ref_path = dir.join("ref2.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Rotate 100 kb circular chromosome by 40 kb (forward and reverse complement).
    let mut rotated_fwd = Vec::with_capacity(100_000);
    rotated_fwd.extend_from_slice(&ref_seq[40_000..100_000]);
    rotated_fwd.extend_from_slice(&ref_seq[0..40_000]);
    let rotated_rc = revcomp(&rotated_fwd);

    let asm_fwd = dir.join("asm_fwd.fa");
    let asm_rc = dir.join("asm_rc.fa");
    write_fasta(&asm_fwd, &[("rot_fwd", &rotated_fwd)]);
    write_fasta(&asm_rc, &[("rot_rc", &rotated_rc)]);

    // Default prokaryotic (circular) mode: 0 misassemblies, NGA50 = 100,000, Largest alignment = 100,000.
    for (asm_path, lbl) in [(&asm_fwd, "fwd"), (&asm_rc, "rc")] {
        let mut cfg = Config::default();
        cfg.assemblies = vec![asm_path.clone()];
        cfg.labels = vec![lbl.into()];
        cfg.references = vec![ref_path.clone()];
        cfg.output_dir = dir.join(format!("out_{lbl}"));
        let (results, _) = run_pipeline(&cfg).expect("circular pipeline");
        let ev = results[0].ref_eval.as_ref().unwrap();
        assert_eq!(ev.extensive_misassemblies, 0, "{lbl}: events={:?}", ev.events);
        assert_eq!(ev.relocations, 0, "{lbl}");
        assert_eq!(ev.misassembled_contigs, 0, "{lbl}");
        assert_eq!(ev.largest_alignment, 100_000, "{lbl}");
        assert_eq!(ev.nga50, 100_000, "{lbl}");
    }

    // Linear (--eukaryote / --linear) mode still counts the origin break as a relocation.
    let mut cfg_lin = Config::default();
    cfg_lin.assemblies = vec![asm_fwd];
    cfg_lin.labels = vec!["linear".into()];
    cfg_lin.references = vec![ref_path];
    cfg_lin.circular = false;
    cfg_lin.output_dir = dir.join("out_lin");
    let (res_lin, _) = run_pipeline(&cfg_lin).expect("linear pipeline");
    let ev_lin = res_lin[0].ref_eval.as_ref().unwrap();
    assert_eq!(ev_lin.relocations, 1);
    assert_eq!(ev_lin.largest_alignment, 60_000);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_default_min_identity_95_single_ref_vs_90_metaquast() {
    let dir = make_temp_dir("min_identity_default");
    let ref_seq = gen_dna(20_000, 5151);
    let ref2_seq = gen_dna(20_000, 6262);
    let ref_path = dir.join("ref.fa");
    write_fasta(&ref_path, &[("chr1", &ref_seq)]);

    // Introduce 7% SNPs (93% identity) while preserving 15-mer minimizer seeds:
    // mutate 7 bases in every 100-bp window -> rejected at QUAST default 95.0%, accepted at metaQUAST 90.0%.
    let mut ctg_93 = ref_seq.clone();
    for block_start in (100..ctg_93.len().saturating_sub(100)).step_by(100) {
        for off in 0..7 {
            ctg_93[block_start + off * 2] = mutate_base(ctg_93[block_start + off * 2]);
        }
    }
    let asm_path = dir.join("asm93.fa");
    write_fasta(&asm_path, &[("ctg93", &ctg_93)]);

    // Single-reference default (95%): 93%-identity contig is unaligned.
    let mut cfg_single = Config::default();
    assert!((cfg_single.min_identity - 95.0).abs() < 1e-9);
    cfg_single.assemblies = vec![asm_path.clone()];
    cfg_single.labels = vec!["single".into()];
    cfg_single.references = vec![ref_path];
    cfg_single.output_dir = dir.join("out_single");
    let (res_s, _) = run_pipeline(&cfg_single).expect("single ref 95%");
    let ev_s = res_s[0].ref_eval.as_ref().unwrap();
    assert_eq!(ev_s.fully_unaligned_contigs, 1);
    let json_single = fs::read_to_string(cfg_single.output_dir.join("report.json")).unwrap();
    assert!(json_single.contains("\"min_identity\": 95.00"));
    assert!(json_single.contains("\"circular\": true"));

    // Multi-species metaQUAST default (90%): 93%-identity contig aligns and report.json matches.
    let refs_dir = dir.join("refs");
    fs::create_dir_all(&refs_dir).unwrap();
    write_fasta(&refs_dir.join("SpA.fa"), &[("chrA", &ref_seq)]);
    write_fasta(&refs_dir.join("SpB.fa"), &[("chrB", &ref2_seq)]);
    let mut cfg_meta = Config::default();
    cfg_meta.assemblies = vec![asm_path.clone()];
    cfg_meta.labels = vec!["meta".into()];
    cfg_meta.refs_dir = Some(refs_dir.clone());
    cfg_meta.output_dir = dir.join("out_meta");
    let (res_m, _) = run_pipeline(&cfg_meta).expect("metaquast 90%");
    let ev_m = res_m[0].ref_eval.as_ref().unwrap();
    assert_eq!(ev_m.fully_unaligned_contigs, 0);
    assert!(ev_m.total_aligned_length > 18_000);
    let json_meta = fs::read_to_string(cfg_meta.output_dir.join("report.json")).unwrap();
    assert!(json_meta.contains("\"metaquast_mode\": true"));
    assert!(json_meta.contains("\"min_identity\": 90.00"));
    assert!(json_meta.contains("\"circular\": true"));

    // Explicit --min-identity and --linear are reflected verbatim in report.json.
    let mut cfg_exp = Config::default();
    cfg_exp.assemblies = vec![asm_path];
    cfg_exp.labels = vec!["meta_exp".into()];
    cfg_exp.refs_dir = Some(refs_dir);
    cfg_exp.min_identity = 97.5;
    cfg_exp.min_identity_explicit = true;
    cfg_exp.circular = false;
    cfg_exp.output_dir = dir.join("out_meta_exp");
    run_pipeline(&cfg_exp).expect("metaquast explicit 97.5% linear");
    let json_exp = fs::read_to_string(cfg_exp.output_dir.join("report.json")).unwrap();
    assert!(json_exp.contains("\"min_identity\": 97.50"));
    assert!(json_exp.contains("\"circular\": false"));

    let _ = fs::remove_dir_all(&dir);
}
