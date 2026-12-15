//! Integration and unit tests for `salmon-rs`.

use salmon_rs::em::EmConfig;
use salmon_rs::index::{IndexConfig, SqiIndex};
use salmon_rs::io::{open_writer, reverse_complement};
use salmon_rs::matrix::{parse_quant_sf, run_quant_matrix, MatrixConfig};
use salmon_rs::quant::{run_quant, LibType, QuantConfig, ReadInput};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(name: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::SeqCst);
    let dir = std::env::temp_dir().join(format!(
        "salmon_rs_test_{}_{}_{}",
        std::process::id(),
        id,
        name
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Deterministic XorShift64 PRNG for reproducible synthetic sequence and read generation.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Standard normal sample via Box-Muller transform.
    fn next_normal(&mut self, mean: f64, sd: f64) -> f64 {
        let u1 = self.next_f64().max(1e-12);
        let u2 = self.next_f64();
        let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
        mean + sd * z
    }
}

fn random_dna(rng: &mut Rng, len: usize, gc_prob: f64) -> Vec<u8> {
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        let is_gc = rng.next_f64() < gc_prob;
        let b = if is_gc {
            if rng.next_u64() & 1 == 0 { b'G' } else { b'C' }
        } else if rng.next_u64() & 1 == 0 {
            b'A'
        } else {
            b'T'
        };
        seq.push(b);
    }
    seq
}

fn write_fasta(path: &Path, seqs: &[(&str, &[u8])]) {
    let mut w = open_writer(path).unwrap();
    for (name, seq) in seqs {
        writeln!(w, ">{name}").unwrap();
        w.write_all(seq).unwrap();
        writeln!(w).unwrap();
    }
    w.flush().unwrap();
}

fn write_fastq_pair(
    r1_path: &Path,
    r2_path: &Path,
    pairs: &[(Vec<u8>, Vec<u8>)],
) {
    let mut w1 = open_writer(r1_path).unwrap();
    let mut w2 = open_writer(r2_path).unwrap();
    for (idx, (s1, s2)) in pairs.iter().enumerate() {
        let q1 = vec![b'I'; s1.len()];
        let q2 = vec![b'I'; s2.len()];
        writeln!(w1, "@read_{idx}/1").unwrap();
        w1.write_all(s1).unwrap();
        writeln!(w1, "\n+").unwrap();
        w1.write_all(&q1).unwrap();
        writeln!(w1).unwrap();

        writeln!(w2, "@read_{idx}/2").unwrap();
        w2.write_all(s2).unwrap();
        writeln!(w2, "\n+").unwrap();
        w2.write_all(&q2).unwrap();
        writeln!(w2).unwrap();
    }
    w1.flush().unwrap();
    w2.flush().unwrap();
}

fn write_fastq_single(path: &Path, reads: &[Vec<u8>]) {
    let mut w = open_writer(path).unwrap();
    for (idx, s) in reads.iter().enumerate() {
        let q = vec![b'I'; s.len()];
        writeln!(w, "@read_{idx}").unwrap();
        w.write_all(s).unwrap();
        writeln!(w, "\n+").unwrap();
        w.write_all(&q).unwrap();
        writeln!(w).unwrap();
    }
    w.flush().unwrap();
}

/// Simulates paired-end reads from `seq` under the requested orientation (`ISF`, `ISR`, or `IU`).
fn simulate_pe_from_tx(
    rng: &mut Rng,
    seq: &[u8],
    n_pairs: usize,
    read_len: usize,
    frag_mean: f64,
    frag_sd: f64,
    libtype: LibType,
    out: &mut Vec<(Vec<u8>, Vec<u8>)>,
) {
    let len = seq.len();
    for _ in 0..n_pairs {
        let flen = rng
            .next_normal(frag_mean, frag_sd)
            .round()
            .clamp(read_len as f64, len as f64) as usize;
        let max_start = len - flen;
        let start = if max_start == 0 {
            0
        } else {
            rng.next_usize(max_start + 1)
        };
        let frag = &seq[start..start + flen];
        let fwd_mate = frag[..read_len].to_vec();
        let rev_mate = reverse_complement(&frag[flen - read_len..]);
        let pair = match libtype {
            LibType::ISF => (fwd_mate, rev_mate),
            LibType::ISR => (rev_mate, fwd_mate),
            _ => {
                if rng.next_u64() & 1 == 0 {
                    (fwd_mate, rev_mate)
                } else {
                    (rev_mate, fwd_mate)
                }
            }
        };
        out.push(pair);
    }
}

#[test]
fn test_sqi_index_save_load_roundtrip() {
    let dir = temp_dir("roundtrip");
    let mut rng = Rng::new(42);
    let s1 = random_dna(&mut rng, 1200, 0.5);
    let mut s2 = s1[..400].to_vec();
    s2.extend_from_slice(&random_dna(&mut rng, 800, 0.65));

    let fa_path = dir.join("tx.ffn");
    write_fasta(&fa_path, &[("txA", &s1), ("txB", &s2)]);

    let idx_path = dir.join("tx.sqi");
    let cfg = IndexConfig {
        k: 31,
        w: 5,
        max_occ: 200,
        threads: 2,
    };
    let (idx1, stats) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &cfg).unwrap();
    assert_eq!(stats.n_transcripts, 2);
    assert!(stats.n_inline_kmers > 0);
    assert!(stats.n_multi_kmers > 0, "shared prefix must create multi-posting k-mers");

    idx1.save(&idx_path).unwrap();
    let idx2 = SqiIndex::load(&idx_path).unwrap();

    assert_eq!(idx1.k, idx2.k);
    assert_eq!(idx1.w, idx2.w);
    assert_eq!(idx1.prefix_bits, idx2.prefix_bits);
    assert_eq!(idx1.tx_names, idx2.tx_names);
    assert_eq!(idx1.tx_lengths, idx2.tx_lengths);
    assert_eq!(idx1.tx_gc, idx2.tx_gc);
    assert_eq!(idx1.bucket_offsets, idx2.bucket_offsets);
    assert_eq!(idx1.entries, idx2.entries);
    assert_eq!(idx1.postings, idx2.postings);

    // Every indexed entry resolves identically after reload.
    for e in idx1.entries.iter().step_by(7) {
        assert!(idx2.lookup(e.hash).is_some());
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_exact_single_copy_transcript_recovery() {
    let dir = temp_dir("single_copy");
    let mut rng = Rng::new(101);
    let specs: Vec<(String, Vec<u8>, usize)> = (0..10)
        .map(|i| {
            let len = 800 + i * 150;
            let n_reads = 200 * (i + 1);
            (format!("gene_{i:02}"), random_dna(&mut rng, len, 0.5), n_reads)
        })
        .collect();

    let fa_path = dir.join("cds.ffn");
    let fa_refs: Vec<(&str, &[u8])> = specs
        .iter()
        .map(|(n, s, _)| (n.as_str(), s.as_slice()))
        .collect();
    write_fasta(&fa_path, &fa_refs);

    let idx_path = dir.join("cds.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    let mut pairs = Vec::new();
    for (_, seq, n_reads) in &specs {
        simulate_pe_from_tx(&mut rng, seq, *n_reads, 100, 250.0, 20.0, LibType::IU, &mut pairs);
    }
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    let out_dir = dir.join("quant_out");
    let qcfg = QuantConfig {
        index_path: idx_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir: out_dir.clone(),
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    };
    let summary = run_quant(&qcfg).unwrap();
    assert_eq!(summary.num_mapped, pairs.len() as u64);

    let rows = parse_quant_sf(out_dir.join("quant.sf")).unwrap();
    assert_eq!(rows.len(), specs.len());
    for ((name, _, true_n), (qname, _tpm, est_n)) in specs.iter().zip(rows.iter()) {
        assert_eq!(name, qname);
        assert!(
            (*est_n - *true_n as f64).abs() < 1e-3,
            "gene {name}: expected {true_n}, got {est_n}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_paralog_95pct_strain_em_deconvolution() {
    let dir = temp_dir("paralog_em");
    let mut rng = Rng::new(777);

    // Construct a 1500 bp gene and a 95%-ANI paralog containing a 900 bp 100%-identical core
    // (producing heavy multi-mapping) plus 600 bp with ~12.5% divergence (overall 95% ANI).
    let seq_a = random_dna(&mut rng, 1500, 0.52);
    let mut seq_b = seq_a.clone();
    for pos in (900..1500).step_by(8) {
        seq_b[pos] = match seq_b[pos] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
    }
    let diffs = seq_a.iter().zip(seq_b.iter()).filter(|(a, b)| a != b).count();
    let ani = 1.0 - (diffs as f64 / seq_a.len() as f64);
    assert!((ani - 0.95).abs() < 0.01, "expected ~95% ANI, got {ani:.4}");

    let fa_path = dir.join("paralogs.ffn");
    write_fasta(&fa_path, &[("paralog_A", &seq_a), ("paralog_B", &seq_b)]);

    let idx_path = dir.join("paralogs.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    // True 80:20 abundance ratio (8000 reads from A, 2000 from B).
    let mut pairs = Vec::with_capacity(10_000);
    simulate_pe_from_tx(&mut rng, &seq_a, 8000, 120, 250.0, 25.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &seq_b, 2000, 120, 250.0, 25.0, LibType::IU, &mut pairs);

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    // Run standard EM and VBEM; both must recover 80:20 within < 2% error.
    for &(use_vbem, label) in &[(false, "em"), (true, "vbem")] {
        let out_dir = dir.join(format!("out_{label}"));
        let qcfg = QuantConfig {
            index_path: idx_path.clone(),
            input: ReadInput::Paired {
                r1: r1.clone(),
                r2: r2.clone(),
            },
            out_dir: out_dir.clone(),
            libtype: LibType::IU,
            threads: 2,
            max_frag_len: 1000,
            allow_orphans: true,
            em: EmConfig {
                vbem: use_vbem,
                ..EmConfig::default()
            },
            bins_path: None,
            gff_path: None,
        };
        let summary = run_quant(&qcfg).unwrap();
        assert_eq!(summary.num_mapped, 10_000);
        assert!(
            summary.num_eq_classes >= 3,
            "expected unique A, unique B, and shared {{A,B}} equivalence classes"
        );

        let rows = parse_quant_sf(out_dir.join("quant.sf")).unwrap();
        let est_a = rows[0].2;
        let est_b = rows[1].2;
        let frac_a = est_a / (est_a + est_b);
        let frac_b = est_b / (est_a + est_b);

        assert!(
            (frac_a - 0.80).abs() < 0.02,
            "{label}: expected paralog_A frac ~0.80, got {frac_a:.4} (est_a={est_a:.1})"
        );
        assert!(
            (frac_b - 0.20).abs() < 0.02,
            "{label}: expected paralog_B frac ~0.20, got {frac_b:.4} (est_b={est_b:.1})"
        );
        assert!(((est_a + est_b) - 10_000.0).abs() < 1e-2);
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_tpm_sum_and_mass_conservation() {
    let dir = temp_dir("mass_tpm");
    let mut rng = Rng::new(2026);
    let s1 = random_dna(&mut rng, 600, 0.45);
    let mut s2 = s1[..300].to_vec();
    s2.extend_from_slice(&random_dna(&mut rng, 1500, 0.55));
    let s3 = random_dna(&mut rng, 950, 0.60);

    let fa_path = dir.join("tx.ffn");
    write_fasta(&fa_path, &[("t1", &s1), ("t2", &s2), ("t3", &s3)]);
    let idx_path = dir.join("tx.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    let mut pairs = Vec::new();
    simulate_pe_from_tx(&mut rng, &s1, 350, 100, 220.0, 15.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &s2, 1200, 100, 220.0, 15.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &s3, 700, 100, 220.0, 15.0, LibType::IU, &mut pairs);

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    let out_dir = dir.join("quant");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir: out_dir.clone(),
        libtype: LibType::Auto,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    assert!((summary.sum_tpm - 1_000_000.0).abs() < 1e-3);
    assert!((summary.sum_num_reads - summary.num_mapped as f64).abs() < 1e-5);

    let rows = parse_quant_sf(out_dir.join("quant.sf")).unwrap();
    let tpm_sum: f64 = rows.iter().map(|r| r.1).sum();
    let nr_sum: f64 = rows.iter().map(|r| r.2).sum();
    assert!((tpm_sum - 1_000_000.0).abs() < 0.01);
    assert!((nr_sum - summary.num_mapped as f64).abs() < 0.01);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_concordant_pe_orientation_and_fld_estimation() {
    let dir = temp_dir("pe_orient_fld");
    let mut rng = Rng::new(31415);
    let tx = random_dna(&mut rng, 2500, 0.5);
    let fa_path = dir.join("tx.ffn");
    write_fasta(&fa_path, &[("tx_long", &tx)]);

    let idx_path = dir.join("tx.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    // Generate 2000 concordant ISR pairs with mean=320, sd=25 plus 200 discordant pairs.
    let mut pairs = Vec::new();
    simulate_pe_from_tx(&mut rng, &tx, 2000, 100, 320.0, 25.0, LibType::ISR, &mut pairs);

    // Add discordant pairs on the same transcript: 50 F/F, 50 R/R, 50 outward, 50 too-long (>800).
    for _ in 0..50 {
        let m1 = tx[200..300].to_vec();
        let m2 = tx[400..500].to_vec();
        pairs.push((m1, m2)); // F/F discordant
    }
    for _ in 0..50 {
        let m1 = reverse_complement(&tx[200..300]);
        let m2 = reverse_complement(&tx[400..500]);
        pairs.push((m1, m2)); // R/R discordant
    }
    for _ in 0..50 {
        // Outward: rev mate at 200..300, fwd mate at 500..600.
        let m1 = reverse_complement(&tx[200..300]);
        let m2 = tx[500..600].to_vec();
        pairs.push((m1, m2));
    }
    for _ in 0..50 {
        // Fragment length 1200 exceeds max_frag_len=800.
        let m1 = reverse_complement(&tx[1300..1400]);
        let m2 = tx[200..300].to_vec();
        pairs.push((m1, m2));
    }

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    // Auto-detect should infer ISR and reject all 200 discordant pairs.
    let out_dir = dir.join("quant_auto");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path.clone(),
        input: ReadInput::Paired {
            r1: r1.clone(),
            r2: r2.clone(),
        },
        out_dir,
        libtype: LibType::Auto,
        threads: 2,
        max_frag_len: 800,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    assert_eq!(summary.libtype_detected, LibType::ISR);
    assert_eq!(summary.num_concordant, 2000);
    assert_eq!(summary.num_mapped, 2000);
    assert!(
        (summary.frag_len_mean - 320.0).abs() < 3.0,
        "FLD mean expected ~320, got {:.2}",
        summary.frag_len_mean
    );
    assert!(
        (summary.frag_len_sd - 25.0).abs() < 3.0,
        "FLD sd expected ~25, got {:.2}",
        summary.frag_len_sd
    );

    // Enforcing opposite strand (ISF) must reject all ISR pairs as discordant.
    let out_isf = dir.join("quant_isf");
    let summary_isf = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir: out_isf,
        libtype: LibType::ISF,
        threads: 2,
        max_frag_len: 800,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();
    assert_eq!(summary_isf.num_mapped, 0);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_streaming_io() {
    let dir = temp_dir("gzip_io");
    let mut rng = Rng::new(909);
    let s1 = random_dna(&mut rng, 1000, 0.5);
    let s2 = random_dna(&mut rng, 1100, 0.55);

    let fa_plain = dir.join("tx.ffn");
    let fa_gz = dir.join("tx.ffn.gz");
    write_fasta(&fa_plain, &[("g1", &s1), ("g2", &s2)]);
    write_fasta(&fa_gz, &[("g1", &s1), ("g2", &s2)]);

    let mut pairs = Vec::new();
    simulate_pe_from_tx(&mut rng, &s1, 300, 100, 240.0, 20.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &s2, 500, 100, 240.0, 20.0, LibType::IU, &mut pairs);

    let r1_plain = dir.join("r1.fq");
    let r2_plain = dir.join("r2.fq");
    let r1_gz = dir.join("r1.fq.gz");
    let r2_gz = dir.join("r2.fq.gz");
    write_fastq_pair(&r1_plain, &r2_plain, &pairs);
    write_fastq_pair(&r1_gz, &r2_gz, &pairs);

    let idx_plain = dir.join("plain.sqi");
    let idx_gz = dir.join("gz.sqi");
    let (ip, _) = SqiIndex::build_from_fasta(&fa_plain, None, "CDS", &IndexConfig::default()).unwrap();
    ip.save(&idx_plain).unwrap();
    let (ig, _) = SqiIndex::build_from_fasta(&fa_gz, None, "CDS", &IndexConfig::default()).unwrap();
    ig.save(&idx_gz).unwrap();

    let out_plain = dir.join("out_plain");
    let out_gz = dir.join("out_gz");
    run_quant(&QuantConfig {
        index_path: idx_plain,
        input: ReadInput::Paired {
            r1: r1_plain,
            r2: r2_plain,
        },
        out_dir: out_plain.clone(),
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();
    run_quant(&QuantConfig {
        index_path: idx_gz,
        input: ReadInput::Paired {
            r1: r1_gz,
            r2: r2_gz,
        },
        out_dir: out_gz.clone(),
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    let q_plain = fs::read_to_string(out_plain.join("quant.sf")).unwrap();
    let q_gz = fs::read_to_string(out_gz.join("quant.sf")).unwrap();
    assert_eq!(q_plain, q_gz, "gzip and plain pipelines must produce identical quant.sf");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_quant_matrix_multi_sample_merge() {
    let dir = temp_dir("quant_matrix");
    let mut rng = Rng::new(5150);
    let s1 = random_dna(&mut rng, 900, 0.5);
    let s2 = random_dna(&mut rng, 1200, 0.5);
    let s3 = random_dna(&mut rng, 700, 0.5);

    let fa_path = dir.join("tx.ffn");
    write_fasta(&fa_path, &[("geneA", &s1), ("geneB", &s2), ("geneC", &s3)]);
    let idx_path = dir.join("tx.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    let sample_counts = [
        ("ctrl_1", [100usize, 200, 50]),
        ("ctrl_2", [120, 180, 60]),
        ("treat_1", [400, 200, 25]),
    ];
    let mut quant_files = Vec::new();
    for (sname, counts) in &sample_counts {
        let mut pairs = Vec::new();
        simulate_pe_from_tx(&mut rng, &s1, counts[0], 100, 220.0, 15.0, LibType::IU, &mut pairs);
        simulate_pe_from_tx(&mut rng, &s2, counts[1], 100, 220.0, 15.0, LibType::IU, &mut pairs);
        simulate_pe_from_tx(&mut rng, &s3, counts[2], 100, 220.0, 15.0, LibType::IU, &mut pairs);
        let r1 = dir.join(format!("{sname}_r1.fq"));
        let r2 = dir.join(format!("{sname}_r2.fq"));
        write_fastq_pair(&r1, &r2, &pairs);
        let qdir = dir.join(sname);
        run_quant(&QuantConfig {
            index_path: idx_path.clone(),
            input: ReadInput::Paired { r1, r2 },
            out_dir: qdir.clone(),
            libtype: LibType::IU,
            threads: 2,
            max_frag_len: 1000,
            allow_orphans: true,
            em: EmConfig::default(),
            bins_path: None,
            gff_path: None,
        })
        .unwrap();
        quant_files.push(qdir.join("quant.sf"));
    }

    let mat_dir = dir.join("matrix_out");
    let msum = run_quant_matrix(&MatrixConfig {
        inputs: quant_files,
        sample_names: Vec::new(),
        out_dir: Some(mat_dir.clone()),
        counts_out: None,
        tpm_out: None,
        round_counts: false,
    })
    .unwrap();

    assert_eq!(msum.n_genes, 3);
    assert_eq!(msum.n_samples, 3);
    let counts_txt = fs::read_to_string(&msum.counts_path).unwrap();
    let lines: Vec<&str> = counts_txt.lines().collect();
    assert_eq!(lines[0], "gene_id\tctrl_1\tctrl_2\ttreat_1");
    assert_eq!(lines[1], "geneA\t100.000\t120.000\t400.000");
    assert_eq!(lines[2], "geneB\t200.000\t180.000\t200.000");
    assert_eq!(lines[3], "geneC\t50.000\t60.000\t25.000");

    let tpm_txt = fs::read_to_string(&msum.tpm_path).unwrap();
    let tpm_lines: Vec<&str> = tpm_txt.lines().collect();
    assert_eq!(tpm_lines[0], "gene_id\tctrl_1\tctrl_2\ttreat_1");
    assert_eq!(tpm_lines.len(), 4);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_threads_1_vs_2_determinism() {
    let dir = temp_dir("determinism");
    let mut rng = Rng::new(8888);
    let mut seqs: Vec<(String, Vec<u8>)> = Vec::new();
    for i in 0..8 {
        let base = random_dna(&mut rng, 1000, 0.5);
        let mut paralog = base.clone();
        for pos in (0..1000).step_by(25) {
            paralog[pos] = if paralog[pos] == b'A' { b'T' } else { b'A' };
        }
        seqs.push((format!("g{i}_a"), base));
        seqs.push((format!("g{i}_b"), paralog));
    }

    let fa_path = dir.join("tx.ffn");
    let fa_refs: Vec<(&str, &[u8])> = seqs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
    write_fasta(&fa_path, &fa_refs);

    let idx1_path = dir.join("idx_t1.sqi");
    let idx2_path = dir.join("idx_t2.sqi");
    let (idx1, _) = SqiIndex::build_from_fasta(
        &fa_path,
        None,
        "CDS",
        &IndexConfig {
            threads: 1,
            ..IndexConfig::default()
        },
    )
    .unwrap();
    idx1.save(&idx1_path).unwrap();
    let (idx2, _) = SqiIndex::build_from_fasta(
        &fa_path,
        None,
        "CDS",
        &IndexConfig {
            threads: 2,
            ..IndexConfig::default()
        },
    )
    .unwrap();
    idx2.save(&idx2_path).unwrap();
    assert_eq!(
        fs::read(&idx1_path).unwrap(),
        fs::read(&idx2_path).unwrap(),
        "index binary must be bit-identical for threads=1 vs threads=2"
    );

    let mut pairs = Vec::new();
    for (i, (_, seq)) in seqs.iter().enumerate() {
        simulate_pe_from_tx(&mut rng, seq, 300 + i * 50, 100, 240.0, 20.0, LibType::IU, &mut pairs);
    }
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    let out1 = dir.join("q1");
    let out2 = dir.join("q2");
    run_quant(&QuantConfig {
        index_path: idx1_path.clone(),
        input: ReadInput::Paired {
            r1: r1.clone(),
            r2: r2.clone(),
        },
        out_dir: out1.clone(),
        libtype: LibType::Auto,
        threads: 1,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();
    run_quant(&QuantConfig {
        index_path: idx1_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir: out2.clone(),
        libtype: LibType::Auto,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    assert_eq!(
        fs::read_to_string(out1.join("quant.sf")).unwrap(),
        fs::read_to_string(out2.join("quant.sf")).unwrap()
    );
    assert_eq!(
        fs::read_to_string(out1.join("meta_info.json")).unwrap(),
        fs::read_to_string(out2.join("meta_info.json")).unwrap()
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gc_bias_correction() {
    let dir = temp_dir("gc_bias");
    let mut rng = Rng::new(4242);
    let low_gc = random_dna(&mut rng, 1200, 0.25);
    let high_gc = random_dna(&mut rng, 1200, 0.75);

    let fa_path = dir.join("gc.ffn");
    write_fasta(&fa_path, &[("low_gc", &low_gc), ("high_gc", &high_gc)]);
    let idx_path = dir.join("gc.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    // Simulate 3x PCR amplification bias favoring the high-GC transcript.
    let mut pairs = Vec::new();
    simulate_pe_from_tx(&mut rng, &low_gc, 500, 100, 240.0, 20.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &high_gc, 1500, 100, 240.0, 20.0, LibType::IU, &mut pairs);

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    let out_raw = dir.join("raw");
    let out_gc = dir.join("gc");
    run_quant(&QuantConfig {
        index_path: idx_path.clone(),
        input: ReadInput::Paired {
            r1: r1.clone(),
            r2: r2.clone(),
        },
        out_dir: out_raw.clone(),
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig {
            gc_bias: false,
            ..EmConfig::default()
        },
        bins_path: None,
        gff_path: None,
    })
    .unwrap();
    run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir: out_gc.clone(),
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig {
            gc_bias: true,
            ..EmConfig::default()
        },
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    let raw_rows = parse_quant_sf(out_raw.join("quant.sf")).unwrap();
    let gc_rows = parse_quant_sf(out_gc.join("quant.sf")).unwrap();
    let raw_ratio = raw_rows[1].1 / raw_rows[0].1;
    let gc_ratio = gc_rows[1].1 / gc_rows[0].1;
    assert!(raw_ratio > 2.8, "raw ratio should reflect 3x bias, got {raw_ratio:.2}");
    assert!(
        (gc_ratio - 1.0).abs() < 0.25,
        "gc-bias corrected ratio should approach 1.0, got {gc_ratio:.2}"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_mag_tpm_rollup() {
    let dir = temp_dir("mag_rollup");
    let mut rng = Rng::new(1234);
    let g1 = random_dna(&mut rng, 900, 0.5);
    let g2 = random_dna(&mut rng, 900, 0.5);
    let g3 = random_dna(&mut rng, 900, 0.5);

    let fa_path = dir.join("cds.ffn");
    write_fasta(&fa_path, &[("G1", &g1), ("G2", &g2), ("G3", &g3)]);
    let idx_path = dir.join("cds.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    let gff_path = dir.join("annot.gff3");
    fs::write(
        &gff_path,
        "##gff-version 3\n\
         contig_1\tBakta\tCDS\t1\t900\t.\t+\t0\tID=G1;locus_tag=G1\n\
         contig_1\tBakta\tCDS\t1000\t1899\t.\t+\t0\tID=G2;locus_tag=G2\n\
         contig_2\tBakta\tCDS\t1\t900\t.\t+\t0\tID=G3;locus_tag=G3\n",
    )
    .unwrap();
    let bins_path = dir.join("bins.tsv");
    fs::write(&bins_path, "contig\tbin\ncontig_1\tMAG_01\n").unwrap();

    let mut pairs = Vec::new();
    simulate_pe_from_tx(&mut rng, &g1, 400, 100, 220.0, 15.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &g2, 400, 100, 220.0, 15.0, LibType::IU, &mut pairs);
    simulate_pe_from_tx(&mut rng, &g3, 200, 100, 220.0, 15.0, LibType::IU, &mut pairs);

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    let out_dir = dir.join("quant_mag");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir: out_dir.clone(),
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: Some(bins_path),
        gff_path: Some(gff_path),
    })
    .unwrap();
    assert_eq!(summary.mag_rows, 2);

    let mag_txt = fs::read_to_string(out_dir.join("mag_tpm.tsv")).unwrap();
    let lines: Vec<&str> = mag_txt.lines().collect();
    assert_eq!(lines.len(), 3);
    assert!(lines[1].starts_with("MAG_01\t2\t2\t800.000\t"));
    assert!(lines[2].starts_with("unbinned\t1\t1\t200.000\t"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_repeat_kmer_capping() {
    let dir = temp_dir("repeat_cap");
    let mut rng = Rng::new(77);
    let repeat_block = random_dna(&mut rng, 150, 0.5);
    let mut seqs = Vec::new();
    for i in 0..10 {
        let mut s = random_dna(&mut rng, 300, 0.5);
        s.extend_from_slice(&repeat_block);
        s.extend_from_slice(&random_dna(&mut rng, 300, 0.5));
        seqs.push((format!("tx_{i}"), s));
    }
    let fa_path = dir.join("rep.ffn");
    let refs: Vec<(&str, &[u8])> = seqs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
    write_fasta(&fa_path, &refs);

    let cfg = IndexConfig {
        k: 31,
        w: 5,
        max_occ: 5,
        threads: 2,
    };
    let (idx, stats) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &cfg).unwrap();
    assert!(stats.n_capped_kmers > 0, "repeat block k-mers must be capped when max_occ=5");
    assert!(idx.n_capped_kmers == stats.n_capped_kmers);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_single_end_quant_and_k25() {
    let dir = temp_dir("se_k25");
    let mut rng = Rng::new(555);
    let s1 = random_dna(&mut rng, 800, 0.48);
    let s2 = random_dna(&mut rng, 800, 0.52);

    let fa_path = dir.join("tx.ffn");
    write_fasta(&fa_path, &[("se1", &s1), ("se2", &s2)]);
    let idx_path = dir.join("tx_k25.sqi");
    let cfg = IndexConfig {
        k: 25,
        w: 3,
        max_occ: 200,
        threads: 2,
    };
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &cfg).unwrap();
    idx.save(&idx_path).unwrap();

    let mut reads = Vec::new();
    for _ in 0..400 {
        let start = rng.next_usize(s1.len() - 100);
        let r = s1[start..start + 100].to_vec();
        reads.push(if rng.next_u64() & 1 == 0 {
            r
        } else {
            reverse_complement(&r)
        });
    }
    for _ in 0..100 {
        let start = rng.next_usize(s2.len() - 100);
        let r = s2[start..start + 100].to_vec();
        reads.push(if rng.next_u64() & 1 == 0 {
            r
        } else {
            reverse_complement(&r)
        });
    }

    let fq_gz = dir.join("reads.fq.gz");
    write_fastq_single(&fq_gz, &reads);

    let out_dir = dir.join("se_out");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Single { reads: fq_gz },
        out_dir: out_dir.clone(),
        libtype: LibType::U,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    assert_eq!(summary.num_mapped, 500);
    assert!((summary.sum_tpm - 1_000_000.0).abs() < 1e-3);
    let rows = parse_quant_sf(out_dir.join("quant.sf")).unwrap();
    assert!((rows[0].2 - 400.0).abs() < 1e-3);
    assert!((rows[1].2 - 100.0).abs() < 1e-3);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_low_complexity_microsatellite_rejection() {
    let dir = temp_dir("microsatellite_filter");
    let mut rng = Rng::new(9876);
    // Construct a CDS containing a 36-bp (CTA)_12 microsatellite patch.
    let mut cds = random_dna(&mut rng, 300, 0.5);
    for _ in 0..12 {
        cds.extend_from_slice(b"CTA");
    }
    cds.extend_from_slice(&random_dna(&mut rng, 150, 0.5));

    let fa_path = dir.join("cds.ffn");
    write_fasta(&fa_path, &[("cds_with_ssr", &cds)]);
    let idx_path = dir.join("cds.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    // 100 true paired reads from the CDS + 100 unrelated pure (CTA)_50 microsatellite pairs.
    let mut pairs = Vec::new();
    simulate_pe_from_tx(&mut rng, &cds, 100, 100, 220.0, 15.0, LibType::IU, &mut pairs);
    let ssr_read: Vec<u8> = b"CTA".iter().copied().cycle().take(150).collect();
    let ssr_rc = reverse_complement(&ssr_read);
    for _ in 0..100 {
        pairs.push((ssr_read.clone(), ssr_rc.clone()));
    }

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    write_fastq_pair(&r1, &r2, &pairs);

    let out_dir = dir.join("out");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Paired { r1, r2 },
        out_dir,
        libtype: LibType::IU,
        threads: 2,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: None,
        gff_path: None,
    })
    .unwrap();

    // All 100 genuine CDS pairs map while all 100 microsatellite noise pairs are rejected.
    assert_eq!(summary.num_mapped, 100);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_duplicate_target_names_gff_splicing_and_matrix_aggregation() {
    let dir = temp_dir("dup_names_matrix");
    let mut rng = Rng::new(777);
    let s1 = random_dna(&mut rng, 500, 0.50);
    let s2 = random_dna(&mut rng, 500, 0.50);

    // 1. Building an index from a FASTA with duplicate target names must fail cleanly.
    let dup_fa = dir.join("tx_dup.fa");
    write_fasta(&dup_fa, &[("G001", &s1), ("G001", &s2)]);
    assert!(SqiIndex::build_from_fasta(&dup_fa, None, "CDS", &IndexConfig::default()).is_err());

    // 2. Multi-segment CDS and --feature-type '*' from GFF produce unique target names.
    let asm_fa = dir.join("asm.fa");
    let contig = random_dna(&mut rng, 1500, 0.50);
    write_fasta(&asm_fa, &[("c1", &contig)]);
    let gff = dir.join("multi.gff3");
    fs::write(
        &gff,
        "##gff-version 3\n\
         c1\tsrc\tgene\t101\t600\t.\t+\t.\tlocus_tag=G_SPLIT\n\
         c1\tsrc\tCDS\t101\t300\t.\t+\t0\tlocus_tag=G_SPLIT\n\
         c1\tsrc\tCDS\t401\t600\t.\t+\t0\tlocus_tag=G_SPLIT\n",
    )
    .unwrap();
    let (idx_cds, _) =
        SqiIndex::build_from_fasta(&asm_fa, Some(&gff), "CDS", &IndexConfig::default()).unwrap();
    assert_eq!(idx_cds.tx_names, vec!["G_SPLIT"]);
    assert_eq!(idx_cds.tx_lengths, vec![400]);

    let (idx_star, _) =
        SqiIndex::build_from_fasta(&asm_fa, Some(&gff), "*", &IndexConfig::default()).unwrap();
    assert_eq!(idx_star.tx_names.len(), 2);
    assert_ne!(idx_star.tx_names[0], idx_star.tx_names[1]);

    // 3. quant-matrix aggregates duplicate rows consistently across samples instead of zeroing earlier rows.
    let q1 = dir.join("s1_quant.sf");
    let q2 = dir.join("s2_quant.sf");
    let q_txt = "\
Name\tLength\tEffectiveLength\tTPM\tNumReads
G001\t600\t351.000\t500000.000000\t10.000
G002\t600\t351.000\t300000.000000\t14.000
G002\t600\t351.000\t200000.000000\t11.500
";
    fs::write(&q1, q_txt).unwrap();
    fs::write(&q2, q_txt).unwrap();
    let out_dir = dir.join("qm");
    let summary = run_quant_matrix(&MatrixConfig {
        inputs: vec![q1, q2],
        sample_names: vec!["S1".into(), "S2".into()],
        out_dir: Some(out_dir.clone()),
        counts_out: None,
        tpm_out: None,
        round_counts: false,
    })
    .unwrap();
    assert_eq!(summary.n_genes, 2);
    let mat = fs::read_to_string(out_dir.join("counts_matrix.tsv")).unwrap();
    assert!(mat.contains("G002\t25.500\t25.500\n"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_single_end_fld_prior_and_vbem_per_nucleotide_prior() {
    let dir = temp_dir("se_fld_vbem");
    let mut rng = Rng::new(888);
    // Transcript length 632 bp: with Salmon default FLD prior (mean=250, sd=25), EffectiveLength = 632 - 250 + 1 = 383.
    let s1 = random_dna(&mut rng, 632, 0.50);
    let s2 = random_dna(&mut rng, 1200, 0.50);

    let fa_path = dir.join("tx.fa");
    write_fasta(&fa_path, &[("G001", &s1), ("G002", &s2)]);
    let idx_path = dir.join("tx.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa_path, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    let mut reads = Vec::new();
    for _ in 0..100 {
        let start = rng.next_usize(s1.len() - 100);
        reads.push(s1[start..start + 100].to_vec());
    }
    for _ in 0..100 {
        let start = rng.next_usize(s2.len() - 100);
        reads.push(s2[start..start + 100].to_vec());
    }
    let fq = dir.join("se.fq");
    write_fastq_single(&fq, &reads);

    let out_dir = dir.join("se_out");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Single { reads: fq },
        out_dir: out_dir.clone(),
        libtype: LibType::SF,
        threads: 1,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig {
            vbem: true,
            ..EmConfig::default()
        },
        bins_path: None,
        gff_path: None,
    })
    .unwrap();
    assert!((summary.frag_len_mean - 250.0).abs() < 1e-6);
    assert!((summary.frag_len_sd - 25.0).abs() < 1e-6);

    let qsf = fs::read_to_string(out_dir.join("quant.sf")).unwrap();
    let lines: Vec<&str> = qsf.lines().collect();
    let g1_eff: f64 = lines[1].split('\t').nth(2).unwrap().parse().unwrap();
    let g2_eff: f64 = lines[2].split('\t').nth(2).unwrap().parse().unwrap();
    assert!((g1_eff - 383.0).abs() < 1e-3, "expected 383.0, got {g1_eff}");
    assert!((g2_eff - 951.0).abs() < 1e-3, "expected 951.0, got {g2_eff}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gff_disambiguated_id_preserves_source_contig_and_rejects_ambiguous_fallback() {
    let dir = temp_dir("gff_source_contig");
    let asm_fa = dir.join("blank.fa");
    let seq = vec![b'N'; 40];
    write_fasta(&asm_fa, &[("u", &seq), ("v", &seq)]);

    let gff = dir.join("labels.gff");
    fs::write(
        &gff,
        "u\ttest\tCDS\t1\t40\t.\t+\t0\tID=one;locus_tag=L\n\
         v\ttest\tCDS\t1\t40\t.\t+\t0\tID=two;locus_tag=L\n",
    )
    .unwrap();
    let bins = dir.join("bins.tsv");
    fs::write(&bins, "u\tleft\nv\tright\n").unwrap();
    let empty_fq = dir.join("empty.fq");
    fs::write(&empty_fq, "").unwrap();

    // Indexed with --gff: source contigs survive save/load and disambiguation (`L` -> u/left, `L#CDS#2` -> v/right).
    let idx_path = dir.join("labels.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&asm_fa, Some(&gff), "CDS", &IndexConfig::default())
        .unwrap();
    assert_eq!(idx.tx_names, vec!["L", "L#CDS#2"]);
    assert_eq!(idx.tx_contigs, vec!["u", "v"]);
    idx.save(&idx_path).unwrap();

    let out_dir = dir.join("rowcount");
    let summary = run_quant(&QuantConfig {
        index_path: idx_path,
        input: ReadInput::Single {
            reads: empty_fq.clone(),
        },
        out_dir: out_dir.clone(),
        libtype: LibType::U,
        threads: 1,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: Some(bins.clone()),
        gff_path: Some(gff.clone()),
    })
    .unwrap();
    assert_eq!(summary.mag_rows, 2);

    let mag_txt = fs::read_to_string(out_dir.join("mag_tpm.tsv")).unwrap();
    assert!(mag_txt.contains("left\t1\t0\t"), "{mag_txt}");
    assert!(mag_txt.contains("right\t1\t0\t"), "{mag_txt}");
    assert!(!mag_txt.contains("unbinned"), "{mag_txt}");

    // Indexed from a plain FASTA (no source contig metadata): ambiguous GFF lookup for `L` must error.
    let plain_fa = dir.join("plain.fa");
    write_fasta(&plain_fa, &[("L", &seq)]);
    let plain_idx = dir.join("plain.sqi");
    let (pidx, _) =
        SqiIndex::build_from_fasta(&plain_fa, None, "CDS", &IndexConfig::default()).unwrap();
    pidx.save(&plain_idx).unwrap();
    let err = run_quant(&QuantConfig {
        index_path: plain_idx,
        input: ReadInput::Single { reads: empty_fq },
        out_dir: dir.join("ambig_out"),
        libtype: LibType::U,
        threads: 1,
        max_frag_len: 1000,
        allow_orphans: true,
        em: EmConfig::default(),
        bins_path: Some(bins),
        gff_path: Some(gff),
    })
    .unwrap_err();
    assert!(err.contains("Ambiguous GFF3 contig association"), "{err}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_quant_rejects_non_finite_numeric_options() {
    let dir = temp_dir("non_finite_opts");
    let fa = dir.join("tx.fa");
    write_fasta(&fa, &[("t1", &[b'A'; 40])]);
    let idx_path = dir.join("tx.sqi");
    let (idx, _) = SqiIndex::build_from_fasta(&fa, None, "CDS", &IndexConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();
    let empty_fq = dir.join("empty.fq");
    fs::write(&empty_fq, "").unwrap();

    for bad_em in [
        EmConfig {
            fld_mean_prior: f64::INFINITY,
            ..EmConfig::default()
        },
        EmConfig {
            fld_mean_prior: f64::NAN,
            ..EmConfig::default()
        },
        EmConfig {
            fld_mean_prior: 0.0,
            ..EmConfig::default()
        },
        EmConfig {
            fld_sd_prior: f64::INFINITY,
            ..EmConfig::default()
        },
        EmConfig {
            fld_sd_prior: -1.0,
            ..EmConfig::default()
        },
        EmConfig {
            tol: f64::NAN,
            ..EmConfig::default()
        },
        EmConfig {
            vb_prior: f64::INFINITY,
            ..EmConfig::default()
        },
    ] {
        let out_dir = dir.join("bad_out");
        let err = run_quant(&QuantConfig {
            index_path: idx_path.clone(),
            input: ReadInput::Single {
                reads: empty_fq.clone(),
            },
            out_dir: out_dir.clone(),
            libtype: LibType::U,
            threads: 1,
            max_frag_len: 1000,
            allow_orphans: true,
            em: bad_em,
            bins_path: None,
            gff_path: None,
        })
        .unwrap_err();
        assert!(err.contains("Invalid"), "{err}");
        assert!(!out_dir.join("meta_info.json").exists());
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_quant_matrix_rejects_sample_and_output_collisions() {
    let dir = temp_dir("matrix_collisions");
    let a = dir.join("a").join("common").join("quant.sf");
    let b = dir.join("b").join("common").join("quant.sf");
    fs::create_dir_all(a.parent().unwrap()).unwrap();
    fs::create_dir_all(b.parent().unwrap()).unwrap();
    fs::write(&a, "Name\tLength\tEffectiveLength\tTPM\tNumReads\nr1\t4\t3\t42\t6\n").unwrap();
    fs::write(&b, "Name\tLength\tEffectiveLength\tTPM\tNumReads\nr1\t4\t3\t42\t12\n").unwrap();

    // Colliding inferred sample names (`common` vs `common`) must fail before writing.
    let err_dup_inferred = run_quant_matrix(&MatrixConfig {
        inputs: vec![a.clone(), b.clone()],
        sample_names: Vec::new(),
        out_dir: Some(dir.join("both")),
        counts_out: None,
        tpm_out: None,
        round_counts: false,
    })
    .unwrap_err();
    assert!(err_dup_inferred.contains("Duplicate sample column name"), "{err_dup_inferred}");
    assert!(!dir.join("both").join("counts_matrix.tsv").exists());

    // Explicit duplicate --samples must fail.
    let err_dup_explicit = run_quant_matrix(&MatrixConfig {
        inputs: vec![a.clone(), b.clone()],
        sample_names: vec!["S1".into(), "S1".into()],
        out_dir: Some(dir.join("dup_exp")),
        counts_out: None,
        tpm_out: None,
        round_counts: false,
    })
    .unwrap_err();
    assert!(err_dup_explicit.contains("Duplicate sample column name"), "{err_dup_explicit}");

    // Identical --counts and --tpm destinations must fail without creating the file.
    let shared_out = dir.join("out.tsv");
    let err_same_out = run_quant_matrix(&MatrixConfig {
        inputs: vec![a.clone()],
        sample_names: Vec::new(),
        out_dir: None,
        counts_out: Some(shared_out.clone()),
        tpm_out: Some(dir.join(".").join("out.tsv")),
        round_counts: false,
    })
    .unwrap_err();
    assert!(err_same_out.contains("same destination"), "{err_same_out}");
    assert!(!shared_out.exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gz_writer_finish_surfaces_dev_full_error() {
    use salmon_rs::io::GzWriter;

    let dir = temp_dir("gz_finish");
    let ok_gz = dir.join("ok.gz");
    let mut w = GzWriter::create(&ok_gz).unwrap();
    w.write_all(b"salmon-rs-gz-finish-test").unwrap();
    w.flush().unwrap();
    w.finish().unwrap();

    let dev_full = Path::new("/dev/full");
    if dev_full.exists() {
        let mut wf = GzWriter::create(dev_full).unwrap();
        let _ = wf.write_all(b"example");
        let _ = wf.flush();
        assert!(wf.finish().is_err(), "GzWriter::finish must fail on /dev/full");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_minimizer_ring_and_window_consistency() {
    use salmon_rs::kmer::{
        extract_minimizers, extract_window_minimizer, is_low_complexity_kmer, mix64, BASE_LUT,
        Minimizer, MinimizerScratch,
    };

    let mut rng = Rng::new(424242);
    let mut seq = random_dna(&mut rng, 180, 0.50);
    seq.push(b'N');
    seq.extend_from_slice(&random_dna(&mut rng, 34, 0.50)); // short run < w=31
    seq.push(b'N');
    for _ in 0..14 {
        seq.extend_from_slice(b"CTA");
    }
    seq.extend_from_slice(&random_dna(&mut rng, 180, 0.55));

    let naive_extract = |s: &[u8], k: usize, w: usize| -> Vec<Minimizer> {
        let mask = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);
        let mut runs: Vec<Vec<Minimizer>> = Vec::new();
        let mut cur: Vec<Minimizer> = Vec::new();
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        for (i, &b) in s.iter().enumerate() {
            let code = BASE_LUT[b as usize];
            if code >= 4 {
                if !cur.is_empty() {
                    runs.push(std::mem::take(&mut cur));
                }
                valid = 0;
                fwd = 0;
                rc = 0;
                continue;
            }
            fwd = ((fwd << 2) | (code as u64)) & mask;
            rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
            valid += 1;
            if valid >= k {
                let (canon, is_rc, is_pal) = if fwd < rc {
                    (fwd, false, false)
                } else if rc < fwd {
                    (rc, true, false)
                } else {
                    (fwd, false, true)
                };
                let hash = if is_low_complexity_kmer(canon, k) {
                    u64::MAX
                } else {
                    let h = mix64(canon);
                    if w > 1 && h == u64::MAX {
                        u64::MAX - 1
                    } else {
                        h
                    }
                };
                cur.push(Minimizer {
                    hash,
                    pos: (i + 1 - k) as u32,
                    is_rc,
                    is_pal,
                });
            }
        }
        if !cur.is_empty() {
            runs.push(cur);
        }

        let mut out = Vec::new();
        let mut last_pos = u32::MAX;
        for run in runs {
            if w == 1 {
                for m in run {
                    if m.hash != u64::MAX {
                        out.push(m);
                    }
                }
                continue;
            }
            if run.len() < w {
                let min_h = run.iter().map(|m| m.hash).min().unwrap_or(u64::MAX);
                if min_h != u64::MAX {
                    for m in run {
                        if m.hash == min_h && (last_pos == u32::MAX || m.pos > last_pos) {
                            out.push(m);
                            last_pos = m.pos;
                        }
                    }
                }
            } else {
                for win in run.windows(w) {
                    let min_h = win.iter().map(|m| m.hash).min().unwrap_or(u64::MAX);
                    if min_h != u64::MAX {
                        for &m in win {
                            if m.hash == min_h && (last_pos == u32::MAX || m.pos > last_pos) {
                                out.push(m);
                                last_pos = m.pos;
                            }
                        }
                    }
                }
            }
        }
        out
    };

    let mut scratch = MinimizerScratch::new();
    let mut got = Vec::new();
    for &k in &[21usize, 25, 30, 31] {
        for &w in &[1usize, 5, 15, 31] {
            extract_minimizers(&seq, k, w, &mut scratch, &mut got);
            let expected = naive_extract(&seq, k, w);
            assert_eq!(got, expected, "mismatch for k={k} w={w}");

            // Every single-window minimizer returned must be present in the full minimizer set.
            let win_bp = k + w - 1;
            for start in (0..seq.len().saturating_sub(win_bp)).step_by(7) {
                if let Some(m) = extract_window_minimizer(&seq, start, k, w) {
                    assert!(
                        got.contains(&m),
                        "window minimizer {m:?} missing from full set (k={k}, w={w}, start={start})"
                    );
                }
            }
        }
    }
}

#[test]
fn test_flat_fastq_reader_crlf_and_eof_edge_cases() {
    use salmon_rs::io::{read_paired_batch_flat, FastqReader, PairedBatch};

    let dir = temp_dir("fastq_flat_edges");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    fs::write(
        &r1,
        "\r\n@r1/1\r\nACGTACGT\r\n+\r\nIIIIIIII\r\n\n@r2/1\nTTTTAAAA\n+\nIIIIIIII",
    )
    .unwrap();
    fs::write(
        &r2,
        "@r1/2\nGGCCGGCC\n+\nIIIIIIII\n@r2/2\r\nCCCCCCCC\r\n+\r\nIIIIIIII",
    )
    .unwrap();

    let mut fr1 = FastqReader::open(&r1).unwrap();
    let mut fr2 = FastqReader::open(&r2).unwrap();
    let mut batch = PairedBatch::with_capacity(8);
    let n = read_paired_batch_flat(&mut fr1, &mut fr2, &mut batch, 8).unwrap();
    assert_eq!(n, 2);
    assert_eq!(batch.pair(0), (b"ACGTACGT".as_slice(), b"GGCCGGCC".as_slice()));
    assert_eq!(batch.pair(1), (b"TTTTAAAA".as_slice(), b"CCCCCCCC".as_slice()));
    assert_eq!(read_paired_batch_flat(&mut fr1, &mut fr2, &mut batch, 8).unwrap(), 0);

    let _ = fs::remove_dir_all(&dir);
}

