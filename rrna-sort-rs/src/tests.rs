//! Comprehensive unit and integration tests for `rrna-sort-rs`.

use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::fastx::FastxReader;
use crate::filter::{classify_read, run_filter, FilterConfig};
use crate::gzip::AutoWriter;
use crate::index::{IndexBuildConfig, RrnaIndex};
use crate::kmer::{
    banded_semi_global_identity, extract_spaced_at, is_low_complexity_kmer, pack_2bit, revcomp,
    unpack_2bit_slice, BASE_TO_2BIT, SpacedShape,
};
use crate::motifs::{
    BAC_16S_BLOCKS, BAC_16S_BLOCKS_LEN, BAC_23S_BLOCKS, BAC_23S_BLOCKS_LEN, EUK_18S_BLOCKS,
    EUK_18S_BLOCKS_LEN, EUK_28S_BLOCKS, EUK_28S_BLOCKS_LEN, RF00001_5S_LEN, RF00001_5S_PWM,
};
use crate::scan::{run_scan, ScanConfig, ScanKingdom};
use crate::taxonomy::{Kingdom, RrnaType, TaxonomyTree};

static TEST_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(label: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "rrna_sort_rs_test_{}_{}_{}",
        label,
        std::process::id(),
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

/// Deterministic xorshift64 PRNG for reproducible synthetic benchmarks and tests.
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
    fn rand_seq(&mut self, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|_| BASES[(self.next_u64() & 3) as usize])
            .collect()
    }
    fn mutate(&mut self, seq: &[u8], sub_rate: f64) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let thresh = (sub_rate * (u32::MAX as f64)) as u64;
        seq.iter()
            .map(|&b| {
                if (self.next_u64() & 0xFFFF_FFFF) < thresh {
                    let mut alt = BASES[(self.next_u64() & 3) as usize];
                    if alt == b {
                        alt = match b {
                            b'A' => b'C',
                            b'C' => b'G',
                            b'G' => b'T',
                            _ => b'A',
                        };
                    }
                    alt
                } else {
                    b
                }
            })
            .collect()
    }
}

/// Synthesize a realistic bacterial 16S/23S/5S sequence embedding the consensus Rfam motifs.
fn synthesize_from_blocks(
    rng: &mut Rng,
    len: usize,
    blocks: &[crate::motifs::MotifBlock],
) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut seq = rng.rand_seq(len);
    for blk in blocks {
        let pos = blk.model_pos as usize;
        if pos + 16 <= len {
            for j in 0..16 {
                let best_b = (0..4)
                    .max_by_key(|&b| blk.pwm[j][b])
                    .unwrap_or(0);
                seq[pos + j] = BASES[best_b];
            }
        }
    }
    seq
}

fn synthesize_5s() -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    (0..RF00001_5S_LEN)
        .map(|c| {
            let best_b = (0..4)
                .max_by_key(|&b| RF00001_5S_PWM[c][b])
                .unwrap_or(0);
            BASES[best_b]
        })
        .collect()
}

#[test]
fn test_spaced_seed_palindromic_canonical_invariance() {
    let mut rng = Rng::new(42);
    for k in 15..=21usize {
        let shapes = SpacedShape::spaced_pair(k);
        for sh in &shapes {
            assert!(sh.is_palindromic(), "shape {} for k={k} not palindromic", sh.shape_id);
            for _ in 0..50 {
                let win = rng.rand_seq(sh.span);
                let rc = revcomp(&win);
                let (k_fwd, s_fwd) = extract_spaced_at(&win, 0, sh).unwrap();
                let (k_rev, s_rev) = extract_spaced_at(&rc, 0, sh).unwrap();
                assert_eq!(k_fwd, k_rev, "canonical key mismatch for k={k}");
                if win != rc {
                    assert_ne!(s_fwd, s_rev, "strand bits should flip on revcomp");
                }
            }
        }
    }
}

#[test]
fn test_2bit_packing_and_banded_identity() {
    let mut rng = Rng::new(101);
    let seq = rng.rand_seq(257);
    let packed = pack_2bit(&seq);
    let unpacked = unpack_2bit_slice(&packed, 0, seq.len());
    assert_eq!(seq, unpacked);

    // Exact match inside padded reference
    let mut ref_seq = rng.rand_seq(10);
    ref_seq.extend_from_slice(&seq[..150]);
    ref_seq.extend_from_slice(&rng.rand_seq(10));
    let (ed0, _, id0) = banded_semi_global_identity(&seq[..150], &ref_seq, 12);
    assert_eq!(ed0, 0);
    assert!((id0 - 1.0).abs() < 1e-9);

    // 10% mutated query
    let mut q_mut = seq[..150].to_vec();
    for i in (5..150).step_by(10) {
        q_mut[i] = if q_mut[i] == b'A' { b'G' } else { b'A' };
    }
    let (ed1, _, id1) = banded_semi_global_identity(&q_mut, &ref_seq, 12);
    assert_eq!(ed1, 15);
    assert!((id1 - 0.90).abs() < 1e-9);
}

#[test]
fn test_index_roundtrip_and_rna_u_normalization() {
    let dir = temp_dir("roundtrip");
    let ref_fa = dir.join("silva_test.fa");
    let idx_path = dir.join("test.rrnaidx");

    let mut rng = Rng::new(777);
    let s1 = rng.rand_seq(1500);
    // Convert T -> U in FASTA to verify SILVA RNA-alphabet handling
    let s1_rna: Vec<u8> = s1.iter().map(|&b| if b == b'T' { b'U' } else { b }).collect();
    let s2 = rng.rand_seq(2900);

    let fa_content = format!(
        ">ACC1 Bacteria;Pseudomonadota;Gammaproteobacteria;Oceanospirillales;Halomonadaceae;Halomonas;Halomonas sp.\n{}\n>ACC2 Bacteria;Bacteroidota;Bacteroidia;Flavobacteriales;Flavobacteriaceae;Polaribacter;Polaribacter sp.\n{}\n",
        String::from_utf8_lossy(&s1_rna),
        String::from_utf8_lossy(&s2),
    );
    fs::write(&ref_fa, fa_content).unwrap();

    let cfg = IndexBuildConfig {
        k: 19,
        window: 4,
        spaced: true,
        max_occ: 16,
        store_seqs: Some(true),
        max_seqs: None,
    };
    let idx = RrnaIndex::build(&[ref_fa], &cfg).unwrap();
    assert_eq!(idx.seqs.len(), 2);
    assert_eq!(idx.seqs[0].rrna_type, RrnaType::R16S);
    assert_eq!(idx.seqs[1].rrna_type, RrnaType::R23S);
    idx.save(&idx_path).unwrap();

    let loaded = RrnaIndex::load(&idx_path).unwrap();
    assert_eq!(loaded.k, 19);
    assert_eq!(loaded.window, 4);
    assert!(loaded.spaced);
    assert_eq!(loaded.seqs.len(), 2);
    assert_eq!(loaded.n_keys, idx.n_keys);
    assert_eq!(loaded.postings.len(), idx.postings.len());

    // Query forward & reverse-complement reads from sequence 1 (which was RNA U-encoded!)
    let q_fwd = &s1[200..350];
    let q_rev = revcomp(&s1[500..650]);
    let d_fwd = classify_read(q_fwd, &loaded, 2, 0.80);
    let d_rev = classify_read(q_rev.as_slice(), &loaded, 2, 0.80);
    assert!(d_fwd.is_rrna);
    assert_eq!(d_fwd.rrna_type, RrnaType::R16S);
    assert_eq!(d_fwd.strand, 0);
    assert!(d_fwd.identity >= 0.99);
    assert!(d_rev.is_rrna);
    assert_eq!(d_rev.strand, 1);
    assert!(d_rev.identity >= 0.99);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_sensitivity_specificity_100_95_85_and_paired_in_sync() {
    let dir = temp_dir("sens_spec");
    let ref_fa = dir.join("refs.fa");

    let mut rng = Rng::new(2026);
    let mut ref_seqs: Vec<Vec<u8>> = Vec::new();
    let mut fa_buf = String::new();
    for i in 0..4 {
        let s = rng.rand_seq(1540);
        fa_buf.push_str(&format!(
            ">REF16S_{i} Bacteria;Pseudomonadota;Gammaproteobacteria;Alteromonadales;Colwelliaceae;Colwellia;Colwellia sp.{i}\n{}\n",
            String::from_utf8_lossy(&s)
        ));
        ref_seqs.push(s);
    }
    fs::write(&ref_fa, fa_buf).unwrap();

    // Test both sequence-backed (store_seqs=true) and sequence-free (store_seqs=false) modes
    for store_seqs in [true, false] {
        let cfg = IndexBuildConfig {
            k: 18,
            window: 4,
            spaced: true,
            max_occ: 16,
            store_seqs: Some(store_seqs),
            max_seqs: None,
        };
        let idx = RrnaIndex::build(&[ref_fa.clone()], &cfg).unwrap();

        for (label, sub_rate, min_sens) in [
            ("100pct", 0.00, 0.99),
            ("95pct", 0.05, 0.98),
            ("85pct", 0.15, 0.90),
        ] {
            let n_reads = 200usize;
            let mut tp = 0usize;
            for i in 0..n_reads {
                let rseq = &ref_seqs[i % ref_seqs.len()];
                let start = (rng.next_u64() as usize) % (rseq.len() - 150);
                let mut read = rng.mutate(&rseq[start..start + 150], sub_rate);
                if i % 2 == 1 {
                    read = revcomp(&read);
                }
                let dec = classify_read(&read, &idx, 2, 0.80);
                if dec.is_rrna {
                    tp += 1;
                }
            }
            let sens = (tp as f64) / (n_reads as f64);
            assert!(
                sens >= min_sens,
                "store_seqs={store_seqs} {label}: sensitivity {sens:.3} < {min_sens}"
            );
        }

        // Specificity on random non-rRNA mRNA reads
        let n_neg = 400usize;
        let mut fp = 0usize;
        for _ in 0..n_neg {
            let mrna = rng.rand_seq(150);
            let dec = classify_read(&mrna, &idx, 2, 0.80);
            if dec.is_rrna {
                fp += 1;
            }
        }
        let spec = 1.0 - (fp as f64) / (n_neg as f64);
        assert!(
            spec >= 0.995,
            "store_seqs={store_seqs}: specificity {spec:.4} < 0.995 (fp={fp})"
        );
    }

    // End-to-end paired-end --paired_in synchronization test with gzipped FASTQ I/O
    let idx_path = dir.join("refs.rrnaidx");
    let idx = RrnaIndex::build(&[ref_fa], &IndexBuildConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    let r1_path = dir.join("reads_R1.fq.gz");
    let r2_path = dir.join("reads_R2.fq.gz");
    let out_rrna = dir.join("rrna.fq.gz");
    let out_other = dir.join("norrna.fq.gz");
    let stats_path = dir.join("stats.json");
    let tax_path = dir.join("tax.tsv");

    {
        let mut w1 = AutoWriter::create(&r1_path, 1).unwrap();
        let mut w2 = AutoWriter::create(&r2_path, 1).unwrap();
        let qual = "I".repeat(150);
        // 30 pairs: both rRNA (10 @ 100%, 10 @ 95%, 10 @ 85% revcomp)
        // 20 pairs: R1 rRNA + R2 mRNA (tests strict --paired_in!)
        // 50 pairs: both mRNA
        for i in 0..100usize {
            let (s1, s2) = if i < 30 {
                let rate = if i < 10 { 0.0 } else if i < 20 { 0.05 } else { 0.15 };
                let rseq = &ref_seqs[i % ref_seqs.len()];
                let p1 = 50 + (i * 17) % 1000;
                let p2 = p1 + 200;
                let m1 = rng.mutate(&rseq[p1..p1 + 150], rate);
                let m2 = revcomp(&rng.mutate(&rseq[p2..p2 + 150], rate));
                (m1, m2)
            } else if i < 50 {
                let rseq = &ref_seqs[i % ref_seqs.len()];
                let p1 = 100 + (i * 13) % 1000;
                (rseq[p1..p1 + 150].to_vec(), rng.rand_seq(150))
            } else {
                (rng.rand_seq(150), rng.rand_seq(150))
            };
            let rec1 = format!("@pair_{i}/1\n{}\n+\n{qual}\n", String::from_utf8_lossy(&s1));
            let rec2 = format!("@pair_{i}/2\n{}\n+\n{qual}\n", String::from_utf8_lossy(&s2));
            w1.write_all(rec1.as_bytes()).unwrap();
            w2.write_all(rec2.as_bytes()).unwrap();
        }
        w1.finish().unwrap();
        w2.finish().unwrap();
    }

    let fcfg = FilterConfig {
        r1: Some(r1_path),
        r2: Some(r2_path),
        out_rrna: Some(out_rrna.clone()),
        out_other: Some(out_other.clone()),
        stats_json: Some(stats_path.clone()),
        tax_out: Some(tax_path.clone()),
        sample: "syn_test".to_string(),
        paired_in: true,
        min_hits: 2,
        min_id: 0.80,
        threads: 2,
        ..Default::default()
    };
    let loaded = RrnaIndex::load(&idx_path).unwrap();
    let stats = run_filter(&loaded, &fcfg).unwrap();
    assert_eq!(stats.input_pairs, 100);
    assert_eq!(stats.rrna_pairs + stats.other_pairs, 100);
    // All 50 true rRNA/mixed pairs should be captured (allowing at most 1 missed 85% pair)
    assert!(stats.rrna_pairs >= 49, "expected >=49 rRNA pairs, got {}", stats.rrna_pairs);
    assert!(stats.other_pairs >= 50, "expected >=50 other pairs, got {}", stats.other_pairs);

    // Verify strict pair synchronization in both interleaved gzipped outputs
    for out_p in [&out_rrna, &out_other] {
        let mut r = FastxReader::open(out_p).unwrap();
        let mut n = 0usize;
        while let Some(rec1) = r.next_record().unwrap() {
            let rec2 = r.next_record().unwrap().expect("unpaired record in output!");
            let id1 = rec1.id_str().trim_end_matches("/1");
            let id2 = rec2.id_str().trim_end_matches("/2");
            assert_eq!(id1, id2, "mate pair desynchronized: {} vs {}", rec1.id_str(), rec2.id_str());
            n += 1;
        }
        assert!(n > 0);
    }

    // Verify stats JSON and taxonomy TSV exist and contain expected fields
    let stats_txt = fs::read_to_string(&stats_path).unwrap();
    assert!(stats_txt.contains("\"paired_in\": true"));
    let tax_txt = fs::read_to_string(&tax_path).unwrap();
    assert!(tax_txt.contains("Bacteria;Pseudomonadota"));
    assert!(tax_txt.contains("Colwellia"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_lca_taxonomy_resolution() {
    let mut tree = TaxonomyTree::new();
    let t1 = tree.intern_lineage("Bacteria;Pseudomonadota;Gammaproteobacteria;Oceanospirillales;Halomonadaceae;Halomonas");
    let t2 = tree.intern_lineage("Bacteria;Pseudomonadota;Gammaproteobacteria;Oceanospirillales;Halomonadaceae;Cobetia");
    let t3 = tree.intern_lineage("Bacteria;Bacteroidota;Bacteroidia;Flavobacteriales;Flavobacteriaceae;Polaribacter");

    let lca12 = tree.lca(t1, t2);
    assert_eq!(
        tree.lineage_string(lca12),
        "Bacteria;Pseudomonadota;Gammaproteobacteria;Oceanospirillales;Halomonadaceae"
    );
    let lca13 = tree.lca(t1, t3);
    assert_eq!(tree.lineage_string(lca13), "Bacteria");
}

#[test]
fn test_scan_builtin_operon_forward_and_reverse_mimag() {
    let dir = temp_dir("scan_builtin");
    let mag_fa = dir.join("test_mag.fa");
    let gff_path = dir.join("test.gff3");
    let sum_path = dir.join("summary.tsv");

    let mut rng = Rng::new(9001);
    let s16 = synthesize_from_blocks(&mut rng, BAC_16S_BLOCKS_LEN, BAC_16S_BLOCKS);
    let s23 = synthesize_from_blocks(&mut rng, BAC_23S_BLOCKS_LEN, BAC_23S_BLOCKS);
    let s5 = synthesize_5s();

    // Build a synthetic bacterial operon on forward strand: flank + 16S + ITS + 23S + spacer + 5S + flank
    let mut contig_fwd = rng.rand_seq(5000);
    let s16_start = contig_fwd.len() + 1;
    contig_fwd.extend_from_slice(&s16);
    contig_fwd.extend_from_slice(&rng.rand_seq(400));
    let s23_start = contig_fwd.len() + 1;
    contig_fwd.extend_from_slice(&s23);
    contig_fwd.extend_from_slice(&rng.rand_seq(100));
    let s5_start = contig_fwd.len() + 1;
    contig_fwd.extend_from_slice(&s5);
    contig_fwd.extend_from_slice(&rng.rand_seq(5000));

    // Also place a reverse-complemented 16S gene on a second contig
    let mut contig_rev = rng.rand_seq(3000);
    contig_rev.extend_from_slice(&revcomp(&s16));
    contig_rev.extend_from_slice(&rng.rand_seq(3000));

    let fa = format!(
        ">CONTIG_FWD\n{}\n>CONTIG_REV\n{}\n",
        String::from_utf8_lossy(&contig_fwd),
        String::from_utf8_lossy(&contig_rev)
    );
    fs::write(&mag_fa, fa).unwrap();

    let cfg = ScanConfig {
        inputs: vec![mag_fa.to_string_lossy().into_owned()],
        index_path: None,
        kingdom: ScanKingdom::All,
        builtin_5s: true,
        min_completeness: 0.15,
        threads: 2,
        gff_out: Some(gff_path.clone()),
        summary_out: Some(sum_path.clone()),
        ..Default::default()
    };

    let rep = run_scan(&cfg).unwrap();
    assert_eq!(rep.summaries.len(), 1);
    let s = &rep.summaries[0];
    assert!(s.has_16s, "missing 16S");
    assert!(s.has_23s, "missing 23S");
    assert!(s.has_5s, "missing 5S");
    assert!(s.mimag_rrna_complete, "should be MIMAG rRNA complete");
    assert_eq!(s.n_16s, 2, "expected 2 16S calls (fwd + rev), got {}", s.n_16s);
    assert_eq!(s.n_23s, 1);
    assert_eq!(s.n_5s, 1);

    // Check coordinates on CONTIG_FWD are accurate within +/- 20 bp
    let c16 = rep.calls.iter().find(|c| c.contig_id == "CONTIG_FWD" && c.rrna_type == RrnaType::R16S).unwrap();
    let c23 = rep.calls.iter().find(|c| c.contig_id == "CONTIG_FWD" && c.rrna_type == RrnaType::R23S).unwrap();
    let c5 = rep.calls.iter().find(|c| c.contig_id == "CONTIG_FWD" && c.rrna_type == RrnaType::R5S).unwrap();
    assert_eq!(c16.strand, '+');
    assert_eq!(c23.strand, '+');
    assert_eq!(c5.strand, '+');
    assert!((c16.start as isize - s16_start as isize).abs() <= 20);
    assert!((c23.start as isize - s23_start as isize).abs() <= 20);
    assert!((c5.start as isize - s5_start as isize).abs() <= 10);

    // Check reverse-strand 16S on CONTIG_REV
    let c16_rev = rep.calls.iter().find(|c| c.contig_id == "CONTIG_REV" && c.rrna_type == RrnaType::R16S).unwrap();
    assert_eq!(c16_rev.strand, '-');

    // Verify GFF3 output format
    let gff = fs::read_to_string(&gff_path).unwrap();
    assert!(gff.starts_with("##gff-version 3\n"));
    assert!(gff.contains("Name=16S_rRNA"));
    assert!(gff.contains("Name=23S_rRNA"));
    assert!(gff.contains("Name=5S_rRNA"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_scan_with_index_taxonomy_and_outseq() {
    let dir = temp_dir("scan_index");
    let ref_fa = dir.join("silva_sub.fa");
    let idx_path = dir.join("silva_sub.rrnaidx");
    let mag_fa = dir.join("mag1.fa");
    let gff_path = dir.join("mag1.gff3");
    let outseq_path = dir.join("mag1.rrna.fa");
    let genes_path = dir.join("rrna_genes.tsv");
    let contigs_path = dir.join("rrna_contigs.tsv");

    let mut rng = Rng::new(31415);
    let s16 = rng.rand_seq(1530);
    let s23 = rng.rand_seq(2910);
    let s5 = synthesize_5s();

    fs::write(
        &ref_fa,
        format!(
            ">SSU_1 Bacteria;Bacteroidota;Bacteroidia;Flavobacteriales;Flavobacteriaceae;Polaribacter;Polaribacter irgensii\n{}\n>LSU_1 Bacteria;Bacteroidota;Bacteroidia;Flavobacteriales;Flavobacteriaceae;Polaribacter;Polaribacter irgensii\n{}\n",
            String::from_utf8_lossy(&s16),
            String::from_utf8_lossy(&s23),
        ),
    )
    .unwrap();

    let idx = RrnaIndex::build(&[ref_fa], &IndexBuildConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    // Embed 16S (mutated 3%) + 23S (mutated 3%) + 5S (built-in supplement!) in a contig
    let mut contig = rng.rand_seq(4000);
    contig.extend_from_slice(&rng.mutate(&s16, 0.03));
    contig.extend_from_slice(&rng.rand_seq(400));
    contig.extend_from_slice(&rng.mutate(&s23, 0.03));
    contig.extend_from_slice(&rng.rand_seq(100));
    contig.extend_from_slice(&s5);
    contig.extend_from_slice(&rng.rand_seq(4000));
    fs::write(&mag_fa, format!(">NODE_1\n{}\n", String::from_utf8_lossy(&contig))).unwrap();

    let cfg = ScanConfig {
        inputs: vec![mag_fa.to_string_lossy().into_owned()],
        index_path: Some(idx_path),
        kingdom: ScanKingdom::All,
        builtin_5s: true,
        min_completeness: 0.15,
        max_evalue: 1e-6,
        threads: 2,
        gff_out: Some(gff_path.clone()),
        outseq: Some(outseq_path.clone()),
        genes_tsv: Some(genes_path.clone()),
        contigs_tsv: Some(contigs_path.clone()),
        ..Default::default()
    };

    let rep = run_scan(&cfg).unwrap();
    let s = &rep.summaries[0];
    assert!(s.has_16s && s.has_23s && s.has_5s, "expected 16S+23S+5S, got {:?}", s);
    assert!(s.mimag_rrna_complete);
    let genes_txt = fs::read_to_string(&genes_path).unwrap();
    assert!(genes_txt.contains("Polaribacter"));
    let contigs_txt = fs::read_to_string(&contigs_path).unwrap();
    assert!(contigs_txt.contains("NODE_1"));
    assert!(contigs_txt.contains("16S_rRNA"));
    let outseq_txt = fs::read_to_string(&outseq_path).unwrap();
    assert!(outseq_txt.contains(">16S_rRNA::NODE_1:"));
    assert!(outseq_txt.contains(">23S_rRNA::NODE_1:"));
    assert!(outseq_txt.contains(">5S_rRNA::NODE_1:"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_interleaved_filter_and_hits_table() {
    let dir = temp_dir("interleaved");
    let ref_fa = dir.join("ref.fa");
    let idx_path = dir.join("ref.rrnaidx");
    let inter_in = dir.join("interleaved.fq.gz");
    let out_rrna = dir.join("rrna.fq.gz");
    let out_other = dir.join("other.fq.gz");
    let hits_path = dir.join("hits.tsv");
    let counts_path = dir.join("counts.tsv");

    let mut rng = Rng::new(555);
    let s16 = rng.rand_seq(1500);
    fs::write(
        &ref_fa,
        format!(
            ">A1 Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Bacillus\n{}\n",
            String::from_utf8_lossy(&s16)
        ),
    )
    .unwrap();
    let idx = RrnaIndex::build(&[ref_fa], &IndexBuildConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();

    {
        let mut w = AutoWriter::create(&inter_in, 1).unwrap();
        let qual = "J".repeat(150);
        for i in 0..20usize {
            let (m1, m2) = if i < 10 {
                (s16[100..250].to_vec(), revcomp(&s16[300..450]))
            } else {
                (rng.rand_seq(150), rng.rand_seq(150))
            };
            w.write_all(
                format!(
                    "@r{i}/1\n{}\n+\n{qual}\n@r{i}/2\n{}\n+\n{qual}\n",
                    String::from_utf8_lossy(&m1),
                    String::from_utf8_lossy(&m2)
                )
                .as_bytes(),
            )
            .unwrap();
        }
        w.finish().unwrap();
    }

    let loaded = RrnaIndex::load(&idx_path).unwrap();
    let fcfg = FilterConfig {
        interleaved: Some(inter_in),
        out_rrna: Some(out_rrna),
        out_other: Some(out_other),
        hits_out: Some(hits_path.clone()),
        counts_tsv: Some(counts_path.clone()),
        sample: "s1".to_string(),
        paired_in: true,
        min_hits: 2,
        min_id: 0.80,
        threads: 2,
        ..Default::default()
    };
    let stats = run_filter(&loaded, &fcfg).unwrap();
    assert_eq!(stats.input_pairs, 20);
    assert_eq!(stats.rrna_pairs, 10);
    assert_eq!(stats.other_pairs, 10);

    let counts = fs::read_to_string(&counts_path).unwrap();
    assert_eq!(counts.trim(), "s1\tnorrna\t20");
    let hits = fs::read_to_string(&hits_path).unwrap();
    assert!(hits.contains("Bacillus"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_low_complexity_kmer_filter() {
    let encode = |s: &[u8]| -> u64 {
        let mut v = 0u64;
        for &b in s {
            v = (v << 2) | (BASE_TO_2BIT[b as usize] as u64);
        }
        v
    };
    assert!(is_low_complexity_kmer(encode(b"GGGGGGGGGGGGGGGGGG"), 18));
    assert!(is_low_complexity_kmer(encode(b"ATATATATATATATATAT"), 18));
    assert!(is_low_complexity_kmer(encode(b"TACTACTACTACTACTAC"), 18));
    assert!(!is_low_complexity_kmer(encode(b"GTGCCAGCAGCCGCGGTA"), 18));
    assert!(!is_low_complexity_kmer(encode(b"AACGGGATTAGATACCCG"), 18));
}

#[test]
fn test_scan_partial_fragments_no_flank_overprojection_and_not_mimag_complete() {
    let dir = temp_dir("partial_frag");
    let mag_fa = dir.join("frag.fa");
    let mut rng = Rng::new(12345);

    let full_23s = synthesize_from_blocks(&mut rng, BAC_23S_BLOCKS_LEN, BAC_23S_BLOCKS);
    let full_16s = synthesize_from_blocks(&mut rng, BAC_16S_BLOCKS_LEN, BAC_16S_BLOCKS);
    let frag_23s = &full_23s[full_23s.len() - 700..];
    let frag_16s = &full_16s[..500];

    let mut contig = rng.rand_seq(5000);
    let f23_start = contig.len() + 1; // 5001
    contig.extend_from_slice(frag_23s);
    let f23_end = contig.len(); // 5700
    contig.extend_from_slice(&rng.rand_seq(5000));
    let f16_start = contig.len() + 1; // 10701
    contig.extend_from_slice(frag_16s);
    let f16_end = contig.len(); // 11200
    contig.extend_from_slice(&rng.rand_seq(5000));

    fs::write(&mag_fa, format!(">FRAG\n{}\n", String::from_utf8_lossy(&contig))).unwrap();

    let cfg = ScanConfig {
        inputs: vec![mag_fa.to_string_lossy().into_owned()],
        kingdom: ScanKingdom::All,
        builtin_5s: true,
        min_completeness: 0.15,
        threads: 2,
        ..Default::default()
    };
    let rep = run_scan(&cfg).unwrap();
    let s = &rep.summaries[0];
    assert!(!s.has_16s, "partial 16S fragment must not set has_16s");
    assert!(!s.has_23s, "partial 23S fragment must not set has_23s");
    assert!(!s.mimag_rrna_complete, "partial fragments must not pass MIMAG");

    for c in &rep.calls {
        assert!(c.partial, "fragment call {:?} must be marked partial", c);
        assert!(c.completeness < 0.45, "fragment completeness too high: {}", c.completeness);
        match c.rrna_type {
            RrnaType::R23S => {
                assert!(c.start >= f23_start, "23S projected into upstream flank: {} < {}", c.start, f23_start);
                assert!(c.end <= f23_end + 30, "23S projected into downstream flank: {} > {}", c.end, f23_end);
            }
            RrnaType::R16S => {
                assert!(c.start + 30 >= f16_start, "16S projected into upstream flank: {} < {}", c.start, f16_start);
                assert!(c.end <= f16_end, "16S projected into downstream flank: {} > {}", c.end, f16_end);
            }
            _ => {}
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_scan_eukaryotic_18s_28s_not_mimag_prokaryotic() {
    let dir = temp_dir("scan_euk");
    let euk_fa = dir.join("yeast_syn.fa");
    let mut rng = Rng::new(7777);

    let s18 = synthesize_from_blocks(&mut rng, EUK_18S_BLOCKS_LEN, EUK_18S_BLOCKS);
    let s28 = synthesize_from_blocks(&mut rng, EUK_28S_BLOCKS_LEN, EUK_28S_BLOCKS);

    let mut contig = rng.rand_seq(2000);
    contig.extend_from_slice(&s18);
    contig.extend_from_slice(&rng.rand_seq(500));
    contig.extend_from_slice(&s28);
    contig.extend_from_slice(&rng.rand_seq(2000));

    fs::write(&euk_fa, format!(">CHR1\n{}\n", String::from_utf8_lossy(&contig))).unwrap();

    let cfg = ScanConfig {
        inputs: vec![euk_fa.to_string_lossy().into_owned()],
        kingdom: ScanKingdom::All,
        builtin_5s: true,
        min_completeness: 0.15,
        threads: 2,
        ..Default::default()
    };
    let rep = run_scan(&cfg).unwrap();
    let s = &rep.summaries[0];
    assert_eq!(s.n_18s, 1, "expected 1 eukaryotic 18S call");
    assert_eq!(s.n_28s, 1, "expected 1 eukaryotic 28S call");
    assert_eq!(s.n_16s, 0, "eukaryotic 18S must not be called as 16S");
    assert_eq!(s.n_23s, 0, "eukaryotic 28S must not be called as 23S");
    assert!(!s.has_16s && !s.has_23s && !s.mimag_rrna_complete);
    for c in &rep.calls {
        assert_eq!(c.kingdom, Kingdom::Eukaryota);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_filter_taxonomy_deterministic_with_tied_genera() {
    let dir = temp_dir("filter_det");
    let ref_fa = dir.join("refs.fa");
    let idx_path = dir.join("refs.rrnaidx");
    let reads_fq = dir.join("reads.fq");

    let mut rng = Rng::new(424242);
    let base_16s = rng.rand_seq(1540);
    let genera = [
        "Escherichia",
        "Salmonella",
        "Klebsiella",
        "Cronobacter",
        "Enterobacter",
        "Citrobacter",
        "Serratia",
        "Pantoea",
    ];
    let mut ref_buf = String::new();
    for (gi, g) in genera.iter().enumerate() {
        let variant = rng.mutate(&base_16s, 0.01);
        ref_buf.push_str(&format!(
            ">REF_{gi} Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;{g};{g} sp.\n{}\n",
            String::from_utf8_lossy(&variant)
        ));
    }
    fs::write(&ref_fa, ref_buf).unwrap();

    let idx = RrnaIndex::build(&[ref_fa], &IndexBuildConfig::default()).unwrap();
    idx.save(&idx_path).unwrap();
    let loaded = RrnaIndex::load(&idx_path).unwrap();

    // Generate 200 reads drawn from base_16s (close to all 8 genera)
    let qual = "I".repeat(150);
    let mut fq_buf = String::new();
    for i in 0..200usize {
        let start = (i * 7) % (base_16s.len() - 150);
        let rseq = &base_16s[start..start + 150];
        fq_buf.push_str(&format!("@r{i}\n{}\n+\n{qual}\n", String::from_utf8_lossy(rseq)));
    }
    fs::write(&reads_fq, fq_buf).unwrap();

    let mut first_hits: Option<String> = None;
    let mut first_tax: Option<String> = None;
    for run in 0..5usize {
        let hits_p = dir.join(format!("hits_{run}.tsv"));
        let tax_p = dir.join(format!("tax_{run}.tsv"));
        let fcfg = FilterConfig {
            single: Some(reads_fq.clone()),
            hits_out: Some(hits_p.clone()),
            tax_out: Some(tax_p.clone()),
            threads: if run % 2 == 0 { 1 } else { 2 },
            ..Default::default()
        };
        run_filter(&loaded, &fcfg).unwrap();
        let h = fs::read_to_string(&hits_p).unwrap();
        let t = fs::read_to_string(&tax_p).unwrap();
        if let Some(ref prev_h) = first_hits {
            assert_eq!(&h, prev_h, "hits_out differed on run {run}");
            assert_eq!(&t, first_tax.as_ref().unwrap(), "tax_out differed on run {run}");
        } else {
            first_hits = Some(h);
            first_tax = Some(t);
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_scan_and_filter_reject_aliased_input_without_truncating() {
    let dir = temp_dir("io_alias_guard");
    let copy_fa = dir.join("copy.fa");
    let summary_tsv = dir.join("ss.tsv");
    let original = ">seq1\nACGTACGTACGTACGTACGT\n";
    fs::write(&copy_fa, original).unwrap();

    // Direct self-aliasing in scan (--outseq == input) must fail and preserve input.
    let scan_err = run_scan(&ScanConfig {
        inputs: vec![copy_fa.to_string_lossy().into_owned()],
        outseq: Some(copy_fa.clone()),
        summary_out: Some(summary_tsv.clone()),
        threads: 1,
        ..Default::default()
    })
    .unwrap_err();
    assert!(
        scan_err.to_string().contains("aliases input"),
        "unexpected scan error: {scan_err}"
    );
    assert_eq!(fs::read_to_string(&copy_fa).unwrap(), original);
    assert!(!summary_tsv.exists());

    // Hard link and symlink aliasing in filter must also fail and preserve input.
    let hard_alias = dir.join("hard_copy.fa");
    fs::hard_link(&copy_fa, &hard_alias).unwrap();
    #[cfg(unix)]
    let sym_alias = {
        let p = dir.join("sym_copy.fa");
        std::os::unix::fs::symlink(&copy_fa, &p).unwrap();
        p
    };

    let ref_fa = dir.join("ref.fa");
    fs::write(&ref_fa, ">r1 Bacteria\nACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    let idx = RrnaIndex::build(&[ref_fa], &IndexBuildConfig::default()).unwrap();

    for out_alias in [&copy_fa, &hard_alias] {
        let filt_err = run_filter(
            &idx,
            &FilterConfig {
                single: Some(copy_fa.clone()),
                out_other: Some(out_alias.clone()),
                threads: 1,
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(
            filt_err.to_string().contains("aliases input"),
            "unexpected filter error: {filt_err}"
        );
        assert_eq!(fs::read_to_string(&copy_fa).unwrap(), original);
    }

    #[cfg(unix)]
    {
        let sym_err = run_filter(
            &idx,
            &FilterConfig {
                single: Some(copy_fa.clone()),
                out_other: Some(sym_alias),
                threads: 1,
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(
            sym_err.to_string().contains("aliases input"),
            "unexpected symlink filter error: {sym_err}"
        );
        assert_eq!(fs::read_to_string(&copy_fa).unwrap(), original);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_scan_5s_contig_edge_truncation_and_internal_deletion() {
    let dir = temp_dir("scan_5s_edge_indel");
    let mag_fa = dir.join("edge_5s.fa");
    let mut rng = Rng::new(7331);

    let full_5s = synthesize_5s();
    // 1. Contig-edge 5'-truncated 5S (missing first 12 bp, starting at position 2 of contig)
    let mut c_edge = vec![b'A'];
    c_edge.extend_from_slice(&full_5s[12..]);
    c_edge.extend_from_slice(&rng.rand_seq(2000));

    // 2. Internal 7-bp deletion in 3' arm (loop D / helix IV, cols 82..89)
    let mut del_5s = Vec::with_capacity(full_5s.len() - 7);
    del_5s.extend_from_slice(&full_5s[..82]);
    del_5s.extend_from_slice(&full_5s[89..]);
    let mut c_del = rng.rand_seq(1500);
    c_del.extend_from_slice(&del_5s);
    c_del.extend_from_slice(&rng.rand_seq(1500));

    fs::write(
        &mag_fa,
        format!(
            ">EDGE_5S\n{}\n>DEL_5S\n{}\n",
            String::from_utf8_lossy(&c_edge),
            String::from_utf8_lossy(&c_del),
        ),
    )
    .unwrap();

    let cfg = ScanConfig {
        inputs: vec![mag_fa.to_string_lossy().into_owned()],
        kingdom: ScanKingdom::Bac,
        builtin_5s: true,
        threads: 2,
        ..Default::default()
    };
    let rep = run_scan(&cfg).unwrap();
    assert!(
        rep.calls
            .iter()
            .any(|c| c.contig_id == "EDGE_5S" && c.rrna_type == RrnaType::R5S && c.start <= 10),
        "5'-truncated contig-edge 5S rRNA must be detected, got {:?}",
        rep.calls
    );
    assert!(
        rep.calls
            .iter()
            .any(|c| c.contig_id == "DEL_5S" && c.rrna_type == RrnaType::R5S),
        "5S rRNA with 7-bp internal deletion must be detected, got {:?}",
        rep.calls
    );

    let _ = fs::remove_dir_all(&dir);
}

