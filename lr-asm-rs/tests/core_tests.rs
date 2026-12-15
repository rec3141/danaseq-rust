//! Comprehensive unit and integration tests for `lr-asm-rs`.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use lr_asm_rs::minimizer::{density_threshold, extract_hpc_minimizers};
use lr_asm_rs::seq::revcomp;
use lr_asm_rs::{assemble, AsmConfig};

/// Deterministic xorshift64* PRNG for reproducible synthetic genome and read tests.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545f4914f6cdd1d)
    }

    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

fn random_dna(len: usize, rng: &mut Rng) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    (0..len).map(|_| BASES[rng.next_usize(4)]).collect()
}

/// Simulates circular-genome reads with configurable homopolymer-indel rate and
/// non-homopolymer substitution/indel rate.
fn simulate_circular_reads(
    genome: &[u8],
    coverage: f64,
    read_len: usize,
    hp_indel_rate: f64,
    sub_rate: f64,
    nonhp_indel_rate: f64,
    rng: &mut Rng,
) -> Vec<Vec<u8>> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let g_len = genome.len();
    let n_reads = ((g_len as f64 * coverage) / (read_len as f64)).round() as usize;
    let mut reads = Vec::with_capacity(n_reads);

    for _ in 0..n_reads {
        let start = rng.next_usize(g_len);
        let mut raw = Vec::with_capacity(read_len);
        for j in 0..read_len {
            raw.push(genome[(start + j) % g_len]);
        }
        if rng.next_u64() & 1 == 1 {
            raw = revcomp(&raw);
        }

        let mut noisy = Vec::with_capacity(read_len + 64);
        let mut i = 0;
        while i < raw.len() {
            let b = raw[i];
            let run_start = i;
            i += 1;
            while i < raw.len() && raw[i] == b {
                i += 1;
            }
            let mut run_len = i - run_start;

            // Homopolymer length error (keeps run_len >= 1 when run_len >= 2).
            if run_len >= 2 && rng.next_f64() < hp_indel_rate * (run_len as f64) {
                if rng.next_u64() & 1 == 0 {
                    run_len += 1;
                } else {
                    run_len -= 1;
                }
            }

            for _ in 0..run_len {
                let r = rng.next_f64();
                if r < sub_rate {
                    let alt = BASES[(BASES.iter().position(|&x| x == b).unwrap() + 1 + rng.next_usize(3)) % 4];
                    noisy.push(alt);
                } else if r < sub_rate + nonhp_indel_rate * 0.5 {
                    // Deletion
                } else if r < sub_rate + nonhp_indel_rate {
                    // Insertion
                    noisy.push(b);
                    noisy.push(BASES[rng.next_usize(4)]);
                } else {
                    noisy.push(b);
                }
            }
        }
        reads.push(noisy);
    }
    reads
}

fn write_fasta(path: &PathBuf, reads: &[Vec<u8>]) {
    let mut w = BufWriter::new(File::create(path).unwrap());
    for (i, r) in reads.iter().enumerate() {
        writeln!(w, ">r{}", i).unwrap();
        w.write_all(r).unwrap();
        w.write_all(b"\n").unwrap();
    }
    w.flush().unwrap();
}

fn temp_test_dir(tag: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!("lr_asm_rs_test_{}_{}", tag, std::process::id()));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

/// Computes fraction of reference 21-mers present in assembled contigs (either strand).
fn kmer_genome_fraction(ref_seq: &[u8], contigs: &[Vec<u8>], k: usize) -> f64 {
    use std::collections::HashSet;
    let mut c_kmers: HashSet<Vec<u8>> = HashSet::new();
    for c in contigs {
        let rc = revcomp(c);
        for w in c.windows(k) {
            c_kmers.insert(w.to_vec());
        }
        for w in rc.windows(k) {
            c_kmers.insert(w.to_vec());
        }
    }
    let mut total = 0usize;
    let mut hits = 0usize;
    for w in ref_seq.windows(k).step_by(5) {
        total += 1;
        if c_kmers.contains(w) {
            hits += 1;
        }
    }
    (hits as f64) / (total.max(1) as f64)
}

#[test]
fn test_hpc_minimizer_homopolymer_invariance_and_rc_symmetry() {
    let mut rng = Rng::new(42);
    let base_seq = random_dna(20_000, &mut rng);

    // Mutate homopolymer run lengths aggressively without adding/removing distinct runs.
    let mut hp_mutated = Vec::with_capacity(base_seq.len() * 2);
    let mut i = 0;
    while i < base_seq.len() {
        let b = base_seq[i];
        i += 1;
        while i < base_seq.len() && base_seq[i] == b {
            i += 1;
        }
        let new_run = 1 + rng.next_usize(5);
        for _ in 0..new_run {
            hp_mutated.push(b);
        }
    }

    let thr = density_threshold(0.01);
    let mut m1 = Vec::new();
    let mut m2 = Vec::new();
    extract_hpc_minimizers(&base_seq, 13, thr, &mut m1);
    extract_hpc_minimizers(&hp_mutated, 13, thr, &mut m2);

    assert!(m1.len() > 80, "expected >80 minimizers, got {}", m1.len());
    assert_eq!(m1.len(), m2.len(), "HPC minimizer count must be invariant to homopolymer indels");
    for (a, b) in m1.iter().zip(m2.iter()) {
        assert_eq!(a.canon_code, b.canon_code);
        assert_eq!(a.hash, b.hash);
        assert_eq!(a.strand, b.strand);
    }

    // Reverse-complement symmetry check.
    let rc_seq = revcomp(&base_seq);
    let mut m_rc = Vec::new();
    extract_hpc_minimizers(&rc_seq, 13, thr, &mut m_rc);
    assert_eq!(m1.len(), m_rc.len());
    let n = base_seq.len() as u32;
    for (a, b) in m1.iter().zip(m_rc.iter().rev()) {
        assert_eq!(a.canon_code, b.canon_code);
        assert_eq!(a.hash, b.hash);
        assert_eq!(a.strand, !b.strand);
        assert_eq!(b.pos, n - a.end);
        assert_eq!(b.end, n - a.pos);
    }
}

#[test]
fn test_circular_100kb_with_3kb_repeat_hifi_1pct() {
    let mut rng = Rng::new(1001);
    let mut genome = random_dna(100_000, &mut rng);
    let repeat = random_dna(3_000, &mut rng);
    genome[10_000..13_000].copy_from_slice(&repeat);
    genome[55_000..58_000].copy_from_slice(&repeat);

    // 1% total HiFi error: 0.6% homopolymer indels + 0.3% subs + 0.1% non-HP indels.
    let reads = simulate_circular_reads(&genome, 25.0, 10_000, 0.006, 0.003, 0.001, &mut rng);
    let dir = temp_test_dir("circ_hifi");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &reads);

    let cfg = AsmConfig {
        input_path: reads_fa,
        out_dir: out_dir.clone(),
        min_l: 13,
        density: 0.005,
        k_list: vec![8, 15, 25],
        min_abund: 2,
        min_contig: 2000,
        threads: 2,
        enable_healing: true,
    };

    let rep = assemble(&cfg).unwrap();
    assert_eq!(
        rep.pass3.contigs.len(),
        1,
        "expected 1 circular contig, got {} (lens={:?})",
        rep.pass3.contigs.len(),
        rep.pass3.contigs.iter().map(|c| (c.seq.len(), c.is_circular)).collect::<Vec<_>>()
    );
    let ctg = &rep.pass3.contigs[0];
    assert!(ctg.is_circular, "expected circular=yes");
    assert!(
        ctg.seq.len() >= 99_000 && ctg.seq.len() <= 101_000,
        "expected ~100 kb circular contig, got {} bp",
        ctg.seq.len()
    );
    let gf = kmer_genome_fraction(&genome, &[ctg.seq.clone()], 21);
    assert!(gf >= 0.99, "expected >=99% 21-mer genome recovery, got {:.4}", gf);

    let fasta_txt = fs::read_to_string(out_dir.join("contigs.fasta")).unwrap();
    assert!(fasta_txt.contains("circular=yes"));
    let gfa_txt = fs::read_to_string(out_dir.join("assembly_graph.gfa")).unwrap();
    assert!(gfa_txt.starts_with("H\tVN:Z:1.0\n"));
    assert!(gfa_txt.contains("L\tctg1\t+\tctg1\t+\t0M"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_circular_100kb_with_3kb_repeat_ont_4pct() {
    let mut rng = Rng::new(2002);
    let mut genome = random_dna(100_000, &mut rng);
    let repeat = random_dna(3_000, &mut rng);
    genome[12_000..15_000].copy_from_slice(&repeat);
    genome[60_000..63_000].copy_from_slice(&repeat);

    // 4% ONT error: 2.0% homopolymer indels + 1.4% subs + 0.6% non-HP indels.
    let reads = simulate_circular_reads(&genome, 35.0, 12_000, 0.020, 0.014, 0.006, &mut rng);
    let dir = temp_test_dir("circ_ont");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &reads);

    let cfg = AsmConfig {
        input_path: reads_fa,
        out_dir: out_dir.clone(),
        min_l: 13,
        density: 0.005,
        k_list: vec![8, 15, 25],
        min_abund: 2,
        min_contig: 2000,
        threads: 2,
        enable_healing: true,
    };

    let rep = assemble(&cfg).unwrap();
    assert!(
        rep.pass1.healed_insertions > 0,
        "expected minimizer drop-healing to heal 4% ONT reads"
    );
    assert_eq!(
        rep.pass3.contigs.len(),
        1,
        "expected 1 circular contig at 4% ONT error, got {} (lens={:?})",
        rep.pass3.contigs.len(),
        rep.pass3.contigs.iter().map(|c| (c.seq.len(), c.is_circular)).collect::<Vec<_>>()
    );
    let ctg = &rep.pass3.contigs[0];
    assert!(ctg.is_circular, "expected circular=yes");
    assert!(
        ctg.seq.len() >= 98_000 && ctg.seq.len() <= 102_000,
        "expected ~100 kb circular contig, got {} bp",
        ctg.seq.len()
    );
    let gf = kmer_genome_fraction(&genome, &[ctg.seq.clone()], 21);
    assert!(gf >= 0.95, "expected >=95% 21-mer recovery after consensus on 4% ONT, got {:.4}", gf);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multi_species_metagenome_20x_and_5x() {
    let mut rng = Rng::new(3003);
    let g_high = random_dna(100_000, &mut rng);
    let g_low = random_dna(80_000, &mut rng);

    let mut reads = simulate_circular_reads(&g_high, 20.0, 10_000, 0.003, 0.0015, 0.0005, &mut rng);
    let reads_low = simulate_circular_reads(&g_low, 5.0, 10_000, 0.003, 0.0015, 0.0005, &mut rng);

    // Measure theoretical >=2x 21-mer coverage of the 5x genome in the simulated reads.
    let mut kcnt: HashMap<Vec<u8>, u32> = HashMap::new();
    for r in &reads_low {
        let rc = revcomp(r);
        for w in r.windows(21) {
            *kcnt.entry(w.to_vec()).or_insert(0) += 1;
        }
        for w in rc.windows(21) {
            *kcnt.entry(w.to_vec()).or_insert(0) += 1;
        }
    }
    let (mut tot2, mut hit2) = (0usize, 0usize);
    for w in g_low.windows(21).step_by(5) {
        tot2 += 1;
        if kcnt.get(w).copied().unwrap_or(0) >= 2 {
            hit2 += 1;
        }
    }
    let cov2 = hit2 as f64 / tot2 as f64;
    reads.extend(reads_low);

    let dir = temp_test_dir("meta_20x_5x");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &reads);

    let cfg = AsmConfig {
        input_path: reads_fa,
        out_dir,
        min_l: 13,
        density: 0.005,
        k_list: vec![8, 15, 25],
        min_abund: 2,
        min_contig: 2000,
        threads: 2,
        enable_healing: true,
    };

    let rep = assemble(&cfg).unwrap();
    let c_seqs: Vec<Vec<u8>> = rep.pass3.contigs.iter().map(|c| c.seq.clone()).collect();
    let gf_high = kmer_genome_fraction(&g_high, &c_seqs, 21);
    let gf_low = kmer_genome_fraction(&g_low, &c_seqs, 21);

    assert!(gf_high >= 0.98, "20x genome recovery too low: {:.4}", gf_high);
    assert!(
        gf_low >= 0.85 && gf_low >= 0.92 * cov2,
        "5x genome was lost: recovery={:.4} (theoretical >=2x={:.4})",
        gf_low,
        cov2
    );
    assert!(
        rep.pass3.circular_contigs >= 1,
        "expected at least the 20x genome to assemble circularly"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bubble_popping_snp_and_indel() {
    let mut rng = Rng::new(4004);
    let major = random_dna(80_000, &mut rng);
    let mut minor = major.clone();
    // Introduce 12 spaced SNPs and 4 small indels along the minor haplotype.
    for k in 0..12 {
        let p = 3_000 + k * 6_000;
        minor[p] = match minor[p] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
    }
    for k in (0..4).rev() {
        let p = 5_000 + k * 15_000;
        minor.splice(p..p + 5, std::iter::empty());
    }

    let mut reads = simulate_circular_reads(&major, 24.0, 10_000, 0.002, 0.001, 0.0005, &mut rng);
    let minor_reads = simulate_circular_reads(&minor, 6.0, 10_000, 0.002, 0.001, 0.0005, &mut rng);
    reads.extend(minor_reads);

    let dir = temp_test_dir("bubble_pop");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &reads);

    let cfg = AsmConfig {
        input_path: reads_fa,
        out_dir,
        min_l: 13,
        density: 0.005,
        k_list: vec![8, 15, 25],
        min_abund: 2,
        min_contig: 2000,
        threads: 2,
        enable_healing: true,
    };

    let rep = assemble(&cfg).unwrap();
    let total_bubbles: usize = rep.pass2.pass_stats.iter().map(|s| s.bubbles_popped).sum();
    assert_eq!(
        rep.pass3.contigs.len(),
        1,
        "expected bubble popping to yield 1 single circular contig, got {} (bubbles_popped={})",
        rep.pass3.contigs.len(),
        total_bubbles
    );
    assert!(rep.pass3.contigs[0].is_circular);
    let gf_major = kmer_genome_fraction(&major, &[rep.pass3.contigs[0].seq.clone()], 21);
    assert!(gf_major >= 0.99, "expected major haplotype recovery >=99%, got {:.4}", gf_major);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_valid_gfa_v1_format_and_overlaps() {
    let mut rng = Rng::new(5005);
    // Embed an 8 kb exact repeat with 6 kb reads so k'=8,15 leaves real branching GFA links.
    let mut genome = random_dna(90_000, &mut rng);
    let long_rep = random_dna(8_000, &mut rng);
    genome[10_000..18_000].copy_from_slice(&long_rep);
    genome[50_000..58_000].copy_from_slice(&long_rep);

    let reads = simulate_circular_reads(&genome, 25.0, 6_000, 0.002, 0.001, 0.0005, &mut rng);
    let dir = temp_test_dir("gfa_valid");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &reads);

    let cfg = AsmConfig {
        input_path: reads_fa,
        out_dir: out_dir.clone(),
        min_l: 13,
        density: 0.005,
        k_list: vec![8, 15],
        min_abund: 2,
        min_contig: 2000,
        threads: 2,
        enable_healing: true,
    };

    let rep = assemble(&cfg).unwrap();
    assert!(rep.pass3.contigs.len() >= 2, "expected unresolved 8 kb repeat to produce >=2 unitigs");
    assert!(rep.pass3.gfa_links >= 2, "expected branching GFA links around 8 kb repeat");

    let gfa = fs::read_to_string(out_dir.join("assembly_graph.gfa")).unwrap();
    let mut lines = gfa.lines();
    assert_eq!(lines.next(), Some("H\tVN:Z:1.0"));

    let mut segs: HashMap<String, Vec<u8>> = HashMap::new();
    let mut link_count = 0usize;
    let mut exact_nonzero_overlaps = 0usize;

    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        match fields[0] {
            "S" => {
                assert!(fields.len() >= 4, "invalid S line: {}", line);
                let name = fields[1].to_string();
                let seq = fields[2].as_bytes().to_vec();
                assert!(fields.iter().any(|f| *f == format!("LN:i:{}", seq.len())));
                segs.insert(name, seq);
            }
            "L" => {
                assert_eq!(fields.len(), 6, "invalid L line: {}", line);
                let s1 = segs.get(fields[1]).expect("unknown from segment");
                let s2 = segs.get(fields[3]).expect("unknown to segment");
                assert!(fields[2] == "+" || fields[2] == "-");
                assert!(fields[4] == "+" || fields[4] == "-");
                let cigar = fields[5];
                assert!(cigar.ends_with('M'), "invalid CIGAR: {}", cigar);
                let ovl: usize = cigar[..cigar.len() - 1].parse().expect("numeric overlap");
                if ovl > 0 {
                    let o1 = if fields[2] == "+" { s1.clone() } else { revcomp(s1) };
                    let o2 = if fields[4] == "+" { s2.clone() } else { revcomp(s2) };
                    assert_eq!(
                        &o1[o1.len() - ovl..],
                        &o2[..ovl],
                        "GFA overlap mismatch on link {}",
                        line
                    );
                    exact_nonzero_overlaps += 1;
                }
                link_count += 1;
            }
            other => panic!("unexpected GFA record type: {}", other),
        }
    }

    assert_eq!(segs.len(), rep.pass3.contigs.len());
    assert_eq!(link_count, rep.pass3.gfa_links);
    assert!(exact_nonzero_overlaps >= 2, "expected verified exact base-space overlaps in GFA");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_shared_minimizer_pair_across_genomes_no_foreign_chimerism() {
    use lr_asm_rs::mdbg::{FinalUnitig, Pass2Result};
    use lr_asm_rs::minimizer::ReadMin;
    use lr_asm_rs::reconstruct::run_pass3;

    // Two distinct genomes share the exact minimizer pair (o_a=2, o_b=4) with completely
    // different base spans between them:
    // - Genome A (unitig 0): minimizers [0, 2, 4, 6], only 2 reads
    // - Genome B (unitig 1): minimizers [8, 2, 4, 10], 20 reads (10x higher depth)
    // Context-aware slot attribution must keep Genome A's span pure even though Genome B
    // dominates global counts for (2, 4).
    let mut rng = Rng::new(7171);
    let m_len = 13usize;
    let m_a = b"ACGTACGTACGTA";
    let m_b = b"TGCATGCATGCAT";
    let m_l1 = b"GCTAGCTAGCTAG";
    let m_r1 = b"CGATCGATCGATC";
    let m_l2 = b"ATAGCATAGCATG";
    let m_r2 = b"CTAGACTAGACTA";

    let mut span_a = Vec::new();
    span_a.extend_from_slice(m_a);
    span_a.extend_from_slice(&vec![b'A'; 180]); // distinctive Genome A interior
    span_a.extend_from_slice(b"GCTACG");
    span_a.extend_from_slice(m_b);

    let mut span_b = Vec::new();
    span_b.extend_from_slice(m_a);
    span_b.extend_from_slice(&vec![b'C'; 240]); // distinctive Genome B interior
    span_b.extend_from_slice(b"TAGCTA");
    span_b.extend_from_slice(m_b);

    let pad_a_l = random_dna(120, &mut rng);
    let pad_a_r = random_dna(120, &mut rng);
    let pad_b_l = random_dna(120, &mut rng);
    let pad_b_r = random_dna(120, &mut rng);

    let mut seq_a = Vec::new();
    seq_a.extend_from_slice(m_l1);
    let a_pos_0 = 0u32;
    seq_a.extend_from_slice(&pad_a_l);
    let a_pos_1 = seq_a.len() as u32;
    seq_a.extend_from_slice(&span_a);
    let a_pos_2 = (seq_a.len() - m_len) as u32;
    seq_a.extend_from_slice(&pad_a_r);
    let a_pos_3 = seq_a.len() as u32;
    seq_a.extend_from_slice(m_r1);

    let mut seq_b = Vec::new();
    seq_b.extend_from_slice(m_l2);
    let b_pos_0 = 0u32;
    seq_b.extend_from_slice(&pad_b_l);
    let b_pos_1 = seq_b.len() as u32;
    seq_b.extend_from_slice(&span_b);
    let b_pos_2 = (seq_b.len() - m_len) as u32;
    seq_b.extend_from_slice(&pad_b_r);
    let b_pos_3 = seq_b.len() as u32;
    seq_b.extend_from_slice(m_r2);

    let mins_a = vec![
        ReadMin { oriented: 0, pos: a_pos_0, end: a_pos_0 + m_len as u32, synthetic: false },
        ReadMin { oriented: 2, pos: a_pos_1, end: a_pos_1 + m_len as u32, synthetic: false },
        ReadMin { oriented: 4, pos: a_pos_2, end: a_pos_2 + m_len as u32, synthetic: false },
        ReadMin { oriented: 6, pos: a_pos_3, end: a_pos_3 + m_len as u32, synthetic: false },
    ];
    let mins_b = vec![
        ReadMin { oriented: 8, pos: b_pos_0, end: b_pos_0 + m_len as u32, synthetic: false },
        ReadMin { oriented: 2, pos: b_pos_1, end: b_pos_1 + m_len as u32, synthetic: false },
        ReadMin { oriented: 4, pos: b_pos_2, end: b_pos_2 + m_len as u32, synthetic: false },
        ReadMin { oriented: 10, pos: b_pos_3, end: b_pos_3 + m_len as u32, synthetic: false },
    ];

    // Put 20 Genome B reads BEFORE 2 Genome A reads so global capping at 15 would completely
    // starve Genome A without context matching.
    let mut all_reads = Vec::new();
    let mut all_mins = Vec::new();
    for _ in 0..20 {
        all_reads.push(seq_b.clone());
        all_mins.push(mins_b.clone());
    }
    for _ in 0..2 {
        all_reads.push(seq_a.clone());
        all_mins.push(mins_a.clone());
    }

    let dir = temp_test_dir("shared_pair_ctx");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &all_reads);

    let pass2 = Pass2Result {
        unitigs: vec![
            FinalUnitig { seq: vec![0, 2, 4, 6], cov: 2.0, is_circular: false, num_edges: 3, k_origin: 8 },
            FinalUnitig { seq: vec![8, 2, 4, 10], cov: 20.0, is_circular: false, num_edges: 3, k_origin: 8 },
        ],
        links: Vec::new(),
        pass_stats: Vec::new(),
    };

    let p3 = run_pass3(&reads_fa, &out_dir, &all_mins, &[], &pass2, m_len, 100, 2).unwrap();
    assert_eq!(p3.fallback_edges, 0);
    assert_eq!(p3.contigs.len(), 2);

    let c_a = p3.contigs.iter().find(|c| c.orig_unitig_id == 0).unwrap();
    let c_b = p3.contigs.iter().find(|c| c.orig_unitig_id == 1).unwrap();
    assert!(
        c_a.seq.windows(span_a.len()).any(|w| w == span_a.as_slice()),
        "Genome A contig must contain Genome A's true edge sequence"
    );
    assert!(
        !c_a.seq.windows(100).any(|w| w == &[b'C'; 100][..]),
        "Genome A contig must not contain foreign Genome B sequence"
    );
    assert!(
        c_b.seq.windows(span_b.len()).any(|w| w == span_b.as_slice()),
        "Genome B contig must contain Genome B's true edge sequence"
    );
    assert!(
        !c_b.seq.windows(100).any(|w| w == &[b'A'; 100][..]),
        "Genome B contig must not contain foreign Genome A sequence"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_unobserved_edge_breaks_contig_instead_of_fabricating_sequence() {
    use lr_asm_rs::mdbg::{FinalUnitig, Pass2Result};
    use lr_asm_rs::minimizer::ReadMin;
    use lr_asm_rs::reconstruct::run_pass3;

    // Unitig has minimizers [0, 2, 4, 6]. Reads observe edges (0, 2) and (4, 6), but NO read
    // observes edge (2, 4). Pass 3 must break the contig into 2 pure pieces instead of gluing
    // them with 26 bp of decoded minimizers.
    let mut rng = Rng::new(8282);
    let m_len = 13usize;
    let left_read = random_dna(250, &mut rng);
    let right_read = random_dna(260, &mut rng);

    let left_mins = vec![
        ReadMin { oriented: 0, pos: 0, end: m_len as u32, synthetic: false },
        ReadMin { oriented: 2, pos: (left_read.len() - m_len) as u32, end: left_read.len() as u32, synthetic: false },
    ];
    let right_mins = vec![
        ReadMin { oriented: 4, pos: 0, end: m_len as u32, synthetic: false },
        ReadMin { oriented: 6, pos: (right_read.len() - m_len) as u32, end: right_read.len() as u32, synthetic: false },
    ];

    let dir = temp_test_dir("unobserved_break");
    let reads_fa = dir.join("reads.fa");
    let out_dir = dir.join("out");
    write_fasta(&reads_fa, &[left_read.clone(), right_read.clone()]);

    // Test both linear and circular unitigs missing edge (2, 4).
    let pass2_lin = Pass2Result {
        unitigs: vec![FinalUnitig {
            seq: vec![0, 2, 4, 6],
            cov: 5.0,
            is_circular: false,
            num_edges: 3,
            k_origin: 8,
        }],
        links: Vec::new(),
        pass_stats: Vec::new(),
    };
    let p3_lin = run_pass3(
        &reads_fa,
        &out_dir,
        &[left_mins.clone(), right_mins.clone()],
        &[],
        &pass2_lin,
        m_len,
        100,
        1,
    )
    .unwrap();
    assert_eq!(p3_lin.fallback_edges, 1);
    assert_eq!(p3_lin.contigs.len(), 2, "unobserved middle edge must break linear unitig into 2 contigs");
    assert!(!p3_lin.contigs[0].is_circular && !p3_lin.contigs[1].is_circular);

    // Circular unitig [0, 2, 4] where (0,2) and (4,0) are unobserved except (0,2) -> opens to linear.
    let pass2_circ = Pass2Result {
        unitigs: vec![FinalUnitig {
            seq: vec![0, 2, 4],
            cov: 5.0,
            is_circular: true,
            num_edges: 3,
            k_origin: 8,
        }],
        links: Vec::new(),
        pass_stats: Vec::new(),
    };
    let p3_circ = run_pass3(
        &reads_fa,
        &out_dir,
        &[left_mins, right_mins],
        &[],
        &pass2_circ,
        m_len,
        100,
        1,
    )
    .unwrap();
    assert_eq!(p3_circ.fallback_edges, 2);
    assert_eq!(p3_circ.contigs.len(), 1);
    assert!(
        !p3_circ.contigs[0].is_circular,
        "circular unitig with missing edge must not be marked circular"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_determinism_across_thread_counts() {
    let mut rng = Rng::new(9191);
    let genome = random_dna(40_000, &mut rng);
    let reads = simulate_circular_reads(&genome, 20.0, 8_000, 0.005, 0.002, 0.001, &mut rng);
    let dir = temp_test_dir("lr_det");
    let reads_fa = dir.join("reads.fa");
    write_fasta(&reads_fa, &reads);

    let mut cfg1 = AsmConfig {
        input_path: reads_fa.clone(),
        out_dir: dir.join("out1"),
        threads: 1,
        ..Default::default()
    };
    let rep1 = assemble(&cfg1).unwrap();
    cfg1.out_dir = dir.join("out4");
    cfg1.threads = 4;
    let rep4 = assemble(&cfg1).unwrap();

    assert_eq!(rep1.pass3.contigs.len(), rep4.pass3.contigs.len());
    for (a, b) in rep1.pass3.contigs.iter().zip(rep4.pass3.contigs.iter()) {
        assert_eq!(a.name, b.name);
        assert_eq!(a.seq, b.seq);
        assert_eq!(a.is_circular, b.is_circular);
    }
    let fa1 = fs::read_to_string(dir.join("out1/contigs.fasta")).unwrap();
    let fa4 = fs::read_to_string(dir.join("out4/contigs.fasta")).unwrap();
    assert_eq!(fa1, fa4);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_malformed_fastq_rejected() {
    use lr_asm_rs::seq::SeqReader;
    use std::process::Command;

    let dir = temp_test_dir("bad_fq");

    // 1. Quality length mismatch on second record (4 bp seq, 1 char qual).
    let mismatch_fq = dir.join("mismatch.fq");
    fs::write(&mismatch_fq, "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nI\n").unwrap();
    let mut reader = SeqReader::open(&mismatch_fq).unwrap();
    let mut buf = Vec::new();
    assert!(reader.next_seq(&mut buf).unwrap());
    assert_eq!(buf, b"ACGT");
    let err = reader.next_seq(&mut buf).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 2. Single record ending immediately after '+' separator line.
    let trunc_qual_fq = dir.join("trunc_qual.fq");
    fs::write(&trunc_qual_fq, "@r1\nACGT\n+\n").unwrap();
    let mut reader = SeqReader::open(&trunc_qual_fq).unwrap();
    let err = reader.next_seq(&mut buf).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

    // 3. Single record truncated right after header line.
    let trunc_seq_fq = dir.join("trunc_seq.fq");
    fs::write(&trunc_seq_fq, "@r1\n").unwrap();
    let mut reader = SeqReader::open(&trunc_seq_fq).unwrap();
    let err = reader.next_seq(&mut buf).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

    // 4. Invalid separator line not starting with '+'.
    let bad_sep_fq = dir.join("bad_sep.fq");
    fs::write(&bad_sep_fq, "@r1\nACGT\n?\nIIII\n").unwrap();
    let mut reader = SeqReader::open(&bad_sep_fq).unwrap();
    let err = reader.next_seq(&mut buf).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 5. Invalid second header not starting with '@'.
    let bad_hdr_fq = dir.join("bad_hdr.fq");
    fs::write(&bad_hdr_fq, "@r1\nACGT\n+\nIIII\nnot_a_header\nTGCA\n+\nIIII\n").unwrap();
    let mut reader = SeqReader::open(&bad_hdr_fq).unwrap();
    assert!(reader.next_seq(&mut buf).unwrap());
    let err = reader.next_seq(&mut buf).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 6. CLI rejects both quality mismatch and missing quality line.
    let bin = env!("CARGO_BIN_EXE_lr-asm-rs");
    for bad in [&mismatch_fq, &trunc_qual_fq] {
        let out_dir = dir.join("cli_out");
        let out = Command::new(bin)
            .args(["--in", bad.to_str().unwrap(), "-o", out_dir.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(!out.status.success(), "CLI must reject {}", bad.display());
    }

    let _ = fs::remove_dir_all(&dir);
}
