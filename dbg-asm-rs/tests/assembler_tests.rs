//! Comprehensive unit and integration tests for `dbg-asm-rs`.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;

use dbg_asm_rs::simplify::PruneConfig;
use dbg_asm_rs::count::count_solid_kmers;
use dbg_asm_rs::fastq::ReadStore;
use dbg_asm_rs::kmer::{revcomp_dna, Kmer, Kmer128, Kmer256, Kmer64};
use dbg_asm_rs::{assemble, AssembleConfig};

/// Deterministic xorshift64 PRNG for reproducible synthetic genomes and reads.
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

    fn gen_dna(&mut self, len: usize) -> Vec<u8> {
        const ACGT: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| ACGT[(self.next_u64() & 3) as usize]).collect()
    }
}

/// Generate paired-end FR reads tiled uniformly across a linear genome.
fn simulate_pe_linear(
    genome: &[u8],
    read_len: usize,
    insert_len: usize,
    step: usize,
    depth_mult: usize,
) -> ReadStore {
    let mut store = ReadStore::new();
    for _ in 0..depth_mult {
        let mut pos = 0usize;
        while pos + insert_len <= genome.len() {
            let r1 = &genome[pos..pos + read_len];
            let r2 = revcomp_dna(&genome[pos + insert_len - read_len..pos + insert_len]);
            store.push_pair(r1, &r2);
            pos += step;
        }
        // Guarantee coverage of the exact 3' end of the linear genome.
        if genome.len() >= insert_len {
            let pos_end = genome.len() - insert_len;
            let r1 = &genome[pos_end..pos_end + read_len];
            let r2 = revcomp_dna(&genome[genome.len() - read_len..]);
            store.push_pair(r1, &r2);
        }
    }
    store
}

/// Generate paired-end FR reads tiled across a circular genome (wrapping around origin).
fn simulate_pe_circular(
    genome: &[u8],
    read_len: usize,
    insert_len: usize,
    step: usize,
    depth_mult: usize,
) -> ReadStore {
    let n = genome.len();
    let mut doubled = Vec::with_capacity(2 * n);
    doubled.extend_from_slice(genome);
    doubled.extend_from_slice(genome);

    let mut store = ReadStore::new();
    for _ in 0..depth_mult {
        let mut pos = 0usize;
        while pos < n {
            let r1 = &doubled[pos..pos + read_len];
            let r2 = revcomp_dna(&doubled[pos + insert_len - read_len..pos + insert_len]);
            store.push_pair(r1, &r2);
            pos += step;
        }
    }
    store
}

/// Parse a GFA v1.0 file from disk and independently verify EVERY `L` line overlap.
fn verify_gfa_file_strict(path: &Path, expected_ov: usize) -> (usize, usize) {
    let text = fs::read_to_string(path).expect("read GFA file");
    let mut has_header = false;
    let mut segs: HashMap<String, Vec<u8>> = HashMap::new();
    let mut links = 0usize;

    for line in text.lines() {
        let cols: Vec<&str> = line.split('\t').collect();
        match cols[0] {
            "H" => {
                assert_eq!(cols[1], "VN:Z:1.0", "GFA header version must be 1.0");
                has_header = true;
            }
            "S" => {
                let name = cols[1].to_string();
                let seq = cols[2].as_bytes().to_vec();
                let ln_tag = format!("LN:i:{}", seq.len());
                assert!(cols.iter().any(|&c| c == ln_tag), "missing LN tag on {name}");
                assert!(cols.iter().any(|c| c.starts_with("KC:i:")), "missing KC tag on {name}");
                segs.insert(name, seq);
            }
            "L" => {
                let u_seq = segs.get(cols[1]).expect("source segment exists");
                let u_or = if cols[2] == "+" {
                    u_seq.clone()
                } else {
                    revcomp_dna(u_seq)
                };
                let v_seq = segs.get(cols[3]).expect("target segment exists");
                let v_or = if cols[4] == "+" {
                    v_seq.clone()
                } else {
                    revcomp_dna(v_seq)
                };
                let cigar = cols[5];
                assert!(cigar.ends_with('M'), "CIGAR must end with M: {cigar}");
                let ov: usize = cigar[..cigar.len() - 1].parse().expect("numeric overlap");
                assert_eq!(ov, expected_ov, "overlap must equal k-1");
                assert_eq!(
                    &u_or[u_or.len() - ov..],
                    &v_or[..ov],
                    "GFA link overlap mismatch on line: {line}"
                );
                links += 1;
            }
            _ => {}
        }
    }

    assert!(has_header, "GFA file missing H header");
    (segs.len(), links)
}

#[test]
fn test_kmer_bit_operations_all_widths() {
    let mut rng = Rng::new(42);
    for (k, label) in [(21usize, "u64"), (55, "u128"), (77, "u256"), (111, "u256-111")] {
        let seq = rng.gen_dna(k + 5);
        let rc = revcomp_dna(&seq);
        if k <= 31 {
            let km = Kmer64::from_slice(&seq[..k]).unwrap();
            assert_eq!(km.to_dna(k), seq[..k], "{label} roundtrip");
            assert_eq!(km.revcomp(k).to_dna(k), revcomp_dna(&seq[..k]), "{label} revcomp");
            let shifted = km.push_right(dbg_asm_rs::kmer::encode_base(seq[k]).unwrap(), k);
            assert_eq!(shifted.to_dna(k), seq[1..k + 1], "{label} push_right");
            let back = shifted.push_left(dbg_asm_rs::kmer::encode_base(seq[0]).unwrap(), k);
            assert_eq!(back, km, "{label} push_left");
        } else if k <= 63 {
            let km = Kmer128::from_slice(&seq[..k]).unwrap();
            assert_eq!(km.to_dna(k), seq[..k], "{label} roundtrip");
            assert_eq!(km.revcomp(k).to_dna(k), revcomp_dna(&seq[..k]), "{label} revcomp");
            let shifted = km.push_right(dbg_asm_rs::kmer::encode_base(seq[k]).unwrap(), k);
            assert_eq!(shifted.to_dna(k), seq[1..k + 1], "{label} push_right");
            let back = shifted.push_left(dbg_asm_rs::kmer::encode_base(seq[0]).unwrap(), k);
            assert_eq!(back, km, "{label} push_left");
        } else {
            let km = Kmer256::from_slice(&seq[..k]).unwrap();
            assert_eq!(km.to_dna(k), seq[..k], "{label} roundtrip");
            assert_eq!(km.revcomp(k).to_dna(k), revcomp_dna(&seq[..k]), "{label} revcomp");
            let shifted = km.push_right(dbg_asm_rs::kmer::encode_base(seq[k]).unwrap(), k);
            assert_eq!(shifted.to_dna(k), seq[1..k + 1], "{label} push_right");
            let back = shifted.push_left(dbg_asm_rs::kmer::encode_base(seq[0]).unwrap(), k);
            assert_eq!(back, km, "{label} push_left");
            let km_rc = Kmer256::from_slice(&rc[rc.len() - k..]).unwrap();
            assert_eq!(km_rc, km.revcomp(k), "{label} rc slice match");
        }
    }
}

#[test]
fn test_exact_linear_and_circular_assembly_single_and_multi_k() {
    let mut rng = Rng::new(101);
    let linear_genome = rng.gen_dna(3000);
    let linear_reads = simulate_pe_linear(&linear_genome, 120, 260, 10, 2);

    // Single-k linear exact assembly.
    let cfg_single = AssembleConfig {
        k_list: vec![31],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    let res = assemble(&linear_reads, &cfg_single).unwrap();
    assert_eq!(res.assembly_stats.n_contigs, 1);
    let ctg = &res.graph.unitigs[0].seq;
    assert!(
        ctg == &linear_genome || ctg == &revcomp_dna(&linear_genome),
        "linear genome must assemble to 1 exact contig"
    );

    // Multi-k circular exact assembly across u64, u128, and u256 k-mers.
    let circ_genome = rng.gen_dna(2500);
    let circ_reads = simulate_pe_circular(&circ_genome, 120, 250, 10, 2);
    let tmp_dir = std::env::temp_dir().join("dbg_asm_test_circ_gfa");
    let _ = fs::remove_dir_all(&tmp_dir);

    let cfg_multi = AssembleConfig {
        k_list: vec![21, 33, 55, 77],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        keep_all_k_gfa: Some(tmp_dir.clone()),
        ..AssembleConfig::default()
    };
    let res_c = assemble(&circ_reads, &cfg_multi).unwrap();
    assert_eq!(res_c.assembly_stats.n_contigs, 1);
    assert_eq!(res_c.gfa_overlaps_verified, 1, "circular genome has 1 self-link");

    // Verify all intermediate k GFA files exist and have exact (k-1) overlaps.
    for &k in &[21usize, 33, 55, 77] {
        let p = tmp_dir.join(format!("assembly_graph_k{k}.gfa"));
        let (segs, links) = verify_gfa_file_strict(&p, k - 1);
        assert_eq!(segs, 1, "circular genome at k={k} has 1 segment");
        assert_eq!(links, 1, "circular genome at k={k} has 1 circular self-link");
    }

    // Circular contig has length N + (k - 1) with exact (k - 1) wrap overlap;
    // trimming (k - 1) recovers an exact cyclic rotation of `circ_genome` (or RC).
    let k_final = 77usize;
    let ctg_c = &res_c.graph.unitigs[0].seq;
    assert_eq!(ctg_c.len(), circ_genome.len() + k_final - 1);
    let trimmed = &ctg_c[..circ_genome.len()];
    let mut doubled_fwd = circ_genome.clone();
    doubled_fwd.extend_from_slice(&circ_genome);
    let rc_g = revcomp_dna(&circ_genome);
    let mut doubled_rc = rc_g.clone();
    doubled_rc.extend_from_slice(&rc_g);
    let found = doubled_fwd.windows(trimmed.len()).any(|w| w == trimmed)
        || doubled_rc.windows(trimmed.len()).any(|w| w == trimmed);
    assert!(found, "circular contig must be an exact cyclic rotation of reference");
    let _ = fs::remove_dir_all(&tmp_dir);
}

#[test]
fn test_multi_k_resolves_45bp_repeat() {
    let mut rng = Rng::new(202);
    let part_a = rng.gen_dna(1200);
    let repeat_45 = rng.gen_dna(45);
    let part_b = rng.gen_dna(1200);
    let part_c = rng.gen_dna(1200);

    let mut genome = Vec::new();
    genome.extend_from_slice(&part_a);
    genome.extend_from_slice(&repeat_45);
    genome.extend_from_slice(&part_b);
    genome.extend_from_slice(&repeat_45);
    genome.extend_from_slice(&part_c);

    let reads = simulate_pe_linear(&genome, 120, 260, 8, 2);

    // At k=21 alone, the 45-bp repeat breaks the assembly into multiple unitigs (>= 4).
    let cfg_k21 = AssembleConfig {
        k_list: vec![21],
        min_count: 2,
        min_contig: 1,
        threads: 2,
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    let res21 = assemble(&reads, &cfg_k21).unwrap();
    assert!(
        res21.graph.alive_count() >= 4,
        "45-bp repeat must break graph at k=21 (got {} unitigs)",
        res21.graph.alive_count()
    );

    // Multi-k (21, 33, 55) cleanly resolves the 45-bp repeat into 1 exact contig!
    let cfg_multi = AssembleConfig {
        k_list: vec![21, 33, 55],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    let res55 = assemble(&reads, &cfg_multi).unwrap();
    assert_eq!(res55.assembly_stats.n_contigs, 1, "k=55 must resolve 45-bp repeat to 1 contig");
    let ctg = &res55.graph.unitigs[0].seq;
    assert!(
        ctg == &genome || ctg == &revcomp_dna(&genome),
        "resolved contig must match exact genome"
    );
}

#[test]
fn test_snp_bubble_popping_and_tip_clipping() {
    let mut rng = Rng::new(303);
    let genome = rng.gen_dna(2500);
    // High-coverage true reads (~20x).
    let mut reads = simulate_pe_linear(&genome, 120, 260, 10, 2);

    // Inject a low-coverage SNP bubble (3x coverage) in the middle of the genome.
    let mut snp_genome = genome.clone();
    let snp_pos = 1250;
    snp_genome[snp_pos] = match snp_genome[snp_pos] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    for _ in 0..3 {
        let start = snp_pos - 60;
        reads.push_read(&snp_genome[start..start + 120]);
    }

    // Inject a dead-end error tip (3 copies, length < 2*k, branching off pos 600).
    let mut tip_seq = genome[550..600].to_vec();
    tip_seq.extend_from_slice(&rng.gen_dna(15));
    for _ in 0..3 {
        reads.push_read(&tip_seq);
    }

    let cfg = AssembleConfig {
        k_list: vec![31],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        // Cutoffs above the variant's share of the depth, so that popping is what gets tested.
        prune: PruneConfig { weak_link_ratio: 0.1, low_local_ratio: 0.2, bubble_ratio: 0.1 },
        ..AssembleConfig::default()
    };
    let res = assemble(&reads, &cfg).unwrap();
    let kr = &res.k_reports[0];
    assert!(kr.simplify_stats.tips_clipped >= 1, "error tip must be clipped");
    assert!(kr.simplify_stats.bubbles_popped >= 1, "SNP bubble must be popped");
    assert_eq!(res.assembly_stats.n_contigs, 1, "cleaned graph must compact to 1 contig");
    let ctg = &res.graph.unitigs[0].seq;
    assert!(
        ctg == &genome || ctg == &revcomp_dna(&genome),
        "higher-coverage reference allele must be retained"
    );
}

#[test]
fn test_paired_end_resolution_across_120bp_repeat_and_gap_scaffolding() {
    let mut rng = Rng::new(404);
    let left = rng.gen_dna(1500);
    let repeat_120 = rng.gen_dna(120);
    let mid = rng.gen_dna(1400);
    let right = rng.gen_dna(1500);

    let mut genome = Vec::new();
    genome.extend_from_slice(&left);
    genome.extend_from_slice(&repeat_120);
    genome.extend_from_slice(&mid);
    genome.extend_from_slice(&repeat_120);
    genome.extend_from_slice(&right);

    let reads = simulate_pe_linear(&genome, 120, 380, 12, 2);

    // Without scaffolding at k=55, the 120-bp repeat breaks the graph into 4 unitigs.
    let cfg_no_scaf = AssembleConfig {
        k_list: vec![21, 55],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    let res_unscaf = assemble(&reads, &cfg_no_scaf).unwrap();
    assert!(
        res_unscaf.graph.alive_count() >= 4,
        "120-bp repeat must remain unresolved without PE scaffolding"
    );

    // Verify the GFA emitted at k=55 has valid (k-1)=54M links for EVERY L line.
    let gfa_path = std::env::temp_dir().join("dbg_asm_test_120bp_repeat.gfa");
    res_unscaf.graph.write_gfa(&gfa_path).unwrap();
    let (segs, links) = verify_gfa_file_strict(&gfa_path, 54);
    assert!(segs >= 4 && links >= 4);
    let _ = fs::remove_file(&gfa_path);

    // With paired-end repeat resolution & scaffolding, the 120-bp repeat resolves to 1 exact contig!
    let cfg_scaf = AssembleConfig {
        k_list: vec![21, 55],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: true,
        min_pe_links: 3,
        ..AssembleConfig::default()
    };
    let res_scaf = assemble(&reads, &cfg_scaf).unwrap();
    assert!(
        res_scaf.scaffold_stats.repeats_resolved >= 1,
        "120-bp repeat unitig must be resolved by paired-end reads"
    );
    assert_eq!(
        res_scaf.assembly_stats.n_contigs, 1,
        "paired-end resolution must collapse genome to 1 exact contig"
    );
    let ctg = &res_scaf.graph.unitigs[0].seq;
    assert!(
        ctg == &genome || ctg == &revcomp_dna(&genome),
        "resolved contig across 120-bp repeat must match reference exactly"
    );

    // Also test dead-end scaffolding across a true 40-bp zero-coverage gap!
    let gap_genome = rng.gen_dna(3000);
    let mut gap_reads = ReadStore::new();
    let gap_start = 1480;
    let gap_end = 1520;
    let read_len = 120;
    let insert_len = 400;
    for _ in 0..2 {
        let mut pos = 0usize;
        while pos + insert_len <= gap_genome.len() {
            let r1_end = pos + read_len;
            let r2_start = pos + insert_len - read_len;
            let r2_end = pos + insert_len;
            // Drop any pair where either mate overlaps the [gap_start, gap_end) dropout region.
            let r1_hits_gap = pos < gap_end && r1_end > gap_start;
            let r2_hits_gap = r2_start < gap_end && r2_end > gap_start;
            if !r1_hits_gap && !r2_hits_gap {
                let r1 = &gap_genome[pos..r1_end];
                let r2 = revcomp_dna(&gap_genome[r2_start..r2_end]);
                gap_reads.push_pair(r1, &r2);
            }
            pos += 10;
        }
    }

    let res_gap = assemble(&gap_reads, &cfg_scaf).unwrap();
    assert!(
        res_gap.scaffold_stats.scaffolds_joined >= 1,
        "mate pairs spanning zero-coverage gap must scaffold the two contigs"
    );
    assert_eq!(res_gap.assembly_stats.n_contigs, 1);
    assert!(
        res_gap.assembly_stats.n_bases >= 10,
        "scaffolded gap must contain N spacer"
    );
}

#[test]
fn test_interleaved_fastq_and_bloom_exactness() {
    let mut rng = Rng::new(505);
    // Build a >1 Mbp read store to exercise the 2-pass blocked Bloom prefilter path.
    let genome = rng.gen_dna(10_000);
    let mut store = ReadStore::new();
    for _ in 0..10 {
        let mut pos = 0usize;
        while pos + 300 <= genome.len() {
            let r1 = &genome[pos..pos + 150];
            let r2 = revcomp_dna(&genome[pos + 150..pos + 300]);
            store.push_pair(r1, &r2);
            pos += 25;
        }
    }
    // Add singleton error reads (should all be filtered out cleanly by 2-pass Bloom).
    for _ in 0..200 {
        let err_read = rng.gen_dna(150);
        store.push_read(&err_read);
    }
    assert!(store.total_bases() >= 1_000_000);

    let (table_bloom, stats_bloom) = count_solid_kmers::<Kmer64>(&store, &[], None, 31, 2, 2);
    assert!(stats_bloom.used_bloom_prefilter);
    // Exact k-mer count for 10,000 bp genome at k=31 is 10000 - 31 + 1 = 9970.
    assert_eq!(table_bloom.len(), 10_000 - 31 + 1);

    // Test interleaved FASTQ parsing round-trip.
    let fq_path = std::env::temp_dir().join("dbg_asm_test_interleaved.fq");
    {
        let mut f = File::create(&fq_path).unwrap();
        for p in 0..20 {
            let (r1, r2) = store.pair_seqs(p);
            let q1 = vec![b'I'; r1.len()];
            let q2 = vec![b'I'; r2.len()];
            writeln!(f, "@read{p}/1").unwrap();
            f.write_all(r1).unwrap();
            writeln!(f, "\n+").unwrap();
            f.write_all(&q1).unwrap();
            writeln!(f, "\n@read{p}/2").unwrap();
            f.write_all(r2).unwrap();
            writeln!(f, "\n+").unwrap();
            f.write_all(&q2).unwrap();
            writeln!(f).unwrap();
        }
    }
    let loaded = ReadStore::load_interleaved(&fq_path, None).unwrap();
    assert_eq!(loaded.n_pairs, 20);
    assert_eq!(loaded.num_reads(), 40);
    let _ = fs::remove_file(&fq_path);
}

#[test]
fn test_indel_bubble_popping() {
    let mut rng = Rng::new(606);
    let genome = rng.gen_dna(2200);
    let mut reads = simulate_pe_linear(&genome, 120, 260, 10, 2);

    // Inject a 2-bp deletion bubble at 3x coverage.
    let mut del_genome = Vec::with_capacity(genome.len() - 2);
    del_genome.extend_from_slice(&genome[..1100]);
    del_genome.extend_from_slice(&genome[1102..]);
    for _ in 0..3 {
        reads.push_read(&del_genome[1040..1160]);
    }

    let cfg = AssembleConfig {
        k_list: vec![31],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        // Cutoffs above the variant's share of the depth, so that popping is what gets tested.
        prune: PruneConfig { weak_link_ratio: 0.1, low_local_ratio: 0.2, bubble_ratio: 0.1 },
        ..AssembleConfig::default()
    };
    let res = assemble(&reads, &cfg).unwrap();
    assert!(res.k_reports[0].simplify_stats.bubbles_popped >= 1);
    assert_eq!(res.assembly_stats.n_contigs, 1);
    let ctg = &res.graph.unitigs[0].seq;
    assert!(ctg == &genome || ctg == &revcomp_dna(&genome));
}

#[test]
fn test_low_coverage_multi_k_carry_forward() {
    let mut rng = Rng::new(707);
    let genome = rng.gen_dna(2000);
    // Tile 100-bp reads every 28 bp at 2x depth except one region where reads overlap by 30 bp
    // (solid at k=21, but coverage drops to 1x at k=55!).
    let mut reads = ReadStore::new();
    for _ in 0..2 {
        let mut pos = 0usize;
        while pos + 100 <= genome.len() {
            // Skip one overlapping read at pos=980 so the 30-bp overlap [1000..1030) has
            // solid k=21 support (count>=2) but zero count>=2 k=55 bridge from raw reads alone.
            if pos >= 940 && pos <= 985 {
                pos += 25;
                continue;
            }
            reads.push_read(&genome[pos..pos + 100]);
            pos += 25;
        }
    }
    // Add 2 reads spanning across the gap with 35-bp overlap around pos 990..1025.
    for _ in 0..2 {
        reads.push_read(&genome[925..1025]);
        reads.push_read(&genome[990..1090]);
    }

    // At k=55 alone, the 35-bp overlap (< 55 bp) cannot bridge!
    let res55_only = assemble(
        &reads,
        &AssembleConfig {
            k_list: vec![55],
            min_count: 2,
            min_contig: 100,
            threads: 2,
            enable_scaffold: false,
            ..AssembleConfig::default()
        },
    )
    .unwrap();
    assert!(
        res55_only.assembly_stats.n_contigs >= 2,
        "k=55 alone must break at the 35-bp overlap bottleneck"
    );

    // Multi-k (21, 55) carries forward the k=21 unitig across the bottleneck into k=55!
    let res_multi = assemble(
        &reads,
        &AssembleConfig {
            k_list: vec![21, 55],
            min_count: 2,
            min_contig: 100,
            threads: 2,
            enable_scaffold: false,
            ..AssembleConfig::default()
        },
    )
    .unwrap();
    assert_eq!(
        res_multi.assembly_stats.n_contigs, 1,
        "multi-k carry-forward must rescue low-k-overlap bridge into 1 contig"
    );
}

#[test]
fn test_inverted_120bp_repeat_resolution() {
    let mut rng = Rng::new(808);
    let a = rng.gen_dna(1400);
    let r = rng.gen_dna(120);
    let r_rc = revcomp_dna(&r);
    let b = rng.gen_dna(1300);
    let c = rng.gen_dna(1400);

    let mut genome = Vec::new();
    genome.extend_from_slice(&a);
    genome.extend_from_slice(&r);
    genome.extend_from_slice(&b);
    genome.extend_from_slice(&r_rc);
    genome.extend_from_slice(&c);

    let reads = simulate_pe_linear(&genome, 120, 380, 12, 2);
    let cfg = AssembleConfig {
        k_list: vec![21, 55],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: true,
        min_pe_links: 3,
        ..AssembleConfig::default()
    };
    let res = assemble(&reads, &cfg).unwrap();
    assert!(res.scaffold_stats.repeats_resolved >= 1);
    assert_eq!(res.assembly_stats.n_contigs, 1);
    let ctg = &res.graph.unitigs[0].seq;
    assert!(
        ctg == &genome || ctg == &revcomp_dna(&genome),
        "inverted 120-bp repeat must resolve to exact genome"
    );
}

#[test]
fn test_chimeric_link_pruning() {
    let mut rng = Rng::new(909);
    let g1 = rng.gen_dna(1600);
    let g2 = rng.gen_dna(1600);
    // High coverage (~24x) for both true genomes.
    let mut reads = simulate_pe_linear(&g1, 120, 260, 10, 2);
    let r2 = simulate_pe_linear(&g2, 120, 260, 10, 2);
    for p in 0..r2.n_pairs {
        let (s1, s2) = r2.pair_seqs(p);
        reads.push_pair(s1, s2);
    }

    // Inject a 2x chimeric read joining middle of g1 to middle of g2.
    let mut chim = Vec::new();
    chim.extend_from_slice(&g1[750..810]);
    chim.extend_from_slice(&g2[750..810]);
    reads.push_read(&chim);
    reads.push_read(&chim);

    let cfg = AssembleConfig {
        k_list: vec![31],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        // Leave the bridge for the link-pruning step to handle.
        prune: PruneConfig { weak_link_ratio: 0.1, low_local_ratio: 0.0, bubble_ratio: 1.0 },
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    let res = assemble(&reads, &cfg).unwrap();
    assert!(
        res.k_reports[0].simplify_stats.chimeric_links_pruned >= 1,
        "2x chimeric bridge between 24x genomes must be pruned"
    );
    assert_eq!(res.assembly_stats.n_contigs, 2, "both true genomes must stay intact and separate");
}

#[test]
fn test_recurrent_chimera_between_deep_genomes_is_cut() {
    let mut rng = Rng::new(4242);
    let g1 = rng.gen_dna(3000);
    let g2 = rng.gen_dna(3000);
    let mut reads = simulate_pe_linear(&g1, 120, 260, 2, 2);
    let r2 = simulate_pe_linear(&g2, 120, 260, 2, 2);
    for p in 0..r2.n_pairs {
        let (a, b) = r2.pair_seqs(p);
        reads.push_pair(a, b);
    }
    // A bridge seen 6 times is well above any fixed low-count cutoff, yet ~5% of local depth.
    let chim = [&g1[1440..1500], &g2[1500..1560]].concat();
    for _ in 0..6 {
        reads.push_read(&chim);
    }
    let contigs = |prune| {
        let cfg = AssembleConfig {
            k_list: vec![31],
            min_contig: 1000,
            enable_scaffold: false,
            prune,
            ..AssembleConfig::default()
        };
        assemble(&reads, &cfg).unwrap().assembly_stats
    };
    let on = contigs(AssembleConfig::default().prune);
    assert_eq!(on.n_contigs, 2);
    assert!(on.total_bp > 5800, "both genomes must be whole, got {} bp", on.total_bp);
    let off = contigs(PruneConfig { weak_link_ratio: 0.0, low_local_ratio: 0.0, bubble_ratio: 1.0 });
    assert_eq!(off.n_contigs, 4, "without depth-relative pruning the bridge splits both genomes");
}

#[test]
fn test_low_depth_genome_survives_next_to_deep_one() {
    let mut rng = Rng::new(777);
    let deep = rng.gen_dna(3000);
    let rare = rng.gen_dna(3000);
    let mut reads = simulate_pe_linear(&deep, 120, 260, 2, 2);
    let r2 = simulate_pe_linear(&rare, 120, 260, 40, 2);
    for p in 0..r2.n_pairs {
        let (a, b) = r2.pair_seqs(p);
        reads.push_pair(a, b);
    }
    let cfg = AssembleConfig {
        k_list: vec![31],
        min_contig: 1000,
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    assert_eq!(assemble(&reads, &cfg).unwrap().assembly_stats.n_contigs, 2);
}

#[test]
fn test_circular_fasta_trimmed_with_flag_isolated_errors_pruned_and_small_gap() {
    let mut rng = Rng::new(1111);
    let circ_genome = rng.gen_dna(2500);
    let mut reads = simulate_pe_circular(&circ_genome, 120, 250, 10, 2);

    // Inject isolated 2x short error fragments (< 2*k) that have no graph links to the genome.
    for _ in 0..5 {
        let err = rng.gen_dna(90);
        reads.push_read(&err);
        reads.push_read(&err);
    }

    let cfg = AssembleConfig {
        k_list: vec![21, 55],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: false,
        ..AssembleConfig::default()
    };
    let res = assemble(&reads, &cfg).unwrap();

    // Isolated short 2x error unitigs must be pruned from the final GFA graph.
    assert_eq!(res.graph.alive_count(), 1, "isolated low-coverage error fragments must be removed");
    assert!(res.graph.is_circular_unitig(0));

    // FASTA output must trim the redundant (k-1)-mer wrap overlap and include circular=yes.
    let fa_path = std::env::temp_dir().join(format!("dbg_asm_circ_trim_{}.fa", std::process::id()));
    let fa_stats = res.graph.write_fasta(&fa_path, 100).unwrap();
    let fa_txt = fs::read_to_string(&fa_path).unwrap();
    let _ = fs::remove_file(&fa_path);

    let mut lines = fa_txt.lines();
    let hdr = lines.next().unwrap();
    assert!(hdr.contains("circular=yes"), "expected circular=yes in header, got: {hdr}");
    assert!(
        hdr.contains(&format!("length={}", circ_genome.len())),
        "expected exact untangled length={} in header, got: {hdr}",
        circ_genome.len()
    );
    let seq: Vec<u8> = lines.flat_map(|l| l.as_bytes().iter().copied()).collect();
    assert_eq!(seq.len(), circ_genome.len(), "FASTA must not duplicate the (k-1)-mer overlap");
    assert_eq!(fa_stats.total_bp, circ_genome.len());

    // Determinism across thread counts (1 vs 4).
    let cfg_t1 = AssembleConfig { threads: 1, ..cfg.clone() };
    let cfg_t4 = AssembleConfig { threads: 4, ..cfg };
    let r1 = assemble(&reads, &cfg_t1).unwrap();
    let r4 = assemble(&reads, &cfg_t4).unwrap();
    assert_eq!(r1.graph.unitigs.len(), r4.graph.unitigs.len());
    assert_eq!(r1.graph.unitigs[0].seq, r4.graph.unitigs[0].seq);

    // Small 2-bp zero-coverage gap must not be inflated to 10 Ns during scaffolding.
    let gap_genome = rng.gen_dna(3000);
    let mut gap_reads = ReadStore::new();
    let gap_start = 1500;
    let gap_end = 1502;
    let read_len = 120;
    let insert_len = 400;
    for _ in 0..3 {
        let mut pos = 0usize;
        while pos + insert_len <= gap_genome.len() {
            let r1_end = pos + read_len;
            let r2_start = pos + insert_len - read_len;
            let r2_end = pos + insert_len;
            let r1_hits = pos < gap_end && r1_end > gap_start;
            let r2_hits = r2_start < gap_end && r2_end > gap_start;
            if !r1_hits && !r2_hits {
                gap_reads.push_pair(&gap_genome[pos..r1_end], &revcomp_dna(&gap_genome[r2_start..r2_end]));
            }
            pos += 2;
        }
    }
    let cfg_gap = AssembleConfig {
        k_list: vec![21, 55],
        min_count: 2,
        min_contig: 100,
        threads: 2,
        enable_scaffold: true,
        min_pe_links: 3,
        ..AssembleConfig::default()
    };
    let res_small_gap = assemble(&gap_reads, &cfg_gap).unwrap();
    assert_eq!(res_small_gap.assembly_stats.n_contigs, 1);
    assert!(
        res_small_gap.assembly_stats.n_bases >= 1 && res_small_gap.assembly_stats.n_bases < 10,
        "2-bp gap must not be inflated to >=10 Ns (got {} Ns)",
        res_small_gap.assembly_stats.n_bases
    );
}

#[test]
fn test_malformed_fastq_rejected() {
    use std::process::Command;

    let base = std::env::temp_dir().join(format!("dbg_asm_bad_fq_{}", std::process::id()));
    let _ = fs::create_dir_all(&base);

    // 1. Quality length mismatch on second record (4 bp seq, 1 char qual).
    let mismatch_fq = base.join("mismatch.fq");
    fs::write(
        &mismatch_fq,
        "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nI\n",
    )
    .unwrap();
    let err = ReadStore::load_interleaved(&mismatch_fq, None).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 2. Truncated record ending immediately after '+' separator.
    let trunc_fq = base.join("trunc.fq");
    fs::write(&trunc_fq, "@r1\nACGT\n+\n").unwrap();
    let err = ReadStore::load_interleaved(&trunc_fq, None).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

    // 3. Invalid separator line (not starting with '+').
    let bad_sep_fq = base.join("bad_sep.fq");
    fs::write(&bad_sep_fq, "@r1\nACGT\n-\nIIII\n@r2\nTGCA\n+\nIIII\n").unwrap();
    let err = ReadStore::load_interleaved(&bad_sep_fq, None).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 4. Valid 2-record control succeeds.
    let ok_fq = base.join("ok.fq");
    fs::write(&ok_fq, "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n").unwrap();
    let store = ReadStore::load_interleaved(&ok_fq, None).unwrap();
    assert_eq!(store.num_reads(), 2);

    // 5. CLI rejects mismatched FASTQ with nonzero exit code.
    let bin = env!("CARGO_BIN_EXE_dbg-asm-rs");
    let out = Command::new(bin)
        .args(["--interleaved", mismatch_fq.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!out.status.success());

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn test_single_read_junctions_hold_low_depth_genomes_together() {
    use dbg_asm_rs::Junctions;
    let mut rng = Rng::new(31337);
    // A 70-bp repeat every 1.5 kb, so only k > 70 can join the pieces. At ~8x of 150-bp reads the
    // mean k-mer depth at k=99 is below 3, so many of the joining k-mers are seen once.
    let repeat = rng.gen_dna(70);
    let mut genome = Vec::new();
    for _ in 0..40 {
        genome.extend(rng.gen_dna(1500));
        genome.extend_from_slice(&repeat);
    }
    let mut reads = ReadStore::new();
    for _ in 0..3300 {
        let r = rng.gen_dna(8).iter().fold(0usize, |a, &b| a * 4 + (b as usize >> 1 & 3));
        let s = r * 7919 % (genome.len() - 150);
        reads.push_read(&genome[s..s + 150]);
    }
    let run = |junctions| {
        let cfg = AssembleConfig {
            k_list: vec![21, 55, 99],
            min_contig: 500,
            enable_scaffold: false,
            junctions,
            ..AssembleConfig::default()
        };
        let res = assemble(&reads, &cfg).unwrap();
        let (fwd, rev) = (String::from_utf8(genome.clone()).unwrap(), String::from_utf8(revcomp_dna(&genome)).unwrap());
        for u in res.graph.unitigs.iter().filter(|u| u.alive) {
            let s = std::str::from_utf8(&u.seq).unwrap();
            assert!(fwd.contains(s) || rev.contains(s), "every unitig must be a true substring");
        }
        res.assembly_stats.n50
    };
    let (recount, rescue, graph) = (run(Junctions::Recount), run(Junctions::Rescue), run(Junctions::GraphOnly));
    eprintln!("n50 recount {recount} rescue {rescue} graph {graph}");
    assert!(rescue > recount && graph > recount);
}

#[test]
fn test_supported_variant_stays_in_graph_and_rare_one_is_popped() {
    let mut rng = Rng::new(2024);
    let major = rng.gen_dna(3000);
    let mut minor = major.clone();
    minor[1500] = if minor[1500] == b'A' { b'C' } else { b'A' };
    let alt = String::from_utf8(minor[1485..1516].to_vec()).unwrap();
    let alt_rc = String::from_utf8(revcomp_dna(&minor[1485..1516])).unwrap();
    let has_alt = |n_minor: usize| {
        let mut reads = simulate_pe_linear(&major, 120, 260, 3, 2);
        for i in 0..n_minor {
            reads.push_read(&minor[1400 + 4 * i..1520 + 4 * i]);
        }
        let cfg = AssembleConfig { k_list: vec![31], enable_scaffold: false, ..AssembleConfig::default() };
        let g = assemble(&reads, &cfg).unwrap().graph;
        let found = g.unitigs.iter().filter(|u| u.alive).any(|u| {
            let s = std::str::from_utf8(&u.seq).unwrap();
            s.contains(&alt) || s.contains(&alt_rc)
        });
        found
    };
    assert!(has_alt(20), "a variant at a quarter of the depth is a strain");
    assert!(!has_alt(2), "a variant seen twice at ~80x is an error");
}
