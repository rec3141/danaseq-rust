use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::assemble::run_assemble;
use crate::cli::{parse_args_from, Config, Mode};
use crate::correct::run_correct;
use crate::io::{FastqRecord, PairedOutput, ReadStream, ReadUnit, SeqReader};
use crate::kmer::{
    encode_kmer_at, for_each_canonical_kmer, mix64, revcomp_dna, Kmer256, KmerWord, BITS_TO_BASE,
};
use crate::norm::run_norm;
use crate::sketch::CountMinSketch;

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bbnorm_rs_test_{}_{}_{}",
        std::process::id(),
        tag,
        id
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.0)
    }
    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

fn random_genome(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng::new(seed);
    (0..len)
        .map(|_| BITS_TO_BASE[rng.next_usize(4)])
        .collect()
}

fn sample_paired_reads(
    genome: &[u8],
    prefix: &str,
    n_pairs: usize,
    read_len: usize,
    insert_len: usize,
    err_rate: f64,
    circular: bool,
    rng: &mut Rng,
) -> (Vec<(FastqRecord, FastqRecord)>, Vec<(Vec<u8>, Vec<u8>)>, usize) {
    let g_len = genome.len();
    let mut pairs = Vec::with_capacity(n_pairs);
    let mut truths = Vec::with_capacity(n_pairs);
    let mut injected_errors = 0usize;

    let extract_sub = |start: usize, len: usize| -> Vec<u8> {
        let mut s = Vec::with_capacity(len);
        for i in 0..len {
            s.push(genome[(start + i) % g_len]);
        }
        s
    };

    for idx in 0..n_pairs {
        let start = if circular {
            rng.next_usize(g_len)
        } else {
            rng.next_usize(g_len - insert_len + 1)
        };
        let mut r1_true = extract_sub(start, read_len);
        let r2_frag = extract_sub(start + insert_len - read_len, read_len);
        let mut r2_true = revcomp_dna(&r2_frag);

        // Randomize strand orientation of fragment
        if rng.next_u64() & 1 == 1 {
            std::mem::swap(&mut r1_true, &mut r2_true);
        }

        let mut mutate = |truth: &[u8]| -> (Vec<u8>, Vec<u8>) {
            let mut seq = truth.to_vec();
            let mut qual = vec![b'I'; truth.len()];
            if err_rate > 0.0 {
                for i in 0..seq.len() {
                    if rng.next_f64() < err_rate {
                        let orig = seq[i];
                        let mut alt = BITS_TO_BASE[rng.next_usize(4)];
                        while alt == orig {
                            alt = BITS_TO_BASE[rng.next_usize(4)];
                        }
                        seq[i] = alt;
                        // Mix low-Q and moderate-Q sequencing errors
                        qual[i] = if rng.next_u64() & 3 == 0 { b'?' } else { b'!' + 12 };
                        injected_errors += 1;
                    }
                }
            }
            (seq, qual)
        };

        let (s1, q1) = mutate(&r1_true);
        let (s2, q2) = mutate(&r2_true);

        let rec1 = FastqRecord {
            header: format!("{prefix}_{idx}/1").into_bytes(),
            seq: s1,
            qual: q1,
        };
        let rec2 = FastqRecord {
            header: format!("{prefix}_{idx}/2").into_bytes(),
            seq: s2,
            qual: q2,
        };
        pairs.push((rec1, rec2));
        truths.push((r1_true, r2_true));
    }

    (pairs, truths, injected_errors)
}

#[test]
fn test_kmer_encoding_revcomp_and_rolling() {
    fn check_width<K: KmerWord>(k: usize) {
        let seq = random_genome(250, 0x1234 + k as u64);
        let qual = vec![b'I'; seq.len()];
        let mut rolling = Vec::new();
        for_each_canonical_kmer::<K, _>(&seq, &qual, k, 0, |pos, ck| {
            rolling.push((pos, ck));
        });
        assert_eq!(rolling.len(), seq.len() - k + 1);

        for (pos, ck) in rolling {
            let sub = &seq[pos..pos + k];
            let fwd = encode_kmer_at::<K>(sub, 0, k).unwrap();
            let rc_str = revcomp_dna(sub);
            let rc_expected = encode_kmer_at::<K>(&rc_str, 0, k).unwrap();
            let rc_fast = fwd.revcomp(k);
            assert_eq!(rc_fast, rc_expected, "revcomp mismatch at k={k} pos={pos}");
            assert_eq!(K::canonical(fwd, rc_fast), ck);

            let mut decoded = Vec::new();
            fwd.append_dna(k, &mut decoded);
            assert_eq!(decoded, sub);
        }
    }

    check_width::<u64>(15);
    check_width::<u64>(31);
    check_width::<u128>(32);
    check_width::<u128>(62);
    check_width::<Kmer256>(64);
    check_width::<Kmer256>(124);

    // Verify N and low-Q skipping
    let mut seq = random_genome(80, 99);
    seq[35] = b'N';
    let mut qual = vec![b'I'; 80];
    qual[10] = b'#'; // Q=2
    let mut count = 0usize;
    for_each_canonical_kmer::<u64, _>(&seq, &qual, 31, 10, |pos, _| {
        assert!(pos > 10 || pos + 31 <= 10);
        assert!(pos > 35 || pos + 31 <= 35);
        count += 1;
    });
    // Only positions 36..=49 are clean (14 k-mers) because [0..35] has Q=2 at 10 (max run 24 < 31)
    assert_eq!(count, 14);
}

#[test]
fn test_count_min_sketch_accuracy_and_memory_ceiling() {
    let sk = CountMinSketch::with_mem_mb(4);
    assert!(sk.memory_bytes() <= 4 * 1024 * 1024);
    assert!(sk.row_len() > 100_000);

    // Insert 2000 distinct k-mers at known multiplicities
    let mut rng = Rng::new(777);
    let mut keys = Vec::new();
    for i in 0..2000u64 {
        let km = rng.next_u64() & u64::mask(31);
        let mult = if i < 100 { 500 } else if i < 500 { 20 } else { 1 };
        for _ in 0..mult {
            sk.insert(km);
        }
        keys.push((km, mult));
    }

    let mut exact_matches = 0usize;
    for &(km, mult) in &keys {
        let est = sk.query(km) as u64;
        assert!(est >= mult, "CMS must never undercount: {est} < {mult}");
        if est == mult {
            exact_matches += 1;
        }
    }
    assert!(
        exact_matches > 1980,
        "Expected >99% exact counts under low load, got {exact_matches}/2000"
    );

    // Verify saturation at u16::MAX without wraparound
    let hot = 0x1234_5678_9ABC_DEF0u64 & u64::mask(31);
    for _ in 0..70_000 {
        sk.insert(hot);
    }
    assert_eq!(sk.query(hot), u16::MAX);
}

#[test]
fn test_cli_bbtools_and_subcommand_flags() {
    let args: Vec<String> = [
        "-Xmx2g",
        "in=a.fq.gz,b.fq.gz",
        "out=out.fq.gz",
        "target=100",
        "mindepth=2",
        "prefilter=t",
        "hist=khist.txt",
        "peaks=peaks.txt",
        "ow=t",
        "t=2",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let cfg = parse_args_from(&args).unwrap();
    assert_eq!(cfg.mode, Mode::Norm);
    assert_eq!(cfg.in1, vec!["a.fq.gz", "b.fq.gz"]);
    assert_eq!(cfg.out1.as_deref(), Some("out.fq.gz"));
    assert_eq!(cfg.target, 100);
    assert_eq!(cfg.min_depth, 2);
    assert_eq!(cfg.threads, 2);
    assert_eq!(cfg.mem_mb, 2048);

    // Tadpole ecc invocation from danaSeq error_correct.nf
    let args_ecc: Vec<String> = [
        "in=reads.fq.gz",
        "out=ecct.fq.gz",
        "ecc",
        "k=62",
        "ordered",
        "prefilter=2",
        "prepasses=auto",
        "ow=t",
        "t=2",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let cfg_ecc = parse_args_from(&args_ecc).unwrap();
    assert_eq!(cfg_ecc.mode, Mode::Correct);
    assert_eq!(cfg_ecc.k, 62);
    assert!(cfg_ecc.ecc);

    // Tadpole contig invocation
    let args_asm: Vec<String> = [
        "mode=contig",
        "in=m.fq.gz,q.fq.gz",
        "out=contigs.fa",
        "k=124",
        "prefilter=2",
        "t=2",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let cfg_asm = parse_args_from(&args_asm).unwrap();
    assert_eq!(cfg_asm.mode, Mode::Assemble);
    assert_eq!(cfg_asm.k, 124);
    assert_eq!(cfg_asm.in1, vec!["m.fq.gz", "q.fq.gz"]);
}

#[test]
fn test_norm_coverage_skew_500x_vs_20x() {
    let dir = temp_dir("norm_skew");
    let in_gz = dir.join("mixed.fq.gz");
    let out_gz_t2 = dir.join("norm_t2.fq.gz");
    let out_gz_t1 = dir.join("norm_t1.fq.gz");
    let hist_path = dir.join("khist.txt");
    let peaks_path = dir.join("peaks.txt");

    let mut rng = Rng::new(20261211);
    let genome_dom = random_genome(15_000, 1001); // Dominant 500x
    let genome_rare = random_genome(15_000, 2002); // Rare 20x

    // 150bp paired-end = 300bp/pair:
    // 500x on 15kb = 25,000 pairs; 20x on 15kb = 1,000 pairs; plus 200 singleton noise pairs
    let (dom_pairs, _, _) =
        sample_paired_reads(&genome_dom, "DOM", 25_000, 150, 350, 0.0, false, &mut rng);
    let (rare_pairs, _, _) =
        sample_paired_reads(&genome_rare, "RARE", 1_000, 150, 350, 0.0, false, &mut rng);

    let mut noise_pairs = Vec::new();
    for i in 0..200 {
        let s1 = random_genome(150, 900_000 + i * 2);
        let s2 = random_genome(150, 900_001 + i * 2);
        noise_pairs.push((
            FastqRecord {
                header: format!("NOISE_{i}/1").into_bytes(),
                seq: s1,
                qual: vec![b'I'; 150],
            },
            FastqRecord {
                header: format!("NOISE_{i}/2").into_bytes(),
                seq: s2,
                qual: vec![b'I'; 150],
            },
        ));
    }

    // Write interleaved gzipped input
    {
        let mut w = PairedOutput::create(in_gz.to_str().unwrap(), None, true, 1).unwrap();
        for (r1, r2) in dom_pairs
            .iter()
            .chain(rare_pairs.iter())
            .chain(noise_pairs.iter())
        {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }

    let mut cfg = Config {
        mode: Mode::Norm,
        in1: vec![in_gz.to_str().unwrap().to_string()],
        out1: Some(out_gz_t2.to_str().unwrap().to_string()),
        hist: Some(hist_path.to_str().unwrap().to_string()),
        peaks: Some(peaks_path.to_str().unwrap().to_string()),
        k: 31,
        target: 50,
        min_depth: 2,
        mem_mb: 16,
        threads: 2,
        seed: 42,
        quiet: true,
        ..Default::default()
    };

    let stats_t2 = run_norm::<u64>(&cfg).unwrap();

    // Verify determinism between threads=1 and threads=2
    cfg.threads = 1;
    cfg.out1 = Some(out_gz_t1.to_str().unwrap().to_string());
    cfg.hist = None;
    cfg.peaks = None;
    let stats_t1 = run_norm::<u64>(&cfg).unwrap();
    assert_eq!(stats_t1.reads_out, stats_t2.reads_out);

    // Inspect normalized output pairs
    let mut stream =
        ReadStream::open(&[out_gz_t2.to_str().unwrap().to_string()], &[], Some(true)).unwrap();
    let mut dom_kept = 0usize;
    let mut rare_kept = 0usize;
    let mut noise_kept = 0usize;
    let mut out_headers_t2 = Vec::new();

    while let Some(unit) = stream.next_unit().unwrap() {
        match unit {
            ReadUnit::Pair(r1, r2) => {
                // Verify strict paired-end sync
                let h1 = String::from_utf8_lossy(&r1.header);
                let h2 = String::from_utf8_lossy(&r2.header);
                assert_eq!(h1.trim_end_matches("/1"), h2.trim_end_matches("/2"));
                out_headers_t2.push(r1.header.clone());
                if h1.starts_with("DOM_") {
                    dom_kept += 1;
                } else if h1.starts_with("RARE_") {
                    rare_kept += 1;
                } else if h1.starts_with("NOISE_") {
                    noise_kept += 1;
                }
            }
            ReadUnit::Single(_) => panic!("Expected paired output"),
        }
    }

    // Verify threads=1 produced exact same kept pairs in exact same order
    let mut stream1 =
        ReadStream::open(&[out_gz_t1.to_str().unwrap().to_string()], &[], Some(true)).unwrap();
    let mut out_headers_t1 = Vec::new();
    while let Some(ReadUnit::Pair(r1, _)) = stream1.next_unit().unwrap() {
        out_headers_t1.push(r1.header);
    }
    assert_eq!(out_headers_t1, out_headers_t2);

    // Expected: DOM 500x read depth = 400x k-mer depth (k=31, R=150) -> target=50 k-mer depth
    // corresponds to 50 * 150 / 120 = 62.5x read depth; RARE 20x -> ~100% kept; NOISE -> 0.
    let dom_cov = (dom_kept as f64 * 300.0) / 15_000.0;
    let rare_cov = (rare_kept as f64 * 300.0) / 15_000.0;
    assert!(
        (45.0..=70.0).contains(&dom_cov),
        "Dominant genome coverage should normalize near 62.5x (50x k-mer depth), got {dom_cov:.2}x ({dom_kept} pairs)"
    );
    assert!(
        rare_kept >= 980,
        "Rare 20x genome should be preserved (>98%), kept {rare_kept}/1000 ({rare_cov:.2}x)"
    );
    assert_eq!(
        noise_kept, 0,
        "Singleton 1x noise pairs must be dropped (min=2), got {noise_kept}"
    );

    // Check histogram and peaks files were generated
    let hist_txt = fs::read_to_string(&hist_path).unwrap();
    assert!(hist_txt.starts_with("#Depth\tRaw_Count\tUnique_Kmers"));
    let peaks_txt = fs::read_to_string(&peaks_path).unwrap();
    assert!(peaks_txt.contains("#main_peak\t"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_correct_1pct_error_rate() {
    let dir = temp_dir("correct_1pct");
    let in1 = dir.join("r1.fq.gz");
    let in2 = dir.join("r2.fq.gz");
    let out1 = dir.join("corr_r1.fq.gz");
    let out2 = dir.join("corr_r2.fq.gz");

    let mut rng = Rng::new(0xC0FFEE);
    let genome = random_genome(20_000, 3003);
    // 40x paired-end coverage on 20kb = 2,667 pairs (5,334 reads, 800,100 bp) with 1% substitution errors
    let (pairs, truths, injected) =
        sample_paired_reads(&genome, "ERR", 2_667, 150, 350, 0.01, false, &mut rng);
    assert!(injected > 6000);

    {
        let mut w = PairedOutput::create(
            in1.to_str().unwrap(),
            Some(in2.to_str().unwrap()),
            true,
            1,
        )
        .unwrap();
        for (r1, r2) in &pairs {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }

    let cfg = Config {
        mode: Mode::Correct,
        in1: vec![in1.to_str().unwrap().to_string()],
        in2: vec![in2.to_str().unwrap().to_string()],
        out1: Some(out1.to_str().unwrap().to_string()),
        out2: Some(out2.to_str().unwrap().to_string()),
        k: 31,
        min_solid: 4,
        err_ratio: 4.0,
        mem_mb: 16,
        threads: 2,
        ecc: true,
        quiet: true,
        ..Default::default()
    };

    let stats = run_correct::<u64>(&cfg).unwrap();
    assert_eq!(stats.reads_total, (pairs.len() * 2) as u64);

    // Measure exact true-error reduction and false-correction rate
    let mut stream = ReadStream::open(
        &[out1.to_str().unwrap().to_string()],
        &[out2.to_str().unwrap().to_string()],
        None,
    )
    .unwrap();

    let mut errors_fixed = 0usize;
    let mut errors_remaining = 0usize;
    let mut false_corrections = 0usize;
    let mut true_bases_total = 0usize;
    let mut idx = 0usize;

    while let Some(ReadUnit::Pair(c1, c2)) = stream.next_unit().unwrap() {
        let (orig1, orig2) = &pairs[idx];
        let (t1, t2) = &truths[idx];
        assert_eq!(c1.header, orig1.header);
        assert_eq!(c2.header, orig2.header);

        for (corr, orig, truth) in [(&c1.seq, &orig1.seq, t1), (&c2.seq, &orig2.seq, t2)] {
            for ((&cb, &ob), &tb) in corr.iter().zip(orig.iter()).zip(truth.iter()) {
                if ob != tb {
                    if cb == tb {
                        errors_fixed += 1;
                    } else {
                        errors_remaining += 1;
                    }
                } else {
                    true_bases_total += 1;
                    if cb != tb {
                        false_corrections += 1;
                    }
                }
            }
        }
        idx += 1;
    }
    assert_eq!(idx, pairs.len());

    let reduction_pct = 100.0 * (errors_fixed as f64) / (injected as f64);
    let false_corr_pct = 100.0 * (false_corrections as f64) / (true_bases_total as f64);

    assert!(
        reduction_pct >= 92.0,
        "Expected >=92% error reduction, got {reduction_pct:.2}% (fixed={errors_fixed}, rem={errors_remaining})"
    );
    assert!(
        false_corr_pct < 0.05,
        "Expected <0.05% false correction rate, got {false_corr_pct:.4}% ({false_corrections}/{true_bases_total})"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_assemble_unitigs_tips_bubbles_and_circular() {
    let dir = temp_dir("assemble");

    // Case 1: 20kb linear genome with 0.5% sequencing errors (tips) + 3 synthetic SNP bubbles (3x alt)
    let genome = random_genome(20_000, 4004);
    let mut rng = Rng::new(40040);
    let (mut pairs, _, _) =
        sample_paired_reads(&genome, "LIN", 2_400, 150, 350, 0.005, false, &mut rng);

    // Inject 3 low-coverage (3x) SNP bubbles in the interior
    for &snp_pos in &[4_000usize, 10_000, 16_000] {
        let mut alt_frag = genome[snp_pos - 75..snp_pos + 75].to_vec();
        alt_frag[75] = match alt_frag[75] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        for rep in 0..3 {
            let rec1 = FastqRecord {
                header: format!("BUB_{snp_pos}_{rep}/1").into_bytes(),
                seq: alt_frag.clone(),
                qual: vec![b'I'; 150],
            };
            let rec2 = FastqRecord {
                header: format!("BUB_{snp_pos}_{rep}/2").into_bytes(),
                seq: revcomp_dna(&alt_frag),
                qual: vec![b'I'; 150],
            };
            pairs.push((rec1, rec2));
        }
    }

    let in_lin = dir.join("linear.fq.gz");
    let out_lin = dir.join("linear.contigs.fa");
    {
        let mut w = PairedOutput::create(in_lin.to_str().unwrap(), None, true, 1).unwrap();
        for (r1, r2) in &pairs {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }

    let cfg_lin = Config {
        mode: Mode::Assemble,
        in1: vec![in_lin.to_str().unwrap().to_string()],
        out1: Some(out_lin.to_str().unwrap().to_string()),
        k: 31,
        min_solid: 2,
        min_contig: 200,
        mem_mb: 16,
        threads: 2,
        prefilter: true,
        quiet: true,
        ..Default::default()
    };

    let st_lin = run_assemble::<u64>(&cfg_lin).unwrap();
    assert_eq!(st_lin.contigs_out, 1, "Expected 1 assembled contig, got {}", st_lin.contigs_out);
    assert!(st_lin.bubbles_popped >= 3, "Expected >=3 SNP bubbles popped, got {}", st_lin.bubbles_popped);

    let mut fa = SeqReader::open(out_lin.to_str().unwrap()).unwrap();
    let contig = fa.next_record().unwrap().unwrap();
    let rc_genome = revcomp_dna(&genome);
    let exact_sub = genome
        .windows(contig.seq.len())
        .any(|w| w == contig.seq.as_slice())
        || rc_genome
            .windows(contig.seq.len())
            .any(|w| w == contig.seq.as_slice());
    assert!(
        exact_sub && contig.seq.len() >= 19_900,
        "Linear contig (len={}) should be an exact >=99.5% match to 20kb reference",
        contig.seq.len()
    );

    // Case 2: 10kb circular genome reconstructed at exact length
    let circ_genome = random_genome(10_000, 5005);
    let (circ_pairs, _, _) =
        sample_paired_reads(&circ_genome, "CIRC", 1_000, 150, 350, 0.0, true, &mut rng);
    let in_circ = dir.join("circ.fq.gz");
    let out_circ = dir.join("circ.contigs.fa");
    {
        let mut w = PairedOutput::create(in_circ.to_str().unwrap(), None, true, 1).unwrap();
        for (r1, r2) in &circ_pairs {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }

    let cfg_circ = Config {
        mode: Mode::Assemble,
        in1: vec![in_circ.to_str().unwrap().to_string()],
        out1: Some(out_circ.to_str().unwrap().to_string()),
        k: 31,
        min_solid: 2,
        min_contig: 200,
        mem_mb: 16,
        threads: 2,
        prefilter: true,
        quiet: true,
        ..Default::default()
    };
    let st_circ = run_assemble::<u64>(&cfg_circ).unwrap();
    assert_eq!(st_circ.contigs_out, 1);
    assert_eq!(st_circ.total_bp, 10_000);

    let mut fa_c = SeqReader::open(out_circ.to_str().unwrap()).unwrap();
    let c_contig = fa_c.next_record().unwrap().unwrap();
    let mut doubled = circ_genome.clone();
    doubled.extend_from_slice(&circ_genome);
    let mut doubled_rc = revcomp_dna(&circ_genome);
    doubled_rc.extend_from_slice(&revcomp_dna(&circ_genome));
    let is_rotation = doubled
        .windows(c_contig.seq.len())
        .any(|w| w == c_contig.seq.as_slice())
        || doubled_rc
            .windows(c_contig.seq.len())
            .any(|w| w == c_contig.seq.as_slice());
    assert!(is_rotation, "Circular contig must be an exact rotation of reference");

    // Case 3: k=124 (Kmer256 path matching danaSeq ASSEMBLE_TADPOLE)
    let k124_genome = random_genome(4_000, 6006);
    let (k124_pairs, _, _) =
        sample_paired_reads(&k124_genome, "K124", 400, 200, 400, 0.0, true, &mut rng);
    let in_k124 = dir.join("k124.fq.gz");
    let out_k124 = dir.join("k124.contigs.fa");
    {
        let mut w = PairedOutput::create(in_k124.to_str().unwrap(), None, true, 1).unwrap();
        for (r1, r2) in &k124_pairs {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }
    let cfg_k124 = Config {
        mode: Mode::Assemble,
        in1: vec![in_k124.to_str().unwrap().to_string()],
        out1: Some(out_k124.to_str().unwrap().to_string()),
        k: 124,
        min_solid: 2,
        min_contig: 200,
        mem_mb: 16,
        threads: 2,
        prefilter: true,
        quiet: true,
        ..Default::default()
    };
    let st_k124 = run_assemble::<Kmer256>(&cfg_k124).unwrap();
    assert_eq!(st_k124.contigs_out, 1);
    assert_eq!(st_k124.total_bp, 4_000);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_strict_pair_sync_error_and_norm_with_ecc() {
    let dir = temp_dir("sync_and_ecc");

    // Odd record count in interleaved file must fail strictly
    let bad_int = dir.join("odd.fq");
    fs::write(&bad_int, "@r1/1\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n").unwrap();
    let mut s = ReadStream::open(&[bad_int.to_str().unwrap().to_string()], &[], Some(true)).unwrap();
    assert!(s.next_unit().is_err());

    // Combined norm + ecc=t on 120x genome with 1% errors -> target=40
    let mut rng = Rng::new(88888);
    let genome = random_genome(10_000, 7007);
    let (pairs, _, _) =
        sample_paired_reads(&genome, "ECC", 4_000, 150, 350, 0.01, true, &mut rng);
    let in_fq = dir.join("ecc_in.fq.gz");
    let out_fq = dir.join("ecc_out.fq.gz");
    {
        let mut w = PairedOutput::create(in_fq.to_str().unwrap(), None, true, 1).unwrap();
        for (r1, r2) in &pairs {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }
    let cfg = Config {
        mode: Mode::Norm,
        in1: vec![in_fq.to_str().unwrap().to_string()],
        out1: Some(out_fq.to_str().unwrap().to_string()),
        k: 31,
        target: 30,
        min_depth: 2,
        min_solid: 4,
        err_ratio: 4.0,
        mem_mb: 16,
        threads: 2,
        ecc: true,
        quiet: true,
        ..Default::default()
    };
    let st = run_norm::<u64>(&cfg).unwrap();
    assert!(st.reads_out < st.reads_in / 2);
    assert!(st.bases_corrected > 500);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_norm_and_correct_deterministic_across_threads_and_runs() {
    let dir = temp_dir("det_threads");
    let mut rng = Rng::new(0x55aa_1234_9988);
    // Compact genome with high k-mer collision contention under mem=1 MB.
    let genome = random_genome(6_000, 9090);
    let (pairs, _, _) =
        sample_paired_reads(&genome, "DET", 3_000, 150, 300, 0.01, true, &mut rng);

    let in_fq = dir.join("in.fq");
    {
        let mut w = PairedOutput::create(in_fq.to_str().unwrap(), None, true, 1).unwrap();
        for (r1, r2) in &pairs {
            w.write_unit(&ReadUnit::Pair(r1.clone(), r2.clone()))
                .unwrap();
        }
        w.finish().unwrap();
    }

    // 1. Normalization under tight memory (mem=1 MB) must be byte-identical across t=1 and repeated t=4.
    let mut norm_bytes: Vec<Vec<u8>> = Vec::new();
    let mut hist_bytes: Vec<Vec<u8>> = Vec::new();
    for (run_idx, threads) in [(0usize, 1usize), (1, 4), (2, 4)] {
        let out_fq = dir.join(format!("norm_{run_idx}.fq"));
        let hist_p = dir.join(format!("hist_{run_idx}.txt"));
        let cfg = Config {
            mode: Mode::Norm,
            in1: vec![in_fq.to_str().unwrap().to_string()],
            out1: Some(out_fq.to_str().unwrap().to_string()),
            hist: Some(hist_p.to_str().unwrap().to_string()),
            k: 31,
            target: 10,
            min_depth: 2,
            mem_mb: 1,
            threads,
            quiet: true,
            ..Default::default()
        };
        run_norm::<u64>(&cfg).unwrap();
        norm_bytes.push(fs::read(&out_fq).unwrap());
        hist_bytes.push(fs::read(&hist_p).unwrap());
    }
    assert_eq!(norm_bytes[0], norm_bytes[1], "norm t=1 vs t=4 diverged");
    assert_eq!(norm_bytes[1], norm_bytes[2], "norm t=4 repeated runs diverged");
    assert_eq!(hist_bytes[0], hist_bytes[1], "norm hist t=1 vs t=4 diverged");
    assert_eq!(hist_bytes[1], hist_bytes[2], "norm hist t=4 repeated runs diverged");

    // 2. Error correction must also be byte-identical across t=1 and repeated t=4.
    let mut cor_bytes: Vec<Vec<u8>> = Vec::new();
    for (run_idx, threads) in [(0usize, 1usize), (1, 4), (2, 4)] {
        let out_fq = dir.join(format!("cor_{run_idx}.fq"));
        let cfg = Config {
            mode: Mode::Correct,
            in1: vec![in_fq.to_str().unwrap().to_string()],
            out1: Some(out_fq.to_str().unwrap().to_string()),
            k: 31,
            min_solid: 4,
            err_ratio: 4.0,
            mem_mb: 1,
            threads,
            quiet: true,
            ..Default::default()
        };
        run_correct::<u64>(&cfg).unwrap();
        cor_bytes.push(fs::read(&out_fq).unwrap());
    }
    assert_eq!(cor_bytes[0], cor_bytes[1], "correct t=1 vs t=4 diverged");
    assert_eq!(cor_bytes[1], cor_bytes[2], "correct t=4 repeated runs diverged");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_rdk_prevents_overlapping_pair_inflation() {
    let dir = temp_dir("rdk_overlap");
    let in1 = dir.join("r1.fq");
    let in2 = dir.join("r2.fq");
    let out1 = dir.join("out1.fq");
    let out2 = dir.join("out2.fq");

    // 20 singleton overlapping pairs (150 bp R1 and R2 from 160 bp unique fragments -> 140 bp overlap).
    // With rdk=t (default), overlapping k-mers count once per pair (depth=1 < min=2), so 0 pairs survive.
    let mut w = PairedOutput::create(
        in1.to_str().unwrap(),
        Some(in2.to_str().unwrap()),
        true,
        1,
    )
    .unwrap();
    for i in 0..20 {
        let frag = random_genome(160, 77_000 + i as u64);
        let r1 = FastqRecord {
            header: format!("OV_{i}/1").into_bytes(),
            seq: frag[..150].to_vec(),
            qual: vec![b'I'; 150],
        };
        let r2 = FastqRecord {
            header: format!("OV_{i}/2").into_bytes(),
            seq: revcomp_dna(&frag[10..160]),
            qual: vec![b'I'; 150],
        };
        w.write_unit(&ReadUnit::Pair(r1, r2)).unwrap();
    }
    w.finish().unwrap();

    let cfg = Config {
        mode: Mode::Norm,
        in1: vec![in1.to_str().unwrap().to_string()],
        in2: vec![in2.to_str().unwrap().to_string()],
        out1: Some(out1.to_str().unwrap().to_string()),
        out2: Some(out2.to_str().unwrap().to_string()),
        k: 31,
        target: 10,
        min_depth: 2,
        mem_mb: 2,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let st = run_norm::<u64>(&cfg).unwrap();
    assert_eq!(st.units_out, 0, "rdk=t must not inflate singleton overlapping pairs to depth 2");

    let _ = fs::remove_dir_all(&dir);
}
