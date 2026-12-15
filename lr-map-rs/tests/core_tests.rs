//! Unit and integration tests for `lr-map-rs`.

use std::process::Command;

use lr_map_rs::align::{banded_gotoh_global, format_cigar, AlignParams};
use lr_map_rs::chain::{compute_chain_mapq, ChainScratch};
use lr_map_rs::cli::{parse_args, MapConfig, Preset};
use lr_map_rs::index::{validate_contig_len, MinimizerIndex};
use lr_map_rs::map_record;
use lr_map_rs::minimizer::{extract_minimizers, Minimizer};
use lr_map_rs::output::{
    format_paf_record, format_sam_alignments, format_sam_record, write_sam_header,
};
use lr_map_rs::seq::{revcomp, SeqRecord};

struct Lcg(u64);
impl Lcg {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0
    }
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

fn random_dna(len: usize, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut rng = Lcg(seed);
    (0..len)
        .map(|_| BASES[((rng.next_u64() >> 32) & 3) as usize])
        .collect()
}

fn mutate_dna(seq: &[u8], snp_rate: f64, indel_rate: f64, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut rng = Lcg(seed);
    let mut out = Vec::with_capacity(seq.len());
    let mut i = 0;
    while i < seq.len() {
        let r = rng.next_f64();
        if r < indel_rate * 0.5 {
            // Deletion of 1-2 bp.
            let del = if rng.next_f64() < 0.7 { 1 } else { 2 };
            i += del;
            continue;
        } else if r < indel_rate {
            // Insertion of 1-2 bp before current base.
            let ins = if rng.next_f64() < 0.7 { 1 } else { 2 };
            for _ in 0..ins {
                out.push(BASES[((rng.next_u64() >> 32) & 3) as usize]);
            }
            out.push(seq[i]);
            i += 1;
        } else if r < indel_rate + snp_rate {
            let orig = seq[i];
            let mut b = BASES[((rng.next_u64() >> 32) & 3) as usize];
            if b == orig {
                b = match orig {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
            out.push(b);
            i += 1;
        } else {
            out.push(seq[i]);
            i += 1;
        }
    }
    out
}

#[test]
fn test_monotonic_deque_canonical_minimizer_rc_invariance() {
    for &(k, w) in &[(15usize, 10usize), (19, 19), (11, 5)] {
        let mut seq = random_dna(4000, 42 + k as u64);
        // Inject N-blocks and short repetitive stretches to stress tie handling and run breaks.
        for pos in [500, 501, 502, 1200, 2500] {
            seq[pos] = b'N';
        }
        let repeat = b"ACGTACGTACGTACGTACGTACGT";
        seq[1800..1800 + repeat.len()].copy_from_slice(repeat);

        let rc = revcomp(&seq);
        let len = seq.len() as u32;

        let mut fwd_m: Vec<Minimizer> = Vec::new();
        let mut rc_m: Vec<Minimizer> = Vec::new();
        extract_minimizers(&seq, k, w, &mut fwd_m);
        extract_minimizers(&rc, k, w, &mut rc_m);

        assert!(!fwd_m.is_empty());
        assert_eq!(
            fwd_m.len(),
            rc_m.len(),
            "minimizer count mismatch for k={}, w={}",
            k,
            w
        );

        // Map RC minimizers back to forward coordinates and verify exact equality.
        let mut rc_mapped: Vec<(u64, u32, u8)> = rc_m
            .iter()
            .map(|m| {
                let fwd_pos = len + (k as u32) - 2 - m.pos;
                (m.hash, fwd_pos, 1 ^ m.strand)
            })
            .collect();
        rc_mapped.sort_unstable();

        let mut fwd_tuples: Vec<(u64, u32, u8)> =
            fwd_m.iter().map(|m| (m.hash, m.pos, m.strand)).collect();
        fwd_tuples.sort_unstable();

        assert_eq!(
            fwd_tuples, rc_mapped,
            "canonical minimizers must be strictly RC-invariant for k={}, w={}",
            k, w
        );
    }
}

#[test]
fn test_collinear_chaining_across_5_to_15_pct_errors_both_strands() {
    let ref_seq = random_dna(40_000, 12345);
    let idx = MinimizerIndex::build_from_records(
        &[("chr1".to_string(), ref_seq.clone())],
        15,
        10,
        0.0002,
        2,
    );
    let mut cfg = MapConfig::from_preset(Preset::MapOnt);
    cfg.output_cigar = true;
    let mut scratch = ChainScratch::default();

    for &(err_total, strand, start_pos) in &[
        (0.05, 0u8, 4000usize),
        (0.10, 1u8, 12000usize),
        (0.15, 0u8, 22000usize),
    ] {
        let read_len = 4000usize;
        let truth_slice = &ref_seq[start_pos..start_pos + read_len];
        let mutated = mutate_dna(
            truth_slice,
            err_total * 0.5,
            err_total * 0.5,
            999 + start_pos as u64,
        );
        let query = if strand == 0 {
            mutated
        } else {
            revcomp(&mutated)
        };
        let rec = SeqRecord {
            name: format!("read_{}_{}", (err_total * 100.0) as u32, strand),
            seq: query,
            qual: Vec::new(),
        };

        let alns = map_record(&idx, &rec, &cfg, &mut scratch);
        assert!(
            !alns.is_empty(),
            "expected alignment at {:.0}% error (strand {})",
            err_total * 100.0,
            strand
        );
        let best = &alns[0];
        assert_eq!(best.strand, strand);
        assert!(
            best.rs.abs_diff(start_pos as u32) <= 50,
            "rs={} too far from true start {} at {:.0}% error",
            best.rs,
            start_pos,
            err_total * 100.0
        );
        assert!(
            best.re.abs_diff((start_pos + read_len) as u32) <= 100,
            "re={} too far from true end {} at {:.0}% error",
            best.re,
            start_pos + read_len,
            err_total * 100.0
        );
        assert!(best.mapq >= 35, "expected high MAPQ, got {}", best.mapq);
        assert!(
            best.de > (err_total as f32) * 0.3 && best.de < (err_total as f32) * 1.8,
            "unexpected de={} for {:.0}% error",
            best.de,
            err_total * 100.0
        );
    }
}

#[test]
fn test_primary_vs_secondary_mapq_and_repeat_discrimination() {
    let unique_a = random_dna(15_000, 101);
    let repeat_block = random_dna(5_000, 202);
    let mut ref1 = unique_a.clone();
    ref1.extend_from_slice(&repeat_block);
    let mut ref2 = random_dna(15_000, 303);
    ref2.extend_from_slice(&repeat_block);

    let idx = MinimizerIndex::build_from_records(
        &[("ref1".to_string(), ref1.clone()), ("ref2".to_string(), ref2)],
        15,
        10,
        0.0002,
        2,
    );
    let cfg = MapConfig::from_preset(Preset::MapOnt);
    let mut scratch = ChainScratch::default();

    // Unique read should have maximum MAPQ (60) and only 1 primary alignment.
    let rec_uniq = SeqRecord {
        name: "uniq".to_string(),
        seq: unique_a[2000..6000].to_vec(),
        qual: Vec::new(),
    };
    let alns_uniq = map_record(&idx, &rec_uniq, &cfg, &mut scratch);
    assert_eq!(alns_uniq.len(), 1);
    assert!(alns_uniq[0].is_primary);
    assert_eq!(alns_uniq[0].sub_score, 0);
    assert_eq!(alns_uniq[0].mapq, 60);

    // Identical duplicated region should yield 1 primary with MAPQ=0 and 1 secondary with MAPQ=0.
    let rec_rep = SeqRecord {
        name: "rep".to_string(),
        seq: repeat_block[500..4500].to_vec(),
        qual: Vec::new(),
    };
    let alns_rep = map_record(&idx, &rec_rep, &cfg, &mut scratch);
    assert_eq!(alns_rep.len(), 2);
    assert!(alns_rep[0].is_primary);
    assert!(!alns_rep[1].is_primary);
    assert_eq!(alns_rep[0].mapq, 0);
    assert_eq!(alns_rep[1].mapq, 0);
    assert_eq!(alns_rep[0].sub_score, alns_rep[1].chain_score);

    // Direct check of MAPQ formula edge cases.
    assert_eq!(compute_chain_mapq(100, 0, 10, 0), 60);
    assert_eq!(compute_chain_mapq(100, 0, 2, 0), 30);
    assert_eq!(compute_chain_mapq(100, 50, 10, 1), 30);
    assert_eq!(compute_chain_mapq(100, 100, 10, 1), 0);
    assert!(compute_chain_mapq(100, 50, 10, 4) < compute_chain_mapq(100, 50, 10, 1));

    // Diverged paralog: primary clearly beats competing secondary, yielding 0 < MAPQ < 60.
    let paralog = mutate_dna(&repeat_block, 0.05, 0.0, 555);
    let mut ref_a = random_dna(5_000, 701);
    ref_a.extend_from_slice(&repeat_block);
    let mut ref_b = random_dna(5_000, 702);
    ref_b.extend_from_slice(&paralog);
    let idx_par = MinimizerIndex::build_from_records(
        &[("refA".to_string(), ref_a), ("refB".to_string(), ref_b)],
        15,
        10,
        0.0002,
        2,
    );
    let rec_par = SeqRecord {
        name: "paralog_read".to_string(),
        seq: repeat_block[500..4500].to_vec(),
        qual: Vec::new(),
    };
    let alns_par = map_record(&idx_par, &rec_par, &cfg, &mut scratch);
    assert!(!alns_par.is_empty());
    assert!(alns_par[0].is_primary);
    assert!(alns_par[0].sub_score > 0 && alns_par[0].sub_score < alns_par[0].chain_score);
    assert!(
        alns_par[0].mapq > 0 && alns_par[0].mapq < 60,
        "secondary-competing primary hit should have 0 < MAPQ < 60, got {}",
        alns_par[0].mapq
    );
}

#[test]
fn test_paf_12col_and_sam_cigar_validity_and_samtools_quickcheck() {
    let ref_seq = random_dna(20_000, 777);
    let idx = MinimizerIndex::build_from_records(
        &[("contig_test".to_string(), ref_seq.clone())],
        15,
        10,
        0.0002,
        2,
    );
    let mut cfg = MapConfig::from_preset(Preset::MapOnt);
    cfg.output_sam = true;
    cfg.output_cigar = true;
    let mut scratch = ChainScratch::default();

    let mut q_fwd = mutate_dna(&ref_seq[3000..6000], 0.04, 0.04, 888);
    // Add 80 bp soft-clipped adapter prefix.
    let mut q_with_clip = random_dna(80, 999);
    q_with_clip.append(&mut q_fwd);
    let q_rc = revcomp(&mutate_dna(&ref_seq[10000..13000], 0.03, 0.03, 889));

    let recs = vec![
        SeqRecord {
            name: "read_fwd".to_string(),
            seq: q_with_clip.clone(),
            qual: vec![b'I'; q_with_clip.len()],
        },
        SeqRecord {
            name: "read_rc".to_string(),
            seq: q_rc.clone(),
            qual: vec![b'H'; q_rc.len()],
        },
        SeqRecord {
            name: "read_unmapped".to_string(),
            seq: random_dna(1000, 54321),
            qual: vec![b'I'; 1000],
        },
    ];

    // Check PAF 12-column format + tags (both with -c and without -c).
    let mut paf_buf = String::new();
    let mut paf_noc_buf = String::new();
    let mut sam_bytes: Vec<u8> = Vec::new();
    write_sam_header(&mut sam_bytes, &idx, "lr-map-rs -a test").unwrap();
    let mut sam_text = String::from_utf8(sam_bytes).unwrap();

    for rec in &recs {
        let alns = map_record(&idx, rec, &cfg, &mut scratch);
        if alns.is_empty() {
            lr_map_rs::output::format_sam_unmapped(rec, &mut sam_text);
        } else {
            for aln in &alns {
                format_paf_record(rec, aln, &idx, true, &mut paf_buf);
                format_paf_record(rec, aln, &idx, false, &mut paf_noc_buf);
            }
            format_sam_alignments(rec, &alns, &idx, &mut sam_text);
        }
    }

    let paf_lines: Vec<&str> = paf_buf.lines().collect();
    assert_eq!(paf_lines.len(), 2);
    for (idx_line, line) in paf_lines.iter().enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert!(cols.len() >= 23, "expected >=23 PAF -c fields, got {}", cols.len());
        let qlen: u32 = cols[1].parse().unwrap();
        let qs: u32 = cols[2].parse().unwrap();
        let qe: u32 = cols[3].parse().unwrap();
        let tlen: u32 = cols[6].parse().unwrap();
        let rs: u32 = cols[7].parse().unwrap();
        let re: u32 = cols[8].parse().unwrap();
        let mlen: u32 = cols[9].parse().unwrap();
        let blen: u32 = cols[10].parse().unwrap();
        let mapq: u8 = cols[11].parse().unwrap();
        assert_eq!(cols[5], "contig_test");
        assert_eq!(tlen, 20_000);
        assert!(qs < qe && qe <= qlen);
        assert!(rs < re && re <= tlen);
        assert!(mlen > 2000 && mlen <= blen);
        assert_eq!(mapq, 60);
        if idx_line == 0 {
            assert_eq!(cols[0], "read_fwd");
            assert_eq!(cols[4], "+");
            assert!(qs >= 70 && qs <= 90, "expected ~80bp adapter clip, got qs={}", qs);
            assert!(rs.abs_diff(3000) <= 30, "unexpected rs={}", rs);
            assert!(re.abs_diff(6000) <= 50, "unexpected re={}", re);
        } else {
            assert_eq!(cols[0], "read_rc");
            assert_eq!(cols[4], "-");
            assert!(rs.abs_diff(10_000) <= 30, "unexpected rs={}", rs);
            assert!(re.abs_diff(13_000) <= 50, "unexpected re={}", re);
        }

        let get_tag = |prefix: &str| -> &str {
            cols[12..]
                .iter()
                .find_map(|c| c.strip_prefix(prefix))
                .unwrap_or_else(|| panic!("missing PAF tag prefix {} in {}", prefix, line))
        };
        assert_eq!(get_tag("tp:A:"), "P");
        assert!(get_tag("cm:i:").parse::<u32>().unwrap() > 10);
        let s1: i32 = get_tag("s1:i:").parse().unwrap();
        let s2: i32 = get_tag("s2:i:").parse().unwrap();
        let ms: i32 = get_tag("ms:i:").parse().unwrap();
        let as_sc: i32 = get_tag("AS:i:").parse().unwrap();
        let nm: u32 = get_tag("NM:i:").parse().unwrap();
        let nn: u32 = get_tag("nn:i:").parse().unwrap();
        let rl: u32 = get_tag("rl:i:").parse().unwrap();
        let dv: f32 = get_tag("dv:f:").parse().unwrap();
        let de: f32 = get_tag("de:f:").parse().unwrap();
        let cg = get_tag("cg:Z:");
        assert!(s1 > 0);
        assert_eq!(s2, 0);
        assert!(ms >= as_sc && as_sc > 0);
        assert_ne!(ms, s1, "ms:i must report max DP segment score, not chain score");
        assert!(nm > 0 && nm < 600);
        assert_eq!(nn, 0);
        assert_eq!(rl, 0);
        assert!((0.0..0.2).contains(&dv));
        assert!((0.0..0.2).contains(&de));
        assert!(!cg.is_empty());
    }

    // Without -c: PAF includes rl:i: and omits NM:i:, ms:i:, AS:i:, cg:Z:.
    let paf_noc_lines: Vec<&str> = paf_noc_buf.lines().collect();
    assert_eq!(paf_noc_lines.len(), 2);
    for line in &paf_noc_lines {
        assert!(line.contains("\trl:i:0"));
        assert!(!line.contains("\tNM:i:"));
        assert!(!line.contains("\tms:i:"));
        assert!(!line.contains("\tAS:i:"));
        assert!(!line.contains("\tcg:Z:"));
    }

    // Validate SAM via `samtools view -b` + `samtools quickcheck` when samtools is available.
    let tmp_dir = std::env::temp_dir();
    let sam_path = tmp_dir.join("lr_map_rs_test_valid.sam");
    let bam_path = tmp_dir.join("lr_map_rs_test_valid.bam");
    std::fs::write(&sam_path, &sam_text).unwrap();

    if let Ok(status) = Command::new("samtools")
        .args(["view", "-bS", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    {
        assert!(status.success(), "samtools view failed on generated SAM");
        let qc = Command::new("samtools")
            .args(["quickcheck", "-v"])
            .arg(&bam_path)
            .status()
            .unwrap();
        assert!(qc.success(), "samtools quickcheck failed on generated BAM");
    }
    let _ = std::fs::remove_file(&sam_path);
    let _ = std::fs::remove_file(&bam_path);
}

#[test]
fn test_lridx_binary_roundtrip() {
    let ref1 = random_dna(12_000, 1111);
    let ref2 = random_dna(8_000, 2222);
    let idx = MinimizerIndex::build_from_records(
        &[("seqA".to_string(), ref1.clone()), ("seqB".to_string(), ref2)],
        19,
        19,
        0.0002,
        2,
    );

    let tmp_idx = std::env::temp_dir().join("lr_map_rs_roundtrip_test.lridx");
    idx.save(&tmp_idx).unwrap();
    let loaded = MinimizerIndex::load(&tmp_idx).unwrap();
    let _ = std::fs::remove_file(&tmp_idx);

    assert_eq!(idx.k, loaded.k);
    assert_eq!(idx.w, loaded.w);
    assert_eq!(idx.mid_occ, loaded.mid_occ);
    assert_eq!(idx.bucket_bits, loaded.bucket_bits);
    assert_eq!(idx.total_ref_bp, loaded.total_ref_bp);
    assert_eq!(idx.refs.len(), loaded.refs.len());
    assert_eq!(idx.ref_4bit, loaded.ref_4bit);
    assert_eq!(idx.buckets, loaded.buckets);
    assert_eq!(idx.keys, loaded.keys);
    assert_eq!(idx.offsets, loaded.offsets);
    assert_eq!(idx.postings, loaded.postings);

    // Confirm identical mapping results on loaded index.
    let cfg = MapConfig::from_preset(Preset::Asm20);
    let rec = SeqRecord {
        name: "q".to_string(),
        seq: ref1[1000..7000].to_vec(),
        qual: Vec::new(),
    };
    let mut s1 = ChainScratch::default();
    let mut s2 = ChainScratch::default();
    let a1 = map_record(&idx, &rec, &cfg, &mut s1);
    let a2 = map_record(&loaded, &rec, &cfg, &mut s2);
    assert_eq!(a1.len(), a2.len());
    assert_eq!(a1[0].rs, a2[0].rs);
    assert_eq!(a1[0].re, a2[0].re);
    assert_eq!(a1[0].chain_score, a2[0].chain_score);
}

#[test]
fn test_banded_gotoh_global_cigar_consumes_exact_lengths() {
    let params = AlignParams {
        match_sc: 2,
        mismatch_pen: 4,
        gap_open: 4,
        gap_ext: 2,
        zdrop: 400,
        max_band: 128,
        max_ext_len: 256,
    };
    let r = vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3];
    // Insert 3 bases and delete 2 bases + 1 SNP.
    let q = vec![0, 1, 2, 3, 3, 3, 3, 0, 2, 2, 3, 0, 1, 2, 3];
    let mut ops = Vec::new();
    banded_gotoh_global(&r, &q, &params, &mut ops);
    let mut r_consumed = 0usize;
    let mut q_consumed = 0usize;
    for &w in &ops {
        let len = (w >> 4) as usize;
        match (w & 0xf) as u8 {
            0 => {
                r_consumed += len;
                q_consumed += len;
            }
            1 => q_consumed += len,
            2 => r_consumed += len,
            _ => panic!("unexpected CIGAR op"),
        }
    }
    assert_eq!(r_consumed, r.len());
    assert_eq!(q_consumed, q.len());
    let mut s = String::new();
    format_cigar(&ops, &mut s);
    assert!(!s.is_empty());
}

#[test]
fn test_cli_preset_and_danaseq_dropin_flags() {
    let args: Vec<String> = [
        "lr-map-rs",
        "-ax",
        "map-ont",
        "-t",
        "2",
        "--secondary=no",
        "--split-prefix",
        "s1_split",
        "ref.fa",
        "reads.fq.gz",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let cfg = parse_args(&args).unwrap().unwrap();
    assert_eq!(cfg.preset, Preset::MapOnt);
    assert_eq!(cfg.k, 15);
    assert_eq!(cfg.w, 10);
    assert!(cfg.output_sam);
    assert!(cfg.output_cigar);
    assert!(!cfg.chain.emit_secondary);
    assert_eq!(cfg.threads, 2);

    let args2: Vec<String> = ["lr-map-rs", "-x", "asm20", "-c", "ref.fa", "contigs.fa"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let cfg2 = parse_args(&args2).unwrap().unwrap();
    assert_eq!(cfg2.preset, Preset::Asm20);
    assert_eq!(cfg2.k, 19);
    assert_eq!(cfg2.w, 19);
    assert!(!cfg2.output_sam);
    assert!(cfg2.output_cigar);
}

#[test]
fn test_supplementary_split_alignment_flags_and_samtools_check() {
    let ref_seq = random_dna(30_000, 31415);
    let idx = MinimizerIndex::build_from_records(
        &[("chr_circ".to_string(), ref_seq.clone())],
        15,
        10,
        0.0002,
        2,
    );
    let mut cfg = MapConfig::from_preset(Preset::MapOnt);
    cfg.output_sam = true;
    cfg.output_cigar = true;
    let mut scratch = ChainScratch::default();

    // Construct a circularly wrapped read: second half of chr followed by first half.
    let mut wrapped = ref_seq[24_000..29_000].to_vec();
    wrapped.extend_from_slice(&ref_seq[1_000..4_500]);
    let rec = SeqRecord {
        name: "split_read".to_string(),
        seq: wrapped.clone(),
        qual: vec![b'I'; wrapped.len()],
    };

    let alns = map_record(&idx, &rec, &cfg, &mut scratch);
    assert_eq!(alns.len(), 2, "expected 1 primary + 1 supplementary alignment");
    assert!(alns[0].is_primary && !alns[0].is_supplementary);
    assert!(alns[1].is_primary && alns[1].is_supplementary);

    let mut sam_bytes = Vec::new();
    write_sam_header(&mut sam_bytes, &idx, "lr-map-rs -a split").unwrap();
    let mut sam_text = String::from_utf8(sam_bytes).unwrap();
    format_sam_alignments(&rec, &alns, &idx, &mut sam_text);

    let data_lines: Vec<&str> = sam_text.lines().filter(|l| !l.starts_with('@')).collect();
    assert_eq!(data_lines.len(), 2);
    let cols0: Vec<&str> = data_lines[0].split('\t').collect();
    let cols1: Vec<&str> = data_lines[1].split('\t').collect();
    let flag0: u16 = cols0[1].parse().unwrap();
    let flag1: u16 = cols1[1].parse().unwrap();
    assert_eq!(flag0 & 0x900, 0, "primary must have neither 0x100 nor 0x800");
    assert_eq!(flag1 & 0x800, 0x800, "supplementary must carry 0x800 flag");

    // Verify mutual SA:Z tags point to the partner alignment with exact rname,pos,strand,cigar,mapq,nm;.
    let sa0 = cols0[11..]
        .iter()
        .find_map(|t| t.strip_prefix("SA:Z:"))
        .expect("primary alignment missing SA:Z tag");
    let sa1 = cols1[11..]
        .iter()
        .find_map(|t| t.strip_prefix("SA:Z:"))
        .expect("supplementary alignment missing SA:Z tag");
    let nm0 = cols0[11..].iter().find_map(|t| t.strip_prefix("NM:i:")).unwrap();
    let nm1 = cols1[11..].iter().find_map(|t| t.strip_prefix("NM:i:")).unwrap();
    assert_eq!(
        sa0,
        format!("{},{},+,{},{},{};", cols1[2], cols1[3], cols1[5], cols1[4], nm1)
    );
    assert_eq!(
        sa1,
        format!("{},{},+,{},{},{};", cols0[2], cols0[3], cols0[5], cols0[4], nm0)
    );
    // Verify ms:i reports max DP segment score (matching AS:i on exact matches) rather than chain score s1:i.
    let ms0: i32 = cols0[11..]
        .iter()
        .find_map(|t| t.strip_prefix("ms:i:"))
        .unwrap()
        .parse()
        .unwrap();
    let as0: i32 = cols0[11..]
        .iter()
        .find_map(|t| t.strip_prefix("AS:i:"))
        .unwrap()
        .parse()
        .unwrap();
    let s1_0: i32 = cols0[11..]
        .iter()
        .find_map(|t| t.strip_prefix("s1:i:"))
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(ms0, as0);
    assert_ne!(ms0, s1_0);

    // Ensure format_sam_record standalone API still works cleanly.
    let mut standalone = String::new();
    format_sam_record(&rec, &alns[0], &idx, &mut standalone);
    assert!(standalone.contains("\tms:i:"));

    let tmp_dir = std::env::temp_dir();
    let sam_path = tmp_dir.join("lr_map_rs_split_test.sam");
    let bam_path = tmp_dir.join("lr_map_rs_split_test.bam");
    std::fs::write(&sam_path, &sam_text).unwrap();
    if let Ok(st) = Command::new("samtools")
        .args(["view", "-bS", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    {
        assert!(st.success(), "samtools view failed on supplementary SAM");
        let qc = Command::new("samtools")
            .args(["quickcheck", "-v"])
            .arg(&bam_path)
            .status()
            .unwrap();
        assert!(qc.success(), "samtools quickcheck failed on supplementary BAM");
    }
    let _ = std::fs::remove_file(&sam_path);
    let _ = std::fs::remove_file(&bam_path);
}

#[test]
fn test_frequency_filter_drops_ultra_repetitive_minimizers() {
    // 250 kb unique background (~45k distinct minimizers; top 0.02% = ~9 keys) + 40 bp 60x repeat (~5 keys).
    let mut ref_seq = random_dna(250_000, 27182);
    let repeat_unit = random_dna(40, 16180);
    for _ in 0..60 {
        ref_seq.extend_from_slice(&repeat_unit);
    }
    let idx = MinimizerIndex::build_from_records(
        &[("rep_chr".to_string(), ref_seq)],
        15,
        10,
        0.0002,
        2,
    );
    assert!(
        idx.mid_occ < 60,
        "expected mid_occ < 60 to filter 60x repeat, got {}",
        idx.mid_occ
    );
    let mut rep_mins = Vec::new();
    extract_minimizers(&repeat_unit, 15, 10, &mut rep_mins);
    assert!(!rep_mins.is_empty());
    let kept_rep = rep_mins
        .iter()
        .filter(|m| !idx.lookup(m.hash).is_empty())
        .count();
    assert_eq!(
        kept_rep, 0,
        "60x ultra-repetitive minimizers must be filtered out"
    );
}

#[test]
fn test_streaming_gzip_fastq_and_index_cli_pipeline() {
    let ref_seq = random_dna(15_000, 6060);
    let tmp_dir = std::env::temp_dir();
    let ref_fa = tmp_dir.join("lr_map_rs_gz_ref.fa");
    let idx_path = tmp_dir.join("lr_map_rs_gz_ref.lridx");
    let q_fq_gz = tmp_dir.join("lr_map_rs_gz_reads.fq.gz");
    let out_paf = tmp_dir.join("lr_map_rs_gz_out.paf");

    std::fs::write(
        &ref_fa,
        format!(">ref1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
    )
    .unwrap();

    // Write gzipped FASTQ using gzip command (or plain fallback if unavailable).
    let read_seq = std::str::from_utf8(&ref_seq[2000..5000]).unwrap();
    let qual = "I".repeat(read_seq.len());
    let fq_content = format!("@gz_read_1\n{}\n+\n{}\n", read_seq, qual);
    let raw_fq = tmp_dir.join("lr_map_rs_gz_reads.fq");
    std::fs::write(&raw_fq, fq_content).unwrap();
    let gz_ok = Command::new("gzip")
        .args(["-c"])
        .arg(&raw_fq)
        .output()
        .map(|o| {
            if o.status.success() {
                std::fs::write(&q_fq_gz, &o.stdout).unwrap();
                true
            } else {
                false
            }
        })
        .unwrap_or(false);
    let _ = std::fs::remove_file(&raw_fq);
    assert!(gz_ok, "gzip required for gzip streaming test");

    // Step 1: build and save .lridx via `index` subcommand.
    let idx_args: Vec<String> = [
        "lr-map-rs",
        "index",
        "-x",
        "map-ont",
        "-t",
        "2",
        "-d",
        idx_path.to_str().unwrap(),
        ref_fa.to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let idx_cfg = parse_args(&idx_args).unwrap().unwrap();
    lr_map_rs::run(&idx_cfg).unwrap();
    assert!(idx_path.exists());

    // Step 2: map gzipped FASTQ against the saved .lridx.
    let map_args: Vec<String> = [
        "lr-map-rs",
        "-x",
        "map-ont",
        "-t",
        "2",
        "-o",
        out_paf.to_str().unwrap(),
        idx_path.to_str().unwrap(),
        q_fq_gz.to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let map_cfg = parse_args(&map_args).unwrap().unwrap();
    let stats = lr_map_rs::run(&map_cfg).unwrap();
    assert_eq!(stats.n_queries, 1);
    assert_eq!(stats.n_mapped_queries, 1);
    let paf_out = std::fs::read_to_string(&out_paf).unwrap();
    assert!(paf_out.starts_with("gz_read_1\t3000\t0\t3000\t+\tref1\t15000\t2000\t5000\t"));

    let _ = std::fs::remove_file(&ref_fa);
    let _ = std::fs::remove_file(&idx_path);
    let _ = std::fs::remove_file(&q_fq_gz);
    let _ = std::fs::remove_file(&out_paf);
}

#[test]
fn test_truncated_gzip_query_returns_unexpected_eof() {
    use std::io::Read;

    let ref_seq = random_dna(10_000, 9090);
    let tmp_dir = std::env::temp_dir();
    let ref_fa = tmp_dir.join("lr_map_rs_trunc_ref.fa");
    let raw_fa = tmp_dir.join("lr_map_rs_trunc_q.fa");
    let trunc_fa_gz = tmp_dir.join("lr_map_rs_trunc_q.fa.gz");
    let out_paf = tmp_dir.join("lr_map_rs_trunc_out.paf");

    std::fs::write(
        &ref_fa,
        format!(">ref1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
    )
    .unwrap();
    let mut fa_body = String::new();
    for i in 0..8 {
        let start = i * 500;
        fa_body.push_str(&format!(
            ">q{}\n{}\n",
            i,
            std::str::from_utf8(&ref_seq[start..start + 2000]).unwrap()
        ));
    }
    std::fs::write(&raw_fa, &fa_body).unwrap();
    let gz_bytes = Command::new("gzip")
        .args(["-c"])
        .arg(&raw_fa)
        .output()
        .expect("gzip required")
        .stdout;
    let _ = std::fs::remove_file(&raw_fa);
    assert!(gz_bytes.len() > 20);

    // Check both trailer truncation (4 bytes) and mid-stream truncation (50%).
    for &cut in &[4usize, gz_bytes.len() / 2] {
        std::fs::write(&trunc_fa_gz, &gz_bytes[..gz_bytes.len() - cut]).unwrap();

        let mut gz = lr_map_rs::gz::GzReader::open(&trunc_fa_gz).unwrap();
        let mut buf = Vec::new();
        let err = gz
            .read_to_end(&mut buf)
            .expect_err("truncated .gz must fail in GzReader");
        assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

        let args: Vec<String> = [
            "lr-map-rs",
            "-x",
            "map-ont",
            "-t",
            "2",
            "-o",
            out_paf.to_str().unwrap(),
            ref_fa.to_str().unwrap(),
            trunc_fa_gz.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        let cfg = parse_args(&args).unwrap().unwrap();
        assert!(
            lr_map_rs::run(&cfg).is_err(),
            "truncated .fa.gz (cut={}) must fail end-to-end",
            cut
        );
    }

    let _ = std::fs::remove_file(&ref_fa);
    let _ = std::fs::remove_file(&trunc_fa_gz);
    let _ = std::fs::remove_file(&out_paf);
}

#[test]
fn test_zero_length_read_emits_star_seq_and_qual_in_sam() {
    let rec = SeqRecord {
        name: "z0".to_string(),
        seq: Vec::new(),
        qual: Vec::new(),
    };
    let mut sam = String::new();
    lr_map_rs::output::format_sam_unmapped(&rec, &mut sam);
    assert_eq!(sam, "z0\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n");

    let cols: Vec<&str> = sam.trim_end().split('\t').collect();
    assert_eq!(cols.len(), 11);
    assert_eq!(cols[9], "*");
    assert_eq!(cols[10], "*");

    // Validate end-to-end with samtools view if installed.
    let tmp_dir = std::env::temp_dir();
    let sam_path = tmp_dir.join("lr_map_rs_zero_len.sam");
    let bam_path = tmp_dir.join("lr_map_rs_zero_len.bam");
    std::fs::write(&sam_path, format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:r1\tLN:100\n{}", sam))
        .unwrap();
    if let Ok(status) = Command::new("samtools")
        .args(["view", "-bS", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    {
        assert!(status.success(), "samtools view must accept zero-length SAM record with '*' SEQ/QUAL");
    }
    let _ = std::fs::remove_file(&sam_path);
    let _ = std::fs::remove_file(&bam_path);
}

#[test]
fn test_asm_presets_have_distinct_minimap2_scoring() {
    let asm5 = MapConfig::from_preset(Preset::Asm5);
    let asm10 = MapConfig::from_preset(Preset::Asm10);
    let asm20 = MapConfig::from_preset(Preset::Asm20);

    assert_eq!(
        (asm5.align.match_sc, asm5.align.mismatch_pen, asm5.align.gap_open, asm5.align.gap_ext),
        (1, 19, 39, 3)
    );
    assert_eq!(
        (asm10.align.match_sc, asm10.align.mismatch_pen, asm10.align.gap_open, asm10.align.gap_ext),
        (1, 9, 16, 2)
    );
    assert_eq!(
        (asm20.align.match_sc, asm20.align.mismatch_pen, asm20.align.gap_open, asm20.align.gap_ext),
        (1, 4, 6, 2)
    );

    // Align a ~2% diverged contig under all three presets: higher mismatch/gap penalties
    // yield strictly lower alignment scores: AS(asm5) < AS(asm10) < AS(asm20).
    let ref_seq = random_dna(12_000, 4242);
    let idx = MinimizerIndex::build_from_records(
        &[("ctg".to_string(), ref_seq.clone())],
        19,
        19,
        0.0002,
        2,
    );
    let q_seq = mutate_dna(&ref_seq[2000..8000], 0.015, 0.005, 4343);
    let rec = SeqRecord {
        name: "asm_q".to_string(),
        seq: q_seq,
        qual: Vec::new(),
    };
    let mut scratch = ChainScratch::default();
    let mut scores = Vec::new();
    for preset in [Preset::Asm5, Preset::Asm10, Preset::Asm20] {
        let mut cfg = MapConfig::from_preset(preset);
        cfg.output_cigar = true;
        let alns = map_record(&idx, &rec, &cfg, &mut scratch);
        assert!(!alns.is_empty());
        scores.push(alns[0].aln_score);
    }
    assert!(
        scores[0] < scores[1] && scores[1] < scores[2],
        "expected AS(asm5) < AS(asm10) < AS(asm20), got {:?}",
        scores
    );
}

#[test]
fn test_large_inter_anchor_gap_splits_chain_into_supplementary() {
    // Case A: 2200 bp unrelated/diverged block (> 1500 bp) flanked by two 2000+ bp exact regions
    // (same diagonal: gap_r == gap_q == 2200). Must split into primary + supplementary rather
    // than bridging across the 2200 bp gap with a fabricated M block.
    let flank_a = random_dna(2500, 1001);
    let ref_mid = random_dna(2200, 2002);
    let q_mid = random_dna(2200, 3003);
    let flank_b = random_dna(2000, 4004);
    let pad = random_dna(1000, 5005);

    let mut ref_seq = pad.clone();
    ref_seq.extend_from_slice(&flank_a);
    ref_seq.extend_from_slice(&ref_mid);
    ref_seq.extend_from_slice(&flank_b);
    ref_seq.extend_from_slice(&pad);

    let mut query_a = flank_a.clone();
    query_a.extend_from_slice(&q_mid);
    query_a.extend_from_slice(&flank_b);

    let idx = MinimizerIndex::build_from_records(
        &[("ref_gap".to_string(), ref_seq.clone())],
        15,
        10,
        0.0002,
        2,
    );
    let mut cfg = MapConfig::from_preset(Preset::MapOnt);
    cfg.output_sam = true;
    cfg.output_cigar = true;
    let mut scratch = ChainScratch::default();
    let rec_a = SeqRecord {
        name: "large_div_gap".to_string(),
        seq: query_a.clone(),
        qual: vec![b'I'; query_a.len()],
    };
    let alns_a = map_record(&idx, &rec_a, &cfg, &mut scratch);
    assert_eq!(
        alns_a.len(),
        2,
        "expected >1500 bp inter-anchor gap to split into primary + supplementary, got {} alignments",
        alns_a.len()
    );
    assert!(alns_a[0].is_primary && !alns_a[0].is_supplementary);
    assert!(alns_a[1].is_primary && alns_a[1].is_supplementary);
    assert!(
        alns_a[0].de < 0.02 && alns_a[1].de < 0.02,
        "split segments must have clean divergence without fabricated bridge: de0={}, de1={}",
        alns_a[0].de,
        alns_a[1].de
    );

    let mut sam_bytes = Vec::new();
    write_sam_header(&mut sam_bytes, &idx, "lr-map-rs -a gap_split").unwrap();
    let mut sam_text = String::from_utf8(sam_bytes).unwrap();
    format_sam_alignments(&rec_a, &alns_a, &idx, &mut sam_text);
    let lines: Vec<&str> = sam_text.lines().filter(|l| !l.starts_with('@')).collect();
    assert_eq!(lines.len(), 2);
    assert!(lines[0].contains("\tSA:Z:ref_gap,"));
    assert!(lines[1].contains("\tSA:Z:ref_gap,"));

    let tmp_dir = std::env::temp_dir();
    let sam_path = tmp_dir.join("lr_map_rs_gap_split.sam");
    let bam_path = tmp_dir.join("lr_map_rs_gap_split.bam");
    std::fs::write(&sam_path, &sam_text).unwrap();
    if let Ok(st) = Command::new("samtools")
        .args(["view", "-bS", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    {
        assert!(st.success(), "samtools view failed on gap-split SAM");
        let qc = Command::new("samtools")
            .args(["quickcheck", "-v"])
            .arg(&bam_path)
            .status()
            .unwrap();
        assert!(qc.success(), "samtools quickcheck failed on gap-split BAM");
    }
    let _ = std::fs::remove_file(&sam_path);
    let _ = std::fs::remove_file(&bam_path);

    // Case B: |gap_r - gap_q| > max_band (500) under asm20 (bw = 10000).
    let idx_asm = MinimizerIndex::build_from_records(
        &[("ref_sv".to_string(), ref_seq.clone())],
        19,
        19,
        0.0002,
        2,
    );
    let mut query_b = flank_a;
    query_b.extend_from_slice(&random_dna(60, 6006));
    query_b.extend_from_slice(&flank_b);
    let mut cfg_asm = MapConfig::from_preset(Preset::Asm20);
    cfg_asm.output_sam = true;
    cfg_asm.output_cigar = true;
    let rec_b = SeqRecord {
        name: "large_sv_band".to_string(),
        seq: query_b,
        qual: Vec::new(),
    };
    let alns_b = map_record(&idx_asm, &rec_b, &cfg_asm, &mut scratch);
    assert_eq!(
        alns_b.len(),
        2,
        "expected |m-n|>500 gap under asm20 to split into primary + supplementary, got {}",
        alns_b.len()
    );
    assert!(alns_b[0].de < 0.02 && alns_b[1].de < 0.02);
}

#[test]
fn test_contig_len_over_u32_max_rejected() {
    assert_eq!(
        validate_contig_len("ok", u32::MAX as usize).unwrap(),
        u32::MAX
    );
    let err = validate_contig_len("huge_chr", (u32::MAX as usize) + 1)
        .expect_err("contig length > u32::MAX must fail");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
}

#[test]
fn test_lr_map_path_collision_preserves_inputs() {
    use std::fs;
    use std::process::Command;

    let bin = env!("CARGO_BIN_EXE_lr-map-rs");
    let dir = std::env::temp_dir().join(format!("lrmap_collision_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let ref_fa = dir.join("ref.fa");
    let q1 = dir.join("q1.fq");
    let q2 = dir.join("q2.fq");
    let ref_bytes = b">c1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n";
    let q1_bytes = b"@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n";
    let q2_bytes = b"@r2\nTGCATGCATGCA\n+\nJJJJJJJJJJJJ\n";
    fs::write(&ref_fa, ref_bytes).unwrap();
    fs::write(&q1, q1_bytes).unwrap();
    fs::write(&q2, q2_bytes).unwrap();

    // Same query path, later query in multi-file invocation, and reference file.
    let cases = vec![
        vec!["-a", ref_fa.to_str().unwrap(), q1.to_str().unwrap(), "-o", q1.to_str().unwrap()],
        vec![
            "-a",
            ref_fa.to_str().unwrap(),
            q1.to_str().unwrap(),
            q2.to_str().unwrap(),
            "-o",
            q2.to_str().unwrap(),
        ],
        vec!["-a", ref_fa.to_str().unwrap(), q1.to_str().unwrap(), "-o", ref_fa.to_str().unwrap()],
        vec!["-d", ref_fa.to_str().unwrap(), ref_fa.to_str().unwrap()],
    ];
    for args in cases {
        let out = Command::new(bin).args(&args).output().unwrap();
        assert!(!out.status.success(), "collision must fail for {:?}", args);
        assert_eq!(fs::read(&ref_fa).unwrap(), ref_bytes);
        assert_eq!(fs::read(&q1).unwrap(), q1_bytes);
        assert_eq!(fs::read(&q2).unwrap(), q2_bytes);
    }

    #[cfg(unix)]
    {
        let hard = dir.join("hard_q1.fq");
        let sym = dir.join("sym_q2.fq");
        fs::hard_link(&q1, &hard).unwrap();
        std::os::unix::fs::symlink(&q2, &sym).unwrap();

        let out_h = Command::new(bin)
            .args([
                "-a",
                ref_fa.to_str().unwrap(),
                q1.to_str().unwrap(),
                "-o",
                hard.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(!out_h.status.success(), "hard-link collision must fail");
        assert_eq!(fs::read(&q1).unwrap(), q1_bytes);

        let out_s = Command::new(bin)
            .args([
                "-a",
                ref_fa.to_str().unwrap(),
                q1.to_str().unwrap(),
                q2.to_str().unwrap(),
                "-o",
                sym.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(!out_s.status.success(), "symlink collision on later query must fail");
        assert_eq!(fs::read(&q2).unwrap(), q2_bytes);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_lr_map_fastq_framing_and_quality_validation() {
    use lr_map_rs::seq::SeqReader;
    use std::fs;
    use std::io::Cursor;
    use std::process::Command;

    // 1. Exact malformed input where next header '@b' would otherwise pad short quality '!'.
    let bad_consume = b"@one\nNNN\n+\n!\n@b\nNN\n+\n!!\n";
    let mut r = SeqReader::new(Cursor::new(&bad_consume[..]));
    let err = r
        .next_record()
        .expect_err("short quality followed by next record must fail");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 2. Short quality at EOF.
    let short_eof = b"@one\nNNN\n+\n!\n";
    let mut r = SeqReader::new(Cursor::new(&short_eof[..]));
    let err = r
        .next_record()
        .expect_err("short quality at EOF must fail");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 3. Overlong quality.
    let overlong = b"@one\nNNN\n+\n!!!!\n";
    let mut r = SeqReader::new(Cursor::new(&overlong[..]));
    let err = r
        .next_record()
        .expect_err("overlong quality must fail");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 4. Stray non-header line between records must fail rather than being skipped.
    let stray = b"@one\nNNN\n+\n!!!\njunk_line\n@b\nNN\n+\n!!\n";
    let mut r = SeqReader::new(Cursor::new(&stray[..]));
    assert!(r.next_record().unwrap().is_some());
    let err = r
        .next_record()
        .expect_err("stray non-header line must fail");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // 5. Valid quality line beginning with '@' must be preserved intact.
    let at_qual = b"@one\nACG\n+\n@II\n@two\nTT\n+\n@J\n";
    let mut r = SeqReader::new(Cursor::new(&at_qual[..]));
    let rec1 = r.next_record().unwrap().expect("rec1");
    assert_eq!(rec1.name, "one");
    assert_eq!(rec1.seq, b"ACG");
    assert_eq!(rec1.qual, b"@II");
    let rec2 = r.next_record().unwrap().expect("rec2");
    assert_eq!(rec2.name, "two");
    assert_eq!(rec2.seq, b"TT");
    assert_eq!(rec2.qual, b"@J");
    assert!(r.next_record().unwrap().is_none());

    // 6. CLI exits non-zero on malformed FASTQ input with SAM output.
    let dir = std::env::temp_dir().join(format!("lrmap_bad_fq_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let ref_fa = dir.join("ref.fa");
    let bad_fq = dir.join("bad.fq");
    fs::write(&ref_fa, ">c1\nACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    fs::write(&bad_fq, bad_consume).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_lr-map-rs"))
        .args(["-a", ref_fa.to_str().unwrap(), bad_fq.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "lr-map-rs -a must exit non-zero on malformed FASTQ"
    );

    let _ = fs::remove_dir_all(&dir);
}
