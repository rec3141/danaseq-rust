pub mod bam;
pub mod compare;
pub mod fasta;
pub mod phase;
pub mod pileup;
pub mod zlib;

#[cfg(test)]
mod tests {
    use std::collections::HashMap;
    use std::fs;
    use std::path::PathBuf;

    use crate::bam::{build_bgzf_bam, CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M, CIGAR_S, CIGAR_X, FLAG_PAIRED, FLAG_SECONDARY};
    use crate::compare::run_compare;
    use crate::fasta::FastaContig;
    use crate::phase::{run_phase, PhaseConfig};
    use crate::pileup::{run_profile, vaf_to_bin, ProfileConfig, StrainCall};

    struct TempDir {
        path: PathBuf,
    }

    impl TempDir {
        fn new(tag: &str) -> Self {
            let pid = std::process::id();
            let nanos = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            let path = std::env::temp_dir().join(format!("snv_phase_rs_{}_{}_{}", tag, pid, nanos));
            fs::create_dir_all(&path).unwrap();
            Self { path }
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.path);
        }
    }

    /// Deterministic xorshift64 PRNG for reproducible synthetic genomes and reads.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
    }

    fn make_random_genome(len: usize, seed: u64) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut rng = Rng(seed);
        (0..len).map(|_| BASES[(rng.next() & 3) as usize]).collect()
    }

    fn alt_base(b: u8) -> u8 {
        match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        }
    }

    fn alt_base_2(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'A',
            b'G' => b'T',
            _ => b'G',
        }
    }

    fn write_sam(
        path: &std::path::Path,
        refs: &[(&str, usize)],
        sorted: bool,
        records: &[(usize, usize, u16, u8, &str, &str, &[u8], Option<&[u8]>)],
    ) {
        let mut out = String::new();
        if sorted {
            out.push_str("@HD\tVN:1.6\tSO:coordinate\n");
        } else {
            out.push_str("@HD\tVN:1.6\tSO:unsorted\n");
        }
        for (name, len) in refs {
            out.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", name, len));
        }
        for &(rid, pos, flag, mapq, qname, cigar, seq, qual_opt) in records {
            let qstr = match qual_opt {
                Some(q) => q.iter().map(|&v| (v + 33) as char).collect::<String>(),
                None => "*".to_string(),
            };
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}\n",
                qname,
                flag,
                refs[rid].0,
                pos + 1,
                mapq,
                cigar,
                std::str::from_utf8(seq).unwrap(),
                qstr,
            ));
        }
        fs::write(path, out).unwrap();
    }

    #[test]
    fn test_exact_clonal_zero_snv() {
        let tmp = TempDir::new("clonal");
        let len = 5_000usize;
        let ref_seq = make_random_genome(len, 101);
        let cigar = vec![((len as u32) << 4) | (CIGAR_M as u32)];
        let qual = vec![35u8; len];

        let mut recs = Vec::new();
        let names: Vec<String> = (0..30).map(|i| format!("r{}", i)).collect();
        for name in &names {
            recs.push((0usize, 0usize, 0u16, 60u8, name.as_str(), cigar.as_slice(), ref_seq.as_slice(), Some(qual.as_slice())));
        }
        let bam_bytes = build_bgzf_bam(&[("ctg1", len)], true, &recs).unwrap();
        let bam_path = tmp.path.join("clonal.bam");
        fs::write(&bam_path, bam_bytes).unwrap();

        let fasta = vec![FastaContig {
            name: "ctg1".to_string(),
            seq: ref_seq,
        }];
        let mut bins = HashMap::new();
        bins.insert("ctg1".to_string(), "bin_clonal".to_string());

        let res = run_profile(&bam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();
        assert_eq!(res.contigs.len(), 1);
        assert_eq!(res.bins.len(), 1);
        let c = &res.contigs[0];
        assert_eq!(c.covered_bp, len as u64);
        assert_eq!(c.snv_count, 0);
        assert!((c.pi - 0.0).abs() < 1e-12);
        assert!((c.snv_per_kb - 0.0).abs() < 1e-12);
        assert_eq!(c.strain_call, StrainCall::Clonal);
        assert_eq!(res.bins[0].strain_call, StrainCall::Clonal);
        assert!((res.bins[0].pi - 0.0).abs() < 1e-12);
    }

    #[test]
    fn test_two_strain_70_30_profile_and_phase() {
        let tmp = TempDir::new("two_strain_70_30");
        let len = 10_000usize;
        let hap_a = make_random_genome(len, 202);
        let mut hap_b = hap_a.clone();

        // 1% divergence = 100 biallelic SNVs spaced every 100 bp (10.0 SNVs/kb).
        let snv_positions: Vec<usize> = (0..100).map(|i| 50 + i * 100).collect();
        for &p in &snv_positions {
            hap_b[p] = alt_base(hap_a[p]);
        }

        // Tile 1,000 bp reads in exact 70/30 ratio (28 HapA + 12 HapB per window = 40x depth).
        let read_len = 1_000usize;
        let step = 500usize;
        let qual = vec![35u8; read_len];
        let cigar = vec![((read_len as u32) << 4) | (CIGAR_M as u32)];

        let mut owned_names = Vec::new();
        let mut owned_seqs = Vec::new();
        let mut positions = Vec::new();
        let mut ridx = 0usize;
        let mut start = 0usize;
        while start + read_len <= len {
            for copy in 0..40 {
                let seq = if copy < 28 {
                    hap_a[start..start + read_len].to_vec()
                } else {
                    hap_b[start..start + read_len].to_vec()
                };
                owned_names.push(format!("read_{}", ridx));
                owned_seqs.push(seq);
                positions.push(start);
                ridx += 1;
            }
            start += step;
        }

        let mut recs = Vec::with_capacity(owned_names.len());
        for i in 0..owned_names.len() {
            recs.push((
                0usize,
                positions[i],
                0u16,
                60u8,
                owned_names[i].as_str(),
                cigar.as_slice(),
                owned_seqs[i].as_slice(),
                Some(qual.as_slice()),
            ));
        }

        let bam_path = tmp.path.join("mix70_30.bam");
        fs::write(&bam_path, build_bgzf_bam(&[("ctg_mix", len)], true, &recs).unwrap()).unwrap();

        let fasta = vec![FastaContig {
            name: "ctg_mix".to_string(),
            seq: hap_a.clone(),
        }];
        let mut bins = HashMap::new();
        bins.insert("ctg_mix".to_string(), "bin_2strain".to_string());

        let prof = run_profile(&bam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();
        let c = &prof.contigs[0];
        assert_eq!(c.snv_count, 100);
        assert!((c.snv_per_kb - 10.0).abs() < 1e-6);
        assert!((c.mean_vaf - 0.30).abs() < 1e-3);
        assert_eq!(vaf_to_bin(0.30), 5);
        assert_eq!(c.vaf_hist[5], 100);
        assert_eq!(c.n_vaf_modes, 1);
        assert_eq!(c.strain_call, StrainCall::TwoStrain);
        assert_eq!(prof.bins[0].strain_call, StrainCall::TwoStrain);

        // Read-backed phasing should recover 100% of haplotypes in 1 phase block.
        let ph = run_phase(&bam_path, &fasta, &bins, None, &PhaseConfig::default()).unwrap();
        assert_eq!(ph.contigs.len(), 1);
        let cp = &ph.contigs[0];
        assert_eq!(cp.phased_snvs, 100);
        assert_eq!(cp.n_blocks, 1);
        assert!((cp.edge_consistency - 1.0).abs() < 1e-6);
        assert!((cp.read_consistency - 1.0).abs() < 1e-6);
        assert_eq!(cp.est_strains, "2");

        // Compare phased alleles to ground-truth hap_a / hap_b (up to global swap).
        let mut direct_match = 0usize;
        let mut swapped_match = 0usize;
        for ps in &ph.phased_snvs {
            if ps.hap_a == hap_a[ps.pos] && ps.hap_b == hap_b[ps.pos] {
                direct_match += 1;
            }
            if ps.hap_a == hap_b[ps.pos] && ps.hap_b == hap_a[ps.pos] {
                swapped_match += 1;
            }
        }
        let acc = direct_match.max(swapped_match) as f64 / ph.phased_snvs.len() as f64;
        assert!(acc >= 0.99, "phasing accuracy {} < 0.99", acc);
    }

    #[test]
    fn test_two_strain_50_50_random_phase_recovery() {
        let tmp = TempDir::new("two_strain_50_50");
        let len = 8_000usize;
        let hap_a = make_random_genome(len, 303);
        let mut hap_b = hap_a.clone();
        let mut rng = Rng(404);

        // Reference is a mosaic of hap_a and hap_b so major/minor flips randomly across sites.
        let mut ref_seq = hap_a.clone();
        for i in 0..80 {
            let p = 50 + i * 100;
            hap_b[p] = alt_base(hap_a[p]);
            if (rng.next() & 1) == 0 {
                ref_seq[p] = hap_b[p];
            }
        }

        let read_len = 800usize;
        let qual = vec![35u8; read_len];
        let cigar = vec![((read_len as u32) << 4) | (CIGAR_M as u32)];
        let mut owned_names = Vec::new();
        let mut owned_seqs = Vec::new();
        let mut positions = Vec::new();

        // 400 random reads (50% hap_a, 50% hap_b) sorted by start coordinate.
        let mut starts: Vec<(usize, bool)> = (0..400)
            .map(|_| {
                let s = (rng.next() as usize) % (len - read_len);
                let is_a = (rng.next() & 1) == 0;
                (s, is_a)
            })
            .collect();
        starts.sort_by_key(|&(s, _)| s);

        for (i, &(s, is_a)) in starts.iter().enumerate() {
            let seq = if is_a {
                hap_a[s..s + read_len].to_vec()
            } else {
                hap_b[s..s + read_len].to_vec()
            };
            owned_names.push(format!("r{}", i));
            owned_seqs.push(seq);
            positions.push(s);
        }

        let recs: Vec<_> = (0..owned_names.len())
            .map(|i| {
                (
                    0usize,
                    positions[i],
                    0u16,
                    60u8,
                    owned_names[i].as_str(),
                    cigar.as_slice(),
                    owned_seqs[i].as_slice(),
                    Some(qual.as_slice()),
                )
            })
            .collect();

        let bam_path = tmp.path.join("mix50_50.bam");
        fs::write(&bam_path, build_bgzf_bam(&[("ctg50", len)], true, &recs).unwrap()).unwrap();

        let fasta = vec![FastaContig {
            name: "ctg50".to_string(),
            seq: ref_seq,
        }];
        let bins = HashMap::new();

        let prof = run_profile(&bam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();
        assert_eq!(prof.contigs[0].strain_call, StrainCall::TwoStrain);

        let ph = run_phase(&bam_path, &fasta, &bins, None, &PhaseConfig::default()).unwrap();
        let cp = &ph.contigs[0];
        assert_eq!(cp.n_blocks, 1);
        assert!(cp.read_consistency >= 0.99);
        assert_eq!(cp.est_strains, "2");

        let mut direct = 0usize;
        let mut swapped = 0usize;
        for ps in &ph.phased_snvs {
            if ps.hap_a == hap_a[ps.pos] && ps.hap_b == hap_b[ps.pos] {
                direct += 1;
            }
            if ps.hap_a == hap_b[ps.pos] && ps.hap_b == hap_a[ps.pos] {
                swapped += 1;
            }
        }
        let acc = direct.max(swapped) as f64 / ph.phased_snvs.len() as f64;
        assert!(acc >= 0.99, "50/50 phasing accuracy {} < 0.99", acc);
    }

    #[test]
    fn test_multi_strain_vaf_and_discordance() {
        let tmp = TempDir::new("multi_strain");
        let len = 10_000usize;
        let s1 = make_random_genome(len, 505); // 55%
        let mut s2 = s1.clone(); // 25%
        let mut s3 = s1.clone(); // 12%
        let mut s4 = s1.clone(); // 8%

        // Assign distinct phylogenetic SNVs across the 4 strains -> multimodal VAFs (0.08, 0.12, 0.25, 0.37, 0.45)
        // plus recombinant allele combinations across adjacent sites -> 4-gamete 3+ strain signal.
        for i in 0..120 {
            let p = 40 + i * 80;
            let alt = alt_base(s1[p]);
            match i % 4 {
                0 => s2[p] = alt,                 // VAF = 0.25
                1 => s3[p] = alt,                 // VAF = 0.12
                2 => {
                    s2[p] = alt;
                    s3[p] = alt;                  // VAF = 0.37
                }
                _ => {
                    s3[p] = alt;
                    s4[p] = alt;                  // VAF = 0.20 (shares allele with s3, not s2 -> 4-gamete!)
                }
            }
        }

        let read_len = 1_000usize;
        let qual = vec![35u8; read_len];
        let cigar = vec![((read_len as u32) << 4) | (CIGAR_M as u32)];
        let mut owned_names = Vec::new();
        let mut owned_seqs = Vec::new();
        let mut positions = Vec::new();
        let mut ridx = 0usize;

        let mut start = 0usize;
        while start + read_len <= len {
            for copy in 0..100 {
                let src = if copy < 55 {
                    &s1
                } else if copy < 80 {
                    &s2
                } else if copy < 92 {
                    &s3
                } else {
                    &s4
                };
                owned_names.push(format!("mr_{}", ridx));
                owned_seqs.push(src[start..start + read_len].to_vec());
                positions.push(start);
                ridx += 1;
            }
            start += 500;
        }

        let recs: Vec<_> = (0..owned_names.len())
            .map(|i| {
                (
                    0usize,
                    positions[i],
                    0u16,
                    60u8,
                    owned_names[i].as_str(),
                    cigar.as_slice(),
                    owned_seqs[i].as_slice(),
                    Some(qual.as_slice()),
                )
            })
            .collect();

        let bam_path = tmp.path.join("multi4.bam");
        fs::write(&bam_path, build_bgzf_bam(&[("ctg_multi", len)], true, &recs).unwrap()).unwrap();

        let fasta = vec![FastaContig {
            name: "ctg_multi".to_string(),
            seq: s1,
        }];
        let mut bins = HashMap::new();
        bins.insert("ctg_multi".to_string(), "bin_multi".to_string());

        let prof = run_profile(&bam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();
        let c = &prof.contigs[0];
        assert_eq!(c.strain_call, StrainCall::MultiStrain);
        assert_eq!(prof.bins[0].strain_call, StrainCall::MultiStrain);
        assert!(c.n_vaf_modes >= 2);

        let ph = run_phase(&bam_path, &fasta, &bins, None, &PhaseConfig::default()).unwrap();
        assert_eq!(ph.contigs[0].est_strains, "3+");
    }

    #[test]
    fn test_paired_end_mate_phasing() {
        let tmp = TempDir::new("paired_end");
        let len = 3_000usize;
        let hap_a = make_random_genome(len, 606);
        let mut hap_b = hap_a.clone();
        // 6 SNVs spaced 350 bp apart; each 150 bp read covers ONLY 1 SNV,
        // while mate pairs (insert 500 bp) bridge adjacent SNVs!
        let snv_pos: Vec<usize> = (0..6).map(|i| 200 + i * 350).collect();
        for &p in &snv_pos {
            hap_b[p] = alt_base(hap_a[p]);
        }

        let rlen = 150usize;
        let qual = vec![35u8; rlen];
        let cigar = vec![((rlen as u32) << 4) | (CIGAR_M as u32)];

        // Build paired reads linking snv[k] (R1) and snv[k+1] (R2).
        let mut items: Vec<(usize, String, Vec<u8>)> = Vec::new();
        let mut pair_id = 0usize;
        for k in 0..(snv_pos.len() - 1) {
            let p1 = snv_pos[k].saturating_sub(50);
            let p2 = snv_pos[k + 1].saturating_sub(50);
            for copy in 0..20 {
                let src = if copy < 13 { &hap_a } else { &hap_b };
                let qn = format!("pair_{}", pair_id);
                items.push((p1, qn.clone(), src[p1..p1 + rlen].to_vec()));
                items.push((p2, qn, src[p2..p2 + rlen].to_vec()));
                pair_id += 1;
            }
        }
        items.sort_by_key(|(pos, _, _)| *pos);

        let recs: Vec<_> = items
            .iter()
            .map(|(pos, qn, seq)| {
                (
                    0usize,
                    *pos,
                    FLAG_PAIRED,
                    60u8,
                    qn.as_str(),
                    cigar.as_slice(),
                    seq.as_slice(),
                    Some(qual.as_slice()),
                )
            })
            .collect();

        let bam_path = tmp.path.join("pe.bam");
        fs::write(&bam_path, build_bgzf_bam(&[("ctg_pe", len)], true, &recs).unwrap()).unwrap();

        let fasta = vec![FastaContig {
            name: "ctg_pe".to_string(),
            seq: hap_a.clone(),
        }];
        let bins = HashMap::new();

        let ph = run_phase(&bam_path, &fasta, &bins, None, &PhaseConfig::default()).unwrap();
        assert_eq!(ph.contigs.len(), 1);
        assert_eq!(ph.contigs[0].phased_snvs, 6);
        assert_eq!(ph.contigs[0].n_blocks, 1);
        assert!((ph.contigs[0].edge_consistency - 1.0).abs() < 1e-6);

        let mut direct = 0usize;
        let mut swapped = 0usize;
        for ps in &ph.phased_snvs {
            if ps.hap_a == hap_a[ps.pos] && ps.hap_b == hap_b[ps.pos] {
                direct += 1;
            }
            if ps.hap_a == hap_b[ps.pos] && ps.hap_b == hap_a[ps.pos] {
                swapped += 1;
            }
        }
        assert_eq!(direct.max(swapped), 6);
    }

    #[test]
    fn test_popani_vs_conani_allele_shift() {
        let tmp = TempDir::new("popani_conani");
        let len = 4_000usize;
        let hap_a = make_random_genome(len, 707);
        let mut hap_b = hap_a.clone();
        let mut hap_c = hap_a.clone();

        // 40 SNV sites (1% of contig).
        for i in 0..40 {
            let p = 50 + i * 100;
            hap_b[p] = alt_base(hap_a[p]);
            hap_c[p] = alt_base_2(hap_a[p]);
        }

        let cigar = vec![((len as u32) << 4) | (CIGAR_M as u32)];
        let qual = vec![35u8; len];
        let names: Vec<String> = (0..20).map(|i| format!("r{}", i)).collect();

        // Sample 1: 60% hap_a (12 reads) + 40% hap_b (8 reads) -> consensus = hap_a, alleles = {A, B}.
        let recs1: Vec<_> = (0..20)
            .map(|i| {
                let s = if i < 12 { hap_a.as_slice() } else { hap_b.as_slice() };
                (0usize, 0usize, 0u16, 60u8, names[i].as_str(), cigar.as_slice(), s, Some(qual.as_slice()))
            })
            .collect();
        // Sample 2: 40% hap_a (8 reads) + 60% hap_b (12 reads) -> consensus = hap_b, alleles = {A, B}.
        let recs2: Vec<_> = (0..20)
            .map(|i| {
                let s = if i < 8 { hap_a.as_slice() } else { hap_b.as_slice() };
                (0usize, 0usize, 0u16, 60u8, names[i].as_str(), cigar.as_slice(), s, Some(qual.as_slice()))
            })
            .collect();
        // Sample 3: 100% hap_c (20 reads) -> zero alleles shared with Sample 1 at the 40 SNV sites!
        let recs3: Vec<_> = (0..20)
            .map(|i| {
                (0usize, 0usize, 0u16, 60u8, names[i].as_str(), cigar.as_slice(), hap_c.as_slice(), Some(qual.as_slice()))
            })
            .collect();

        let bam1 = tmp.path.join("s1.bam");
        let bam2 = tmp.path.join("s2.bam");
        let bam3 = tmp.path.join("s3.bam");
        fs::write(&bam1, build_bgzf_bam(&[("ctg1", len)], true, &recs1).unwrap()).unwrap();
        fs::write(&bam2, build_bgzf_bam(&[("ctg1", len)], true, &recs2).unwrap()).unwrap();
        fs::write(&bam3, build_bgzf_bam(&[("ctg1", len)], true, &recs3).unwrap()).unwrap();

        let fasta = vec![FastaContig {
            name: "ctg1".to_string(),
            seq: hap_a,
        }];
        let mut bins = HashMap::new();
        bins.insert("ctg1".to_string(), "bin1".to_string());

        // Compare Sample 1 vs Sample 2: conANI = 0.990 (< 1.0), popANI = 1.000!
        let cmp12 = run_compare(&bam1, &bam2, &fasta, &bins, &ProfileConfig::default()).unwrap();
        let c12 = &cmp12.contigs[0];
        assert_eq!(c12.compared_bases, len as u64);
        assert_eq!(c12.con_diffs, 40);
        assert!((c12.con_ani - 0.99).abs() < 1e-6);
        assert_eq!(c12.pop_diffs, 0);
        assert!((c12.pop_ani - 1.0).abs() < 1e-12);
        assert_eq!(c12.shared_snvs, 40);
        assert!(c12.same_strain);
        assert!(cmp12.bins[0].same_strain);

        // Compare Sample 1 vs Sample 3: both conANI and popANI drop to 0.990!
        let cmp13 = run_compare(&bam1, &bam3, &fasta, &bins, &ProfileConfig::default()).unwrap();
        let c13 = &cmp13.contigs[0];
        assert_eq!(c13.pop_diffs, 40);
        assert!((c13.pop_ani - 0.99).abs() < 1e-6);
        assert!(!c13.same_strain);
    }

    #[test]
    fn test_bgzf_bam_sam_exact_parity() {
        let tmp = TempDir::new("bam_sam_parity");
        let len = 2_000usize;
        let hap_a = make_random_genome(len, 808);
        let mut hap_b = hap_a.clone();
        for i in 0..20 {
            let p = 50 + i * 95;
            hap_b[p] = alt_base(hap_a[p]);
        }

        let qual = vec![32u8; len];
        let cigar_bin = vec![((len as u32) << 4) | (CIGAR_M as u32)];
        let cigar_str = format!("{}M", len);
        let names: Vec<String> = (0..20).map(|i| format!("read_{}", i)).collect();

        let mut bam_recs = Vec::new();
        let mut sam_recs = Vec::new();
        for i in 0..20 {
            let seq = if i < 14 { hap_a.as_slice() } else { hap_b.as_slice() };
            bam_recs.push((0usize, 0usize, 0u16, 50u8, names[i].as_str(), cigar_bin.as_slice(), seq, Some(qual.as_slice())));
            sam_recs.push((0usize, 0usize, 0u16, 50u8, names[i].as_str(), cigar_str.as_str(), seq, Some(qual.as_slice())));
        }

        let bam_path = tmp.path.join("parity.bam");
        let sam_path = tmp.path.join("parity.sam");
        fs::write(&bam_path, build_bgzf_bam(&[("ctg_p", len)], true, &bam_recs).unwrap()).unwrap();
        write_sam(&sam_path, &[("ctg_p", len)], true, &sam_recs);

        let fasta = vec![FastaContig {
            name: "ctg_p".to_string(),
            seq: hap_a,
        }];
        let mut bins = HashMap::new();
        bins.insert("ctg_p".to_string(), "bin_p".to_string());

        let prof_bam = run_profile(&bam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();
        let prof_sam = run_profile(&sam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();

        assert_eq!(prof_bam.snvs.len(), prof_sam.snvs.len());
        assert_eq!(prof_bam.contigs[0].covered_bp, prof_sam.contigs[0].covered_bp);
        assert_eq!(prof_bam.contigs[0].vaf_hist, prof_sam.contigs[0].vaf_hist);
        assert!((prof_bam.contigs[0].pi - prof_sam.contigs[0].pi).abs() < 1e-12);
        assert_eq!(prof_bam.contigs[0].strain_call, prof_sam.contigs[0].strain_call);

        let ph_bam = run_phase(&bam_path, &fasta, &bins, None, &PhaseConfig::default()).unwrap();
        let ph_sam = run_phase(&sam_path, &fasta, &bins, None, &PhaseConfig::default()).unwrap();
        assert_eq!(ph_bam.phased_snvs.len(), ph_sam.phased_snvs.len());
        assert!((ph_bam.contigs[0].read_consistency - ph_sam.contigs[0].read_consistency).abs() < 1e-12);

        let cmp_bam_sam = run_compare(&bam_path, &sam_path, &fasta, &bins, &ProfileConfig::default()).unwrap();
        assert_eq!(cmp_bam_sam.contigs[0].con_diffs, 0);
        assert_eq!(cmp_bam_sam.contigs[0].pop_diffs, 0);
        assert!((cmp_bam_sam.contigs[0].pop_ani - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_cigar_indels_softclip_qual_mapq_filters() {
        let tmp = TempDir::new("cigar_filters");
        let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(); // 40 bp
        let len = ref_seq.len();

        // Build reads with 2S + 10= + 2I + 5= + 2D + 1X (at ref pos 17) + 20=
        // Ref covered: 0..10 (10bp), 10..15 (5bp), skip 15..17 (2D), 17 (1X alt), 18..38 (20bp)
        let cigar_complex = vec![
            (2 << 4) | (CIGAR_S as u32),
            (10 << 4) | (CIGAR_EQ as u32),
            (2 << 4) | (CIGAR_I as u32),
            (5 << 4) | (CIGAR_EQ as u32),
            (2 << 4) | (CIGAR_D as u32),
            (1 << 4) | (CIGAR_X as u32),
            (20 << 4) | (CIGAR_EQ as u32),
        ];
        // Read query sequence length: 2 + 10 + 2 + 5 + 1 + 20 = 40
        let mut qseq_alt = Vec::new();
        qseq_alt.extend_from_slice(b"NN"); // 2S
        qseq_alt.extend_from_slice(&ref_seq[0..10]); // 10=
        qseq_alt.extend_from_slice(b"TT"); // 2I
        qseq_alt.extend_from_slice(&ref_seq[10..15]); // 5=
        qseq_alt.push(alt_base(ref_seq[17])); // 1X at ref pos 17
        qseq_alt.extend_from_slice(&ref_seq[18..38]); // 20=

        let mut qseq_ref = qseq_alt.clone();
        qseq_ref[19] = ref_seq[17];

        let high_q = vec![30u8; qseq_alt.len()];
        let mut low_q_at_snv = high_q.clone();
        low_q_at_snv[19] = 10; // Below min_baseq=20 at ref pos 17

        let mut recs = Vec::new();
        let names: Vec<String> = (0..30).map(|i| format!("cf_{}", i)).collect();
        // 10 high-Q ref reads + 5 high-Q alt reads -> depth 15, minor 5 (VAF 0.333) at pos 17.
        for i in 0..10 {
            recs.push((0usize, 0usize, 0u16, 40u8, names[i].as_str(), cigar_complex.as_slice(), qseq_ref.as_slice(), Some(high_q.as_slice())));
        }
        for i in 10..15 {
            recs.push((0usize, 0usize, 0u16, 40u8, names[i].as_str(), cigar_complex.as_slice(), qseq_alt.as_slice(), Some(high_q.as_slice())));
        }
        // 5 low-baseQ alt reads at pos 17 -> must be ignored at pos 17.
        for i in 15..20 {
            recs.push((0usize, 0usize, 0u16, 40u8, names[i].as_str(), cigar_complex.as_slice(), qseq_alt.as_slice(), Some(low_q_at_snv.as_slice())));
        }
        // 5 low-MAPQ reads (MAPQ=5 < 10) -> must be ignored completely.
        for i in 20..25 {
            recs.push((0usize, 0usize, 0u16, 5u8, names[i].as_str(), cigar_complex.as_slice(), qseq_alt.as_slice(), Some(high_q.as_slice())));
        }
        // 5 secondary alignments -> must be ignored completely.
        for i in 25..30 {
            recs.push((0usize, 0usize, FLAG_SECONDARY, 60u8, names[i].as_str(), cigar_complex.as_slice(), qseq_alt.as_slice(), Some(high_q.as_slice())));
        }

        let bam_path = tmp.path.join("cigar.bam");
        fs::write(&bam_path, build_bgzf_bam(&[("c1", len)], true, &recs).unwrap()).unwrap();

        let fasta = vec![FastaContig {
            name: "c1".to_string(),
            seq: ref_seq,
        }];
        let res = run_profile(&bam_path, &fasta, &HashMap::new(), &ProfileConfig::default()).unwrap();
        assert_eq!(res.snvs.len(), 1);
        let snv = &res.snvs[0];
        assert_eq!(snv.pos, 17);
        assert_eq!(snv.depth, 15);
        assert_eq!(snv.minor_count, 5);
        assert!((snv.vaf - (5.0 / 15.0)).abs() < 1e-6);
        // Deleted sites 15 and 16 have 0 depth, sites 38..40 have 0 depth -> 36 covered sites.
        assert_eq!(res.contigs[0].covered_bp, 36);
    }

    #[test]
    fn test_ont_monotonic_error_tail_clonal() {
        use crate::pileup::classify_strain;
        // Monotonically decaying low-VAF error tail typical of clonal R9.4.1 ONT alignments.
        let hist = [15000u64, 4100, 1700, 1000, 750, 500, 350, 250, 200, 150];
        let total: u64 = hist.iter().sum();
        let vaf_sum = total as f64 * 0.11;
        let vaf_sq_sum = total as f64 * (0.11 * 0.11 + 0.09 * 0.09);
        let inv_depth_sum = total as f64 / 120.0;
        let (_, _, _, n_modes, _, call) = classify_strain(
            4_700_000,
            total,
            200,
            &hist,
            vaf_sum,
            vaf_sq_sum,
            inv_depth_sum,
            2.5,
            10,
        );
        assert_eq!(n_modes, 1);
        assert_eq!(call, StrainCall::Clonal);
    }

    #[test]
    fn test_phase_three_strain_determinism_across_runs() {
        // Construct a 3-strain contig with tied conflicting edge weights so HashMap ordering
        // would produce different local optima unless adjacency and tie-breaks are deterministic.
        let tmp = TempDir::new("phase_det3");
        let len = 300usize;
        let ref_seq = make_random_genome(len, 901);
        let mut h1 = ref_seq.clone();
        let mut h2 = ref_seq.clone();
        let mut h3 = ref_seq.clone();
        let snv_positions = [30usize, 60, 90, 120, 150, 180, 210, 240];
        for (i, &p) in snv_positions.iter().enumerate() {
            let alt = alt_base(ref_seq[p]);
            // Mix 3 equal-abundance haplotypes so adjacent SNVs have tied |w| conflicts.
            match i % 3 {
                0 => {
                    h1[p] = alt;
                }
                1 => {
                    h2[p] = alt;
                }
                _ => {
                    h3[p] = alt;
                }
            }
        }

        let cigar = vec![((len as u32) << 4) | (CIGAR_M as u32)];
        let qual = vec![35u8; len];
        let mut recs = Vec::new();
        let names: Vec<String> = (0..60).map(|i| format!("r3_{i}")).collect();
        for i in 0..20 {
            recs.push((0usize, 0usize, 0u16, 60u8, names[i].as_str(), cigar.as_slice(), h1.as_slice(), Some(qual.as_slice())));
            recs.push((0usize, 0usize, 0u16, 60u8, names[20 + i].as_str(), cigar.as_slice(), h2.as_slice(), Some(qual.as_slice())));
            recs.push((0usize, 0usize, 0u16, 60u8, names[40 + i].as_str(), cigar.as_slice(), h3.as_slice(), Some(qual.as_slice())));
        }

        let bam_path = tmp.path.join("three_strain.bam");
        fs::write(&bam_path, build_bgzf_bam(&[("c1", len)], true, &recs).unwrap()).unwrap();
        let fasta = vec![FastaContig {
            name: "c1".to_string(),
            seq: ref_seq,
        }];
        let bins = HashMap::new();
        let pcfg = PhaseConfig::default();

        let first = run_phase(&bam_path, &fasta, &bins, None, &pcfg).unwrap();
        assert_eq!(first.phased_snvs.len(), snv_positions.len());
        let first_signs: Vec<i8> = first.phased_snvs.iter().map(|s| s.phase_sign).collect();
        let first_ha = first.contigs[0].hap_a_fragments;
        let first_hb = first.contigs[0].hap_b_fragments;

        for _ in 0..15 {
            let cur = run_phase(&bam_path, &fasta, &bins, None, &pcfg).unwrap();
            let cur_signs: Vec<i8> = cur.phased_snvs.iter().map(|s| s.phase_sign).collect();
            assert_eq!(cur_signs, first_signs);
            assert_eq!(cur.contigs[0].hap_a_fragments, first_ha);
            assert_eq!(cur.contigs[0].hap_b_fragments, first_hb);
        }
    }

    #[test]
    fn test_phase_rejects_duplicate_snv_rows_and_accepts_unique_table() {
        let tmp = TempDir::new("dup_snv_rows");
        let sam_path = tmp.path.join("ab.sam");
        fs::write(
            &sam_path,
            "@HD\tVN:1.6\tSO:coordinate\n\
             @SQ\tSN:c1\tLN:12\n\
             @SQ\tSN:c2\tLN:12\n\
             r\t16\tc2\t5\t60\t4M\t*\t0\t0\tNNNN\tIIII\n",
        )
        .unwrap();
        let fasta = vec![
            FastaContig {
                name: "c1".to_string(),
                seq: vec![b'N'; 12],
            },
            FastaContig {
                name: "c2".to_string(),
                seq: vec![b'N'; 12],
            },
        ];
        let bins = HashMap::new();
        let pcfg = PhaseConfig::default();

        // Five identical rows at c2:5 must be rejected rather than counting as 5 distinct SNVs.
        let dup_tsv = tmp.path.join("rows.tsv");
        let mut dup_content =
            String::from("contig\tpos\tref\tmajor\tminor\tdepth\tminor_count\tvaf\tpi\n");
        for _ in 0..5 {
            dup_content.push_str("c2\t5\tA\tA\tC\t4\t1\t0.25\t0.5\n");
        }
        fs::write(&dup_tsv, &dup_content).unwrap();

        let err = run_phase(&sam_path, &fasta, &bins, Some(&dup_tsv), &pcfg).unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("duplicate SNV position c2:5"), "{err}");

        // Distinct rows below min_snvs (1 position < default 5) succeed with 0 eligible contigs.
        let unique_tsv = tmp.path.join("unique.tsv");
        fs::write(
            &unique_tsv,
            "contig\tpos\tref\tmajor\tminor\tdepth\tminor_count\tvaf\tpi\n\
             c2\t5\tA\tA\tC\t4\t1\t0.25\t0.5\n",
        )
        .unwrap();
        let res = run_phase(&sam_path, &fasta, &bins, Some(&unique_tsv), &pcfg).unwrap();
        assert!(res.contigs.is_empty());
        assert!(res.phased_snvs.is_empty());
    }
}
