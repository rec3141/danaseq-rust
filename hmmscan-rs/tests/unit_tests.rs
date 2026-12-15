use std::io::Cursor;
use std::path::Path;

use hmmscan_rs::dp::{
    bias_filter_bits, evaluate_hit_full, evaluate_hit_full_scalar, exp_pvalue, forward_score_fast,
    forward_score_scalar, gumbel_inv_pvalue, gumbel_pvalue, msv_score, msv_score_scalar,
    segment_envelopes, viterbi_score, viterbi_score_scalar, DpWorkspace, MsvOutcome,
};
use hmmscan_rs::fasta::ProteinDb;
use hmmscan_rs::hmm::{
    load_profiles_parallel, parse_hmm_file, parse_hmm_reader, EvdStats, Profile, AA_BG,
};
use hmmscan_rs::search::{
    format_evalue, run_search, try_run_search, validate_cutoffs, write_tblout, CutoffMode,
    SearchConfig,
};

/// Builds a compact, well-formed synthetic 10-state HMMER3/f profile whose consensus is `ACDEFGHIKL`.
fn synthetic_hmm_text(name: &str, acc: &str, ga: f64, tc: f64, nc: f64) -> String {
    let mut s = String::new();
    s.push_str("HMMER3/f [3.4 | Aug 2023]\n");
    s.push_str(&format!("NAME  {}\n", name));
    s.push_str(&format!("ACC   {}\n", acc));
    s.push_str("DESC  Synthetic test motif ACDEFGHIKL\n");
    s.push_str("LENG  10\n");
    s.push_str("ALPH  amino\n");
    s.push_str(&format!("GA    {:.2} {:.2}\n", ga, ga));
    s.push_str(&format!("TC    {:.2} {:.2}\n", tc, tc));
    s.push_str(&format!("NC    {:.2} {:.2}\n", nc, nc));
    s.push_str("STATS LOCAL MSV       -6.0000  0.71000\n");
    s.push_str("STATS LOCAL VITERBI   -6.5000  0.71000\n");
    s.push_str("STATS LOCAL FORWARD   -3.5000  0.71000\n");
    s.push_str("HMM          A        C        D        E        F        G        H        I        K        L        M        N        P        Q        R        S        T        V        W        Y\n");
    s.push_str("            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n");

    let bg_neg_ln: Vec<String> = AA_BG.iter().map(|p| format!("{:.5}", -p.ln())).collect();
    let bg_line = bg_neg_ln.join("  ");
    s.push_str(&format!("  COMPO   {}\n", bg_line));
    s.push_str(&format!("          {}\n", bg_line));
    s.push_str("          0.01005  5.29832  5.29832  0.69315  0.69315  0.00000        *\n");

    for k in 1..=10usize {
        let favored = k - 1; // A, C, D, E, F, G, H, I, K, L
        let mut probs = [0.0_f64; 20];
        let mut sum = 0.0;
        for a in 0..20 {
            probs[a] = if a == favored { 0.81 } else { 0.01 };
            sum += probs[a];
        }
        let em_str: Vec<String> = probs
            .iter()
            .map(|p| format!("{:.5}", -(p / sum).ln()))
            .collect();
        s.push_str(&format!("     {:>2}   {}      {} - - -\n", k, em_str.join("  "), k));
        s.push_str(&format!("          {}\n", bg_line));
        if k < 10 {
            s.push_str("          0.02020  4.60517  4.60517  0.69315  0.69315  0.51083  0.91629\n");
        } else {
            s.push_str("          0.00000        *        *  0.69315  0.69315  0.00000        *\n");
        }
    }
    s.push_str("//\n");
    s
}

#[test]
fn parse_real_checkm_hmms() {
    let Ok(env_path) = std::env::var("DANASEQ_TEST_HMM_DB") else {
        return;
    };
    let path = Path::new(&env_path);
    if !path.exists() {
        return;
    }
    let models = parse_hmm_file(path).expect("parse domain_207.hmm");
    assert_eq!(models.len(), 207);

    let first = &models[0];
    assert_eq!(first.name, "Ribosomal_L39");
    assert_eq!(first.acc, "PF00832.15");
    assert_eq!(first.length, 43);
    assert!((first.ga.unwrap().seq - 21.60).abs() < 1e-6);
    assert!((first.tc.unwrap().seq - 21.80).abs() < 1e-6);
    assert!((first.tc.unwrap().dom - 24.60).abs() < 1e-6);
    assert!((first.nc.unwrap().seq - 20.60).abs() < 1e-6);
    assert!((first.stats_fwd.param1 - (-4.4930)).abs() < 1e-4);
    assert!((first.stats_fwd.lambda - 0.71938).abs() < 1e-5);

    // Every match emission row sums close to 1.0.
    for m in &models {
        assert!(m.length >= 20);
        let sum1: f64 = m.mat_emit[1].iter().sum();
        assert!((sum1 - 1.0).abs() < 1e-2, "model {} node 1 sum={}", m.name, sum1);
        let sum_last: f64 = m.mat_emit[m.length].iter().sum();
        assert!((sum_last - 1.0).abs() < 1e-2);
    }
}

#[test]
fn parse_real_gtdbtk_pfam_and_tigrfam_hmms() {
    let Ok(gtdb_dir) = std::env::var("GTDBTK_DATA_PATH") else {
        return;
    };
    let base = Path::new(&gtdb_dir);
    let pfam = base.join("markers/pfam/Pfam-A.hmm");
    if pfam.exists() {
        let models = parse_hmm_file(&pfam).expect("parse GTDB-Tk Pfam-A.hmm");
        assert!(!models.is_empty());
        assert!(models.iter().all(|m| m.length > 0 && !m.name.is_empty()));
    }
    let tigr = base.join("markers/tigrfam/tigrfam.hmm");
    if tigr.exists() {
        let models = parse_hmm_file(&tigr).expect("parse GTDB-Tk tigrfam.hmm");
        assert!(!models.is_empty());
        assert!(models.iter().all(|m| m.length > 0 && !m.name.is_empty()));
    }
}

#[test]
fn msv_viterbi_forward_mathematical_consistency() {
    let hmm_txt = synthetic_hmm_text("SynMotif", "SYN0001", 10.0, 15.0, 8.0);
    let models = parse_hmm_reader(Cursor::new(hmm_txt.as_bytes())).unwrap();
    let prof = Profile::from_model(&models[0], 0);

    let faa = ">exact_hit perfect match\nMMMMACDEFGHIKLMMMM\n\
               >gapped_hit single insert and delete\nMMMMACDEWFGHKLMMMM\n\
               >two_domains tandem repeat\nMMACDEFGHIKLMMMMMMACDEFGHIKLMM\n\
               >decoy unrelated\nWWWWWWWWWWWWWWWWWWWWW\n";
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();
    let mut ws = DpWorkspace::new(prof.length);

    for idx in 0..db.len() {
        let seq = db.seq(idx);
        let msv_sc = msv_score_scalar(&prof, seq, &mut ws);
        let msv_simd = msv_score(&prof, seq, &mut ws, 1e9);
        if let MsvOutcome::Score(simd_val) = msv_simd {
            assert!(
                (simd_val - msv_sc).abs() <= 1.2,
                "seq {} MSV SIMD={} vs scalar={}",
                db.id(idx),
                simd_val,
                msv_sc
            );
        }

        let vit_sc = viterbi_score_scalar(&prof, seq, &mut ws);
        let vit_simd = viterbi_score(&prof, seq, &mut ws);
        assert!(
            (vit_simd - vit_sc).abs() < 1e-3,
            "seq {} Viterbi SIMD={} vs scalar={}",
            db.id(idx),
            vit_simd,
            vit_sc
        );

        let fwd_sc = forward_score_fast(&prof, seq, &mut ws);
        assert!(
            fwd_sc >= vit_sc - 1e-2,
            "Forward ({}) must be >= Viterbi ({}) for {}",
            fwd_sc,
            vit_sc,
            db.id(idx)
        );
    }

    // Homologous hits score far higher than decoy, and tandem 2-domain scores higher than 1-domain.
    let s_exact = forward_score_fast(&prof, db.seq(0), &mut ws);
    let s_gap = forward_score_fast(&prof, db.seq(1), &mut ws);
    let s_two = forward_score_fast(&prof, db.seq(2), &mut ws);
    let s_decoy = forward_score_fast(&prof, db.seq(3), &mut ws);
    assert!(s_exact > 20.0);
    assert!(s_gap > 10.0 && s_gap < s_exact);
    assert!(s_two > s_exact + 15.0);
    assert!(s_decoy < 0.0);

    // Tandem 2-domain sequence has expected domain count ~2.0.
    let eval_two = evaluate_hit_full(&prof, db.seq(2), db.len(), false, Some(10.0), &mut ws);
    assert!(eval_two.exp_dom > 1.7, "expected ~2 domains, got {}", eval_two.exp_dom);
    assert!(eval_two.dom_score < eval_two.seq_score);
}

#[test]
fn simd_matches_scalar_on_real_hmm_various_lengths() {
    let Ok(env_path) = std::env::var("DANASEQ_TEST_HMM_DB") else {
        return;
    };
    let path = Path::new(&env_path);
    if !path.exists() {
        return;
    }
    let models = parse_hmm_file(path).unwrap();
    // Pick models with non-multiple-of-32/8 lengths: LENG 43, 77, 121, 414.
    let test_seq = b"MKALIVLGLVLLSVTVQGKVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRDVRQYVQGCGV";
    let faa = format!(">test_prot\n{}\n", std::str::from_utf8(test_seq).unwrap());
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();
    let seq = db.seq(0);

    for m_idx in [0usize, 1, 2, 3] {
        let prof = Profile::from_model(&models[m_idx], m_idx);
        let mut ws = DpWorkspace::new(prof.length);

        let vit_scalar = viterbi_score_scalar(&prof, seq, &mut ws);
        let vit_simd = viterbi_score(&prof, seq, &mut ws);
        assert!(
            (vit_simd - vit_scalar).abs() < 1e-3,
            "model {} (M={}): vit_simd={} vs vit_scalar={}",
            prof.name,
            prof.length,
            vit_simd,
            vit_scalar
        );

        let fwd_simd = forward_score_fast(&prof, seq, &mut ws);
        let fwd_scalar = forward_score_scalar(&prof, seq, &mut ws);
        assert!(
            (fwd_simd - fwd_scalar).abs() < 0.05,
            "model {} (M={}): fwd_simd={} vs fwd_scalar={}",
            prof.name,
            prof.length,
            fwd_simd,
            fwd_scalar
        );
        assert!(
            fwd_simd >= vit_scalar - 1e-2,
            "model {}: fwd={} < vit={}",
            prof.name,
            fwd_simd,
            vit_scalar
        );

        let msv_s = msv_score_scalar(&prof, seq, &mut ws);
        if let MsvOutcome::Score(msv_v) = msv_score(&prof, seq, &mut ws, 1e9) {
            assert!(
                (msv_v - msv_s).abs() <= 1.5,
                "model {} (M={}): msv_simd={} vs msv_scalar={}",
                prof.name,
                prof.length,
                msv_v,
                msv_s
            );
        }
    }
}

#[test]
fn cut_nc_ga_tc_and_evalue_filtering() {
    let hmm_txt = format!(
        "{}{}",
        synthetic_hmm_text("MotifA", "ACC001", 20.0, 28.0, 12.0),
        synthetic_hmm_text("MotifB", "ACC002", 50.0, 60.0, 45.0),
    );
    let models = parse_hmm_reader(Cursor::new(hmm_txt.as_bytes())).unwrap();
    let profiles: Vec<Profile> = models
        .iter()
        .enumerate()
        .map(|(i, m)| Profile::from_model(m, i))
        .collect();

    let faa = ">hit_strong\nMMMMACDEFGHIKLMMMM\n\
               >hit_medium\nMMMMACDEFGHMMMMMMM\n\
               >decoy\nPPPPPPPPPPPPPPPPPP\n";
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();

    // Strong hit (~32 bits) passes TC(28) on MotifA, fails NC(45) on MotifB.
    let mut cfg = SearchConfig {
        cutoff: CutoffMode::CutTc,
        max_mode: true,
        use_bias: false,
        threads: 1,
        ..Default::default()
    };
    let res_tc = run_search(&profiles, &db, &cfg);
    assert_eq!(res_tc.hits.len(), 1);
    assert_eq!(db.id(res_tc.hits[0].target_idx), "hit_strong");
    assert_eq!(profiles[res_tc.hits[0].model_idx].name, "MotifA");

    // Lowering to NC(12) admits both strong and medium hits on MotifA.
    cfg.cutoff = CutoffMode::CutNc;
    let res_nc = run_search(&profiles, &db, &cfg);
    assert_eq!(res_nc.hits.len(), 2);

    // GA(20) admits hits >= 20 bits.
    cfg.cutoff = CutoffMode::CutGa;
    let res_ga = run_search(&profiles, &db, &cfg);
    assert!(res_ga.hits.len() >= 1 && res_ga.hits.len() <= 2);

    // Tight E-value admits strong hit only.
    cfg.cutoff = CutoffMode::Evalue(1e-8);
    let res_e = run_search(&profiles, &db, &cfg);
    assert!(res_e.hits.iter().all(|h| h.eval.seq_evalue <= 1e-8));
    assert!(res_e.hits.len() >= 2); // strong hit matches both MotifA and MotifB by E-value
}

#[test]
fn tblout_exact_19_column_format_and_parallel_determinism() {
    let hmm_txt = format!(
        "{}{}{}{}",
        synthetic_hmm_text("M1", "PF00001.1", 10.0, 10.0, 10.0),
        synthetic_hmm_text("M2", "PF00002.1", 10.0, 10.0, 10.0),
        synthetic_hmm_text("M3", "PF00003.1", 10.0, 10.0, 10.0),
        synthetic_hmm_text("M4", "PF00004.1", 10.0, 10.0, 10.0),
    );
    let models = parse_hmm_reader(Cursor::new(hmm_txt.as_bytes())).unwrap();
    let profiles: Vec<Profile> = models
        .iter()
        .enumerate()
        .map(|(i, m)| Profile::from_model(m, i))
        .collect();

    let mut faa = String::new();
    for i in 0..40 {
        if i % 5 == 0 {
            faa.push_str(&format!(">prot_{:03} hypothetical protein {}\nMMACDEFGHIKLMM\n", i, i));
        } else {
            faa.push_str(&format!(">prot_{:03} decoy\nGGGGGGGGGGGGGG\n", i));
        }
    }
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();

    let run_with_threads = |threads: usize| -> String {
        let cfg = SearchConfig {
            cutoff: CutoffMode::CutTc,
            threads,
            ..Default::default()
        };
        let res = run_search(&profiles, &db, &cfg);
        let mut buf = Vec::new();
        write_tblout(&mut buf, &profiles, &db, &res.hits, "q.hmm", "t.faa").unwrap();
        String::from_utf8(buf).unwrap()
    };

    let t1 = run_with_threads(1);
    let t2 = run_with_threads(2);
    let t4 = run_with_threads(4);
    assert_eq!(t1, t2, "1-thread vs 2-thread tblout must be byte-identical");
    assert_eq!(t1, t4, "1-thread vs 4-thread tblout must be byte-identical");

    // Verify exact 19-column layout on every non-comment data line.
    let data_lines: Vec<&str> = t1
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .collect();
    assert_eq!(data_lines.len(), 4 * 8);
    for line in data_lines {
        let cols: Vec<&str> = line.split_whitespace().collect();
        assert!(cols.len() >= 19, "expected >=19 whitespace fields: {}", line);
        assert_eq!(cols[1], "-");
        assert!(cols[3].starts_with("PF0000"));
        assert!(cols[4].parse::<f64>().is_ok(), "col5 E-value: {}", cols[4]);
        assert!(cols[5].parse::<f64>().is_ok(), "col6 score: {}", cols[5]);
        assert!(cols[6].parse::<f64>().is_ok(), "col7 bias: {}", cols[6]);
        assert!(cols[7].parse::<f64>().is_ok(), "col8 dom E-value: {}", cols[7]);
        assert!(cols[8].parse::<f64>().is_ok(), "col9 dom score: {}", cols[8]);
        assert!(cols[9].parse::<f64>().is_ok(), "col10 dom bias: {}", cols[9]);
        assert!(cols[10].parse::<f64>().is_ok(), "col11 exp: {}", cols[10]);
        for c in 11..18 {
            assert!(cols[c].parse::<u32>().is_ok(), "col{} int: {}", c + 1, cols[c]);
        }
    }
}

#[test]
fn evd_and_evalue_formatting_roundtrip() {
    let stats = EvdStats {
        param1: -8.9932,
        lambda: 0.71861,
    };
    for &p in &[0.5, 0.02, 0.001, 1e-5] {
        let sc = gumbel_inv_pvalue(p, stats);
        let p_back = gumbel_pvalue(sc, stats);
        assert!((p_back - p).abs() / p < 1e-6, "p={} -> sc={} -> {}", p, sc, p_back);
    }

    let fwd_stats = EvdStats {
        param1: -4.0129,
        lambda: 0.71861,
    };
    let e = 128085.0 * exp_pvalue(122.2, fwd_stats);
    assert!((e - 5.25e-35).abs() / 5.25e-35 < 0.02, "e={}", e);
    assert_eq!(format_evalue(5.3e-35), "5.3e-35");
    assert_eq!(format_evalue(0.0), "0");
}

/// Minimal RFC 1952 + RFC 1951 stored-block gzip encoder for self-contained multi-member tests.
fn gzip_stored_member(data: &[u8]) -> Vec<u8> {
    assert!(data.len() <= 65535);
    let mut crc: u32 = 0xffff_ffff;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            crc = if (crc & 1) != 0 { (crc >> 1) ^ 0xedb8_8320 } else { crc >> 1 };
        }
    }
    crc = !crc;
    let len = data.len() as u16;
    let nlen = !len;

    let mut out = Vec::with_capacity(data.len() + 23);
    out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0xff]); // gzip header
    out.push(0x01); // BFINAL=1, BTYPE=00 (stored)
    out.extend_from_slice(&len.to_le_bytes());
    out.extend_from_slice(&nlen.to_le_bytes());
    out.extend_from_slice(data);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

#[test]
fn gzip_multi_member_fasta_and_hmm_reading() {
    use hmmscan_rs::zlib::GzReader;

    let faa_part1 = b">p1 first protein\nMMACDEFGHIKLMM\n";
    let faa_part2 = b">p2 second protein\nWWWWWWWWWWWWWW\n";
    let mut gz_faa = gzip_stored_member(faa_part1);
    gz_faa.extend_from_slice(&gzip_stored_member(faa_part2));

    let db = ProteinDb::from_reader(GzReader::new(Cursor::new(gz_faa)).unwrap()).unwrap();
    assert_eq!(db.len(), 2);
    assert_eq!(db.id(0), "p1");
    assert_eq!(db.desc(0), "first protein");
    assert_eq!(db.id(1), "p2");

    let hmm_txt = synthetic_hmm_text("GzModel", "GZ0001", 10.0, 15.0, 8.0);
    let gz_hmm = gzip_stored_member(hmm_txt.as_bytes());
    let models = parse_hmm_reader(GzReader::new(Cursor::new(gz_hmm)).unwrap()).unwrap();
    assert_eq!(models.len(), 1);
    assert_eq!(models[0].name, "GzModel");
    assert_eq!(models[0].acc, "GZ0001");
}

#[test]
fn format_evalue_hmmer_2g_precision_and_no_zero_truncation() {
    let cases = [
        (0.0, "0"),
        (1e-50, "1e-50"),
        (5.3e-35, "5.3e-35"),
        (9.9e-5, "9.9e-05"),
        (1e-4, "0.0001"),
        (0.00045, "0.00045"),
        (0.0012, "0.0012"),
        (0.0049, "0.0049"),
        (0.005, "0.005"),
        (0.05, "0.05"),
        (0.12, "0.12"),
        (1.0, "1"),
        (1.2, "1.2"),
        (1.234, "1.2"),
        (10.0, "10"),
        (12.3, "12"),
        (99.4, "99"),
        (99.9, "1e+02"),
        (100.0, "1e+02"),
        (120.0, "1.2e+02"),
        (f64::INFINITY, "inf"),
        (f64::NAN, "nan"),
    ];
    for &(val, expected) in &cases {
        let got = format_evalue(val);
        assert_eq!(got, expected, "format_evalue({:?}) = {:?}", val, got);
        if val > 0.0 && val.is_finite() {
            assert_ne!(got, "0", "positive E-value {:?} must never format as \"0\"", val);
        }
    }
}

#[test]
fn f3_forward_pvalue_filter_rejects_weak_hits_unless_max_mode() {
    let hmm_txt = synthetic_hmm_text("SynMotif", "SYN0001", 10.0, 15.0, 8.0);
    let models = parse_hmm_reader(Cursor::new(hmm_txt.as_bytes())).unwrap();
    let profiles = vec![Profile::from_model(&models[0], 0)];

    // Partial motif hit yields a marginal Forward P-value above F3 (1e-5) but E-value well below 10.0.
    let faa = ">weak_partial\nMMMMACDEMMMMMMMMMM\n>strong_exact\nMMMMACDEFGHIKLMMMM\n";
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();

    // Confirm the weak sequence actually lies in the (F3, 10.0 / N) P-value window.
    let mut ws = DpWorkspace::new(profiles[0].length);
    let weak_fwd = forward_score_fast(&profiles[0], db.seq(0), &mut ws);
    let weak_p = exp_pvalue(weak_fwd, profiles[0].stats_fwd);
    assert!(
        weak_p > 1e-5 && (db.len() as f64) * weak_p < 10.0,
        "weak_partial must have F3 < P < 10/N (got fwd={}, p={})",
        weak_fwd,
        weak_p
    );

    // With F1=1.0, F2=1.0 (open prefilters) and F3=1e-5, F3 alone rejects weak_partial.
    let cfg_f3 = SearchConfig {
        cutoff: CutoffMode::Evalue(10.0),
        f1: 1.0,
        f2: 1.0,
        f3: 1e-5,
        max_mode: false,
        use_bias: false,
        threads: 1,
        ..Default::default()
    };
    let res_f3 = run_search(&profiles, &db, &cfg_f3);
    assert_eq!(res_f3.hits.len(), 1, "F3 must filter weak_partial");
    assert_eq!(db.id(res_f3.hits[0].target_idx), "strong_exact");
    assert_eq!(res_f3.stats.passed_fwd, 1);

    // In --max mode, F3 is bypassed and both hits pass E <= 10.0.
    let cfg_max = SearchConfig {
        max_mode: true,
        ..cfg_f3
    };
    let res_max = run_search(&profiles, &db, &cfg_max);
    assert_eq!(res_max.hits.len(), 2, "--max must bypass F3 and retain weak_partial");
}

#[test]
fn segment_envelopes_skips_j_state_residues_without_single_residue_explosion() {
    // Two real domains (positions 2..=6 and 15..=19) separated by an inter-domain J-state
    // stretch (positions 7..=14) where both p_align >= 0.35 and p_j >= 0.35.
    let l = 20usize;
    let mut p_align = vec![0.0_f32; l + 1];
    let mut p_j = vec![0.0_f32; l + 1];
    for pos in 2..=6 {
        p_align[pos] = 0.85;
        p_j[pos] = 0.05;
    }
    for pos in 7..=14 {
        p_align[pos] = 0.45;
        p_j[pos] = 0.55;
    }
    for pos in 15..=19 {
        p_align[pos] = 0.90;
        p_j[pos] = 0.02;
    }

    let envs = segment_envelopes(&p_align, &p_j, l);
    assert_eq!(
        envs,
        vec![(2, 6), (15, 19)],
        "J-state residues must not spawn 1-residue envelopes"
    );

    // Stretch where every residue has p_align >= 0.35 && p_j >= 0.35 falls back to a single (1, l) envelope.
    let all_hi_align = vec![0.5_f32; l + 1];
    let all_hi_j = vec![0.5_f32; l + 1];
    assert_eq!(segment_envelopes(&all_hi_align, &all_hi_j, l), vec![(1, l)]);
}

/// Builds a valid HMMER3/f 30-state K/R-enriched HMM with deliberately skewed insert emissions
/// to verify zero insert log-odds (#15), 2-state bias filtering (#6), and hmmsearch parity (#23).
fn synthetic_biased_hmm_text(name: &str, acc: &str, ga: f64, tc: f64) -> (String, String) {
    const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let m = 30usize;
    // Realistic K/R-enriched motif (~50% K/R + diverse conserved anchors) so it carries
    // genuine compositional bias (~10-15 bits) while remaining a strong homolog above GA.
    let cons_indices: [usize; 30] = [
        8, 14, 0, 8, 9, 14, 2, 8, 5, 14,
        17, 8, 12, 14, 15, 8, 3, 14, 7, 8,
        16, 14, 4, 8, 11, 14, 19, 8, 13, 14,
    ];
    let consensus: String = cons_indices.iter().map(|&idx| AA[idx] as char).collect();

    let mut compo = [0.0_f64; 20];
    let mut rows = Vec::with_capacity(m);
    for &fav in &cons_indices {
        let mut probs = [0.0_f64; 20];
        let mut sum = 0.0;
        for a in 0..20 {
            // Keep off-consensus emissions proportional to background so mismatched residues
            // never outscore a true insert state.
            probs[a] = if a == fav { 0.80 } else { 0.20 * AA_BG[a] };
            sum += probs[a];
        }
        for a in 0..20 {
            probs[a] /= sum;
            compo[a] += probs[a] / (m as f64);
        }
        rows.push(probs);
    }

    // Deliberately skewed insert emissions (strongly favoring W = idx 18) to verify they are ignored.
    let mut skewed_ins = [0.005_f64; 20];
    skewed_ins[18] = 0.905;
    let ins_sum: f64 = skewed_ins.iter().sum();
    let skewed_ins_line: String = skewed_ins
        .iter()
        .map(|p| format!("{:.5}", -(p / ins_sum).ln()))
        .collect::<Vec<_>>()
        .join("  ");
    let compo_line: String = compo
        .iter()
        .map(|p| format!("{:.5}", -p.ln()))
        .collect::<Vec<_>>()
        .join("  ");

    let mut s = String::new();
    s.push_str("HMMER3/f [3.4 | Aug 2023]\n");
    s.push_str(&format!("NAME  {}\n", name));
    s.push_str(&format!("ACC   {}\n", acc));
    s.push_str("DESC  Synthetic K/R-biased motif for bias and insert-score tests\n");
    s.push_str(&format!("LENG  {}\n", m));
    s.push_str("ALPH  amino\n");
    s.push_str("RF    no\n");
    s.push_str("MM    no\n");
    s.push_str("CONS  yes\n");
    s.push_str("CS    no\n");
    s.push_str("MAP   yes\n");
    s.push_str(&format!("GA    {:.2} {:.2}\n", ga, ga));
    s.push_str(&format!("TC    {:.2} {:.2}\n", tc, tc));
    s.push_str(&format!("NC    {:.2} {:.2}\n", ga - 2.0, ga - 2.0));
    s.push_str("STATS LOCAL MSV       -7.5000  0.71500\n");
    s.push_str("STATS LOCAL VITERBI   -7.8000  0.71500\n");
    s.push_str("STATS LOCAL FORWARD   -4.5000  0.71500\n");
    s.push_str("HMM          A        C        D        E        F        G        H        I        K        L        M        N        P        Q        R        S        T        V        W        Y\n");
    s.push_str("            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n");
    s.push_str(&format!("  COMPO   {}\n", compo_line));
    s.push_str(&format!("          {}\n", skewed_ins_line));
    s.push_str("          0.01005  5.29832  5.29832  0.69315  0.69315  0.00000        *\n");

    for (idx, probs) in rows.iter().enumerate() {
        let k = idx + 1;
        let cons_ch = AA[cons_indices[idx]] as char;
        let em_str: Vec<String> = probs.iter().map(|p| format!("{:.5}", -p.ln())).collect();
        s.push_str(&format!("     {:>2}   {}      {} {} - - -\n", k, em_str.join("  "), k, cons_ch));
        s.push_str(&format!("          {}\n", skewed_ins_line));
        if k < m {
            s.push_str("          0.02020  4.60517  4.60517  0.69315  0.69315  0.51083  0.91629\n");
        } else {
            s.push_str("          0.00000        *        *  0.69315  0.69315  0.00000        *\n");
        }
    }
    s.push_str("//\n");
    (s, consensus)
}

#[test]
fn insert_emissions_are_hardwired_to_zero_log_odds() {
    let (hmm_txt, cons) = synthetic_biased_hmm_text("SkewIns", "SI0001", 25.0, 30.0);
    let models = parse_hmm_reader(Cursor::new(hmm_txt.as_bytes())).unwrap();
    let prof = Profile::from_model(&models[0], 0);
    let stride = prof.length + 1;

    // Every insert log-odds entry must be 0.0 and odds ratio 1.0 (matching HMMER3 modelconfig.c).
    for a in 0..=20 {
        for k in 1..=prof.length {
            assert_eq!(prof.ei_lod[a * stride + k], 0.0, "non-zero ei_lod at a={}, k={}", a, k);
            assert_eq!(prof.ei_ratio[a * stride + k], 1.0, "non-unit ei_ratio at a={}, k={}", a, k);
        }
    }

    // Inserting W vs C (neither occurs at the consensus boundary) must yield identical Viterbi
    // and Forward scores even though the raw HMM file has heavily W-skewed insert emissions.
    let seq_w = format!("{}WWW{}", &cons[..15], &cons[15..]);
    let seq_c = format!("{}CCC{}", &cons[..15], &cons[15..]);
    let faa = format!(">ins_w\n{}\n>ins_c\n{}\n", seq_w, seq_c);
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();
    let mut ws = DpWorkspace::new(prof.length);

    let vit_w = viterbi_score(&prof, db.seq(0), &mut ws);
    let vit_c = viterbi_score(&prof, db.seq(1), &mut ws);
    let fwd_w = forward_score_fast(&prof, db.seq(0), &mut ws);
    let fwd_c = forward_score_fast(&prof, db.seq(1), &mut ws);
    assert!(
        (vit_w - vit_c).abs() < 1e-4,
        "Viterbi must be invariant to inserted residue identity: W={} vs C={}",
        vit_w,
        vit_c
    );
    assert!(
        (fwd_w - fwd_c).abs() < 1e-2,
        "Forward must be invariant to inserted residue identity: W={} vs C={}",
        fwd_w,
        fwd_c
    );
}

#[test]
fn two_state_bias_filter_and_envelope_null2_preserve_ga_hits_and_domain_consistency() {
    // 1. Neutral COMPO == AA_BG yields exactly 0.0 bias filter score.
    let neutral_txt = synthetic_hmm_text("Neutral", "NEU001", 15.0, 20.0, 10.0);
    let neutral_models = parse_hmm_reader(Cursor::new(neutral_txt.as_bytes())).unwrap();
    let neutral_prof = Profile::from_model(&neutral_models[0], 0);
    let neutral_db = ProteinDb::from_reader(Cursor::new(b">p\nACDEFGHIKLMNPQRSTVWY\n".as_slice())).unwrap();
    assert!(
        bias_filter_bits(&neutral_prof, neutral_db.seq(0)).abs() < 1e-9,
        "neutral COMPO must yield 0.0 bias"
    );

    // 2. K/R-biased model: bias filter increases monotonically with biased runs,
    //    and a true high-bias homolog passes --cut_ga under default bias filtering.
    let (biased_txt, cons) = synthetic_biased_hmm_text("BiasedKR", "BKR001", 40.0, 50.0);
    let models = parse_hmm_reader(Cursor::new(biased_txt.as_bytes())).unwrap();
    let profiles = vec![Profile::from_model(&models[0], 0)];
    let prof = &profiles[0];

    let exact = cons.clone();
    let flanked = format!("{}{}{}", "M".repeat(40), cons, "G".repeat(40));
    let tandem = format!("{}{}{}{}{}", "A".repeat(15), cons, "G".repeat(25), cons, "S".repeat(15));
    let poly_k_short = format!("{}{}{}", "A".repeat(20), "K".repeat(15), "A".repeat(20));
    let poly_k_long = format!("{}{}{}", "A".repeat(20), "K".repeat(35), "A".repeat(20));
    let decoy = "DDDDDDDDDDDDDDDDDDDDDDDDDDDDDD".to_string();

    let faa = format!(
        ">exact\n{}\n>flanked\n{}\n>tandem\n{}\n>poly_k_short\n{}\n>poly_k_long\n{}\n>decoy\n{}\n",
        exact, flanked, tandem, poly_k_short, poly_k_long, decoy
    );
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();

    let b_short = bias_filter_bits(prof, db.seq(3));
    let b_long = bias_filter_bits(prof, db.seq(4));
    let b_decoy = bias_filter_bits(prof, db.seq(5));
    assert!(b_long > b_short && b_short > 0.0, "bias must grow with K-run length: short={} long={}", b_short, b_long);
    assert_eq!(b_decoy, 0.0, "anti-biased decoy must have 0.0 bias");

    // Default search with --cut_ga and bias enabled must retain exact, flanked, and tandem,
    // and reject pure biased homopolymers and decoys.
    let cfg_ga = SearchConfig {
        cutoff: CutoffMode::CutGa,
        use_bias: true,
        max_mode: false,
        threads: 1,
        ..Default::default()
    };
    let res = run_search(&profiles, &db, &cfg_ga);
    let hit_ids: Vec<&str> = res.hits.iter().map(|h| db.id(h.target_idx)).collect();
    assert!(hit_ids.contains(&"exact"), "GA search must keep exact biased homolog: {:?}", hit_ids);
    assert!(hit_ids.contains(&"flanked"), "GA search must keep flanked biased homolog: {:?}", hit_ids);
    assert!(hit_ids.contains(&"tandem"), "GA search must keep tandem biased homolog: {:?}", hit_ids);
    assert!(!hit_ids.contains(&"poly_k_short"), "pure K-run must not pass GA: {:?}", hit_ids);
    assert!(!hit_ids.contains(&"poly_k_long"), "pure K-run must not pass GA: {:?}", hit_ids);
    assert!(!hit_ids.contains(&"decoy"), "decoy must not pass GA: {:?}", hit_ids);

    // Check full-length null1 domain score consistency and envelope-local Null2 invariants:
    // - dom_score <= seq_score + 0.05 on every hit
    // - flanked has lower dom_score than exact (due to full-length L null1 normalization)
    // - flanked has nearly identical bias to exact (envelope-local Null2 ignores flanks)
    // - tandem has dom == 2, dom_score < seq_score, and seq_bias > dom_bias
    let mut ws = DpWorkspace::new(prof.length);
    let ev_exact = evaluate_hit_full(prof, db.seq(0), db.len(), true, Some(40.0), &mut ws);
    let ev_flank = evaluate_hit_full(prof, db.seq(1), db.len(), true, Some(40.0), &mut ws);
    let ev_tandem = evaluate_hit_full(prof, db.seq(2), db.len(), true, Some(40.0), &mut ws);

    assert!(ev_exact.dom_score <= ev_exact.seq_score + 0.05);
    assert!(ev_flank.dom_score <= ev_flank.seq_score + 0.05);
    assert!(
        ev_flank.dom_score < ev_exact.dom_score,
        "flanked domain score ({:.2}) must be below exact ({:.2}) under full-length null1",
        ev_flank.dom_score,
        ev_exact.dom_score
    );
    assert!(
        (ev_flank.dom_bias - ev_exact.dom_bias).abs() < 1.0,
        "envelope-local Null2 bias must be stable across flanking noise: exact={:.2} flanked={:.2}",
        ev_exact.dom_bias,
        ev_flank.dom_bias
    );
    assert_eq!(ev_tandem.dom, 2, "tandem repeat must segment into 2 domains");
    assert!(ev_tandem.dom_score < ev_tandem.seq_score);
    assert!(
        ev_tandem.seq_bias > ev_tandem.dom_bias + 1.0,
        "tandem seq_bias ({:.2}) must exceed single-domain dom_bias ({:.2})",
        ev_tandem.seq_bias,
        ev_tandem.dom_bias
    );
}

#[test]
fn parity_against_system_hmmsearch_when_available() {
    use std::process::Command;

    if Command::new("hmmsearch").arg("-h").output().is_err() {
        return;
    }

    let (hmm_txt, cons) = synthetic_biased_hmm_text("ParityKR", "PAR001", 35.0, 45.0);
    let faa_txt = format!(
        ">exact\n{}\n\
         >flanked\n{}{}{}\n\
         >gapped\n{}WWWWW{}\n\
         >tandem\n{}{}{}{}{}\n\
         >decoy\nPPPPPPPPPPPPPPPPPPPPPPPPPPPPPP\n",
        cons,
        "M".repeat(40),
        cons,
        "G".repeat(40),
        &cons[..15],
        &cons[15..],
        "A".repeat(15),
        cons,
        "G".repeat(25),
        cons,
        "S".repeat(15),
    );

    let dir = std::env::temp_dir().join(format!("hmmscan_parity_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let hmm_path = dir.join("model.hmm");
    let faa_path = dir.join("prots.faa");
    let tbl_path = dir.join("hmmsearch.tbl");
    std::fs::write(&hmm_path, &hmm_txt).unwrap();
    std::fs::write(&faa_path, &faa_txt).unwrap();

    let output = Command::new("hmmsearch")
        .args(["--cpu", "1", "--cut_ga", "--tblout"])
        .arg(&tbl_path)
        .arg(&hmm_path)
        .arg(&faa_path)
        .output()
        .expect("run hmmsearch");
    assert!(
        output.status.success(),
        "hmmsearch failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let mut ref_hits: std::collections::HashMap<String, (f64, f64, f64, f64, u32)> =
        std::collections::HashMap::new();
    for line in std::fs::read_to_string(&tbl_path).unwrap().lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split_whitespace().collect();
        ref_hits.insert(
            c[0].to_string(),
            (
                c[5].parse().unwrap(),
                c[6].parse().unwrap(),
                c[8].parse().unwrap(),
                c[9].parse().unwrap(),
                c[15].parse().unwrap(),
            ),
        );
    }
    let _ = std::fs::remove_dir_all(&dir);

    let models = parse_hmm_reader(Cursor::new(hmm_txt.as_bytes())).unwrap();
    let profiles = vec![Profile::from_model(&models[0], 0)];
    let db = ProteinDb::from_reader(Cursor::new(faa_txt.as_bytes())).unwrap();
    let cfg = SearchConfig {
        cutoff: CutoffMode::CutGa,
        threads: 1,
        ..Default::default()
    };
    let res = run_search(&profiles, &db, &cfg);

    assert_eq!(
        res.hits.len(),
        ref_hits.len(),
        "hit count mismatch vs hmmsearch: rs={} ref={}",
        res.hits.len(),
        ref_hits.len()
    );
    for h in &res.hits {
        let id = db.id(h.target_idx);
        let &(ref_sc, ref_bias, ref_dsc, ref_dbias, ref_dom) =
            ref_hits.get(id).expect("hit must exist in hmmsearch output");
        assert!(
            (h.eval.seq_score - ref_sc).abs() <= 3.0,
            "{} seq_score rs={:.2} vs hmmsearch={:.2}",
            id,
            h.eval.seq_score,
            ref_sc
        );
        assert!(
            (h.eval.seq_bias - ref_bias).abs() <= 3.0,
            "{} seq_bias rs={:.2} vs hmmsearch={:.2}",
            id,
            h.eval.seq_bias,
            ref_bias
        );
        assert!(
            (h.eval.dom_score - ref_dsc).abs() <= 3.0,
            "{} dom_score rs={:.2} vs hmmsearch={:.2}",
            id,
            h.eval.dom_score,
            ref_dsc
        );
        assert!(
            (h.eval.dom_bias - ref_dbias).abs() <= 3.0,
            "{} dom_bias rs={:.2} vs hmmsearch={:.2}",
            id,
            h.eval.dom_bias,
            ref_dbias
        );
        assert_eq!(
            h.eval.dom, ref_dom,
            "{} dom count rs={} vs hmmsearch={}",
            id, h.eval.dom, ref_dom
        );
    }
}

#[test]
fn validate_cutoffs_rejects_missing_ga_tc_nc_instead_of_evalue_fallback() {
    let with_cutoffs = synthetic_hmm_text("WithCuts", "PF00001.1", 20.0, 25.0, 15.0);
    let without_ga: String = with_cutoffs
        .lines()
        .filter(|l| !l.starts_with("GA "))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let without_tc: String = with_cutoffs
        .lines()
        .filter(|l| !l.starts_with("TC "))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let without_nc: String = with_cutoffs
        .lines()
        .filter(|l| !l.starts_with("NC "))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";

    let db = ProteinDb::from_reader(Cursor::new(b">p1\nMMMMACDEFGHIKLMMMM\n".as_slice())).unwrap();

    for (mode, txt, expected_label) in [
        (CutoffMode::CutGa, without_ga, "GA"),
        (CutoffMode::CutTc, without_tc, "TC"),
        (CutoffMode::CutNc, without_nc, "NC"),
    ] {
        let combined = format!("{}{}", with_cutoffs, txt.replace("WithCuts", "NoCutModel"));
        let models = parse_hmm_reader(Cursor::new(combined.as_bytes())).unwrap();
        let profiles: Vec<Profile> = models
            .iter()
            .enumerate()
            .map(|(i, m)| Profile::from_model(m, i))
            .collect();
        let cfg = SearchConfig {
            cutoff: mode,
            ..Default::default()
        };
        let err = validate_cutoffs(&profiles, &cfg).unwrap_err();
        assert!(
            err.contains(expected_label) && err.contains("NoCutModel"),
            "unexpected error: {}",
            err
        );
        assert!(try_run_search(&profiles, &db, &cfg).is_err());

        // E-value and Score cutoffs do not require model GA/TC/NC headers.
        let cfg_e = SearchConfig {
            cutoff: CutoffMode::Evalue(1e-3),
            ..Default::default()
        };
        assert!(validate_cutoffs(&profiles, &cfg_e).is_ok());
        let cfg_t = SearchConfig {
            cutoff: CutoffMode::Score(15.0),
            ..Default::default()
        };
        assert!(validate_cutoffs(&profiles, &cfg_t).is_ok());
    }
}

#[test]
fn cli_rejects_conflicting_cutoff_flags_and_missing_model_cutoffs() {
    use std::process::Command;

    let dir = std::env::temp_dir().join(format!("hmmscan_cli_cutoffs_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let hmm_full = synthetic_hmm_text("ModelFull", "PF00001.1", 20.0, 25.0, 15.0);
    let hmm_no_ga: String = hmm_full
        .replace("ModelFull", "ModelNoGa")
        .lines()
        .filter(|l| !l.starts_with("GA "))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let hmm_path = dir.join("models.hmm");
    let faa_path = dir.join("prots.faa");
    std::fs::write(&hmm_path, format!("{}{}", hmm_full, hmm_no_ga)).unwrap();
    std::fs::write(&faa_path, ">p1\nMMMMACDEFGHIKLMMMM\n").unwrap();

    let bin = env!("CARGO_BIN_EXE_hmmscan-rs");

    // Conflicting cutoff combinations must exit non-zero.
    let conflicts: &[&[&str]] = &[
        &["--cut_ga", "-E", "1e-5"],
        &["--cut_ga", "--cut_tc"],
        &["--cut_tc", "--cut_nc"],
        &["-E", "1e-5", "-T", "25"],
        &["-T", "25", "--cut_nc"],
    ];
    for flags in conflicts {
        let mut cmd = Command::new(bin);
        cmd.arg("search").args(*flags).arg(&hmm_path).arg(&faa_path);
        let out = cmd.output().expect("run hmmscan-rs");
        assert!(
            !out.status.success(),
            "expected failure for conflicting flags {:?}",
            flags
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("conflicting cutoff options"),
            "missing conflict message for {:?}: {}",
            flags,
            stderr
        );
    }

    // Requesting --cut_ga on a database containing a model without GA must exit non-zero.
    let out_missing = Command::new(bin)
        .args(["search", "--cut_ga"])
        .arg(&hmm_path)
        .arg(&faa_path)
        .output()
        .expect("run hmmscan-rs --cut_ga");
    assert!(!out_missing.status.success());
    let stderr_missing = String::from_utf8_lossy(&out_missing.stderr);
    assert!(
        stderr_missing.contains("GA bit thresholds unavailable on model ModelNoGa"),
        "unexpected stderr: {}",
        stderr_missing
    );

    // Valid --cut_tc (present on both models) succeeds.
    let out_ok = Command::new(bin)
        .args(["search", "--cut_tc"])
        .arg(&hmm_path)
        .arg(&faa_path)
        .output()
        .expect("run hmmscan-rs --cut_tc");
    assert!(
        out_ok.status.success(),
        "expected --cut_tc to succeed: {}",
        String::from_utf8_lossy(&out_ok.stderr)
    );

    let _ = std::fs::remove_dir_all(&dir);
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
    use hmmscan_rs::zlib::open_maybe_gzip;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("hmmscan_gz_strict_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let payload: Vec<u8> = b"row1\n".repeat(100);
    let gz_500 = make_stored_gzip_member(&payload);
    let gz_3 = make_stored_gzip_member(b"abc");

    // 1. Valid single member (500 bytes).
    let p_ok = dir.join("ok.gz");
    std::fs::write(&p_ok, &gz_500).unwrap();
    let mut out = Vec::new();
    open_maybe_gzip(&p_ok).unwrap().read_to_end(&mut out).unwrap();
    assert_eq!(out, payload);

    // 2. First 18 compressed bytes (half/partial) must error.
    let p_18 = dir.join("p18.gz");
    std::fs::write(&p_18, &gz_500[..18]).unwrap();
    let mut out2 = Vec::new();
    assert!(open_maybe_gzip(&p_18).unwrap().read_to_end(&mut out2).is_err());

    // 3. Missing 8-byte trailer must error.
    let p_notrail = dir.join("notrail.gz");
    std::fs::write(&p_notrail, &gz_500[..gz_500.len() - 8]).unwrap();
    let mut out3 = Vec::new();
    assert!(open_maybe_gzip(&p_notrail).unwrap().read_to_end(&mut out3).is_err());

    // 4. Complete 3-byte member followed by trailerless 500-byte member must error.
    let mut bad_concat = gz_3.clone();
    bad_concat.extend_from_slice(&gz_500[..gz_500.len() - 8]);
    let p_bad_concat = dir.join("bad_concat.gz");
    std::fs::write(&p_bad_concat, &bad_concat).unwrap();
    let mut out4 = Vec::new();
    assert!(open_maybe_gzip(&p_bad_concat).unwrap().read_to_end(&mut out4).is_err());

    // 5. Complete concatenated members (3 + 500 = 503 bytes) succeed.
    let mut good_concat = gz_3;
    good_concat.extend_from_slice(&gz_500);
    let p_good_concat = dir.join("good_concat.gz");
    std::fs::write(&p_good_concat, &good_concat).unwrap();
    let mut out5 = Vec::new();
    open_maybe_gzip(&p_good_concat).unwrap().read_to_end(&mut out5).unwrap();
    assert_eq!(out5.len(), 503);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn hmm_parser_rejects_missing_terminator_and_junk_files() {
    let m1 = synthetic_hmm_text("M1", "PF00001.1", 20.0, 25.0, 15.0);
    let m2 = synthetic_hmm_text("M2", "PF00002.1", 20.0, 25.0, 15.0);

    // Control: two properly terminated models parse as 2 models.
    let valid_two = format!("{}{}", m1, m2);
    let parsed = parse_hmm_reader(Cursor::new(valid_two.as_bytes())).unwrap();
    assert_eq!(parsed.len(), 2);

    // Removing the first `//` terminator must fail instead of swallowing M2.
    let m1_no_term = m1.trim_end().strip_suffix("//").unwrap().to_string() + "\n";
    let missing_first_term = format!("{}{}", m1_no_term, m2);
    assert!(
        parse_hmm_reader(Cursor::new(missing_first_term.as_bytes())).is_err(),
        "missing separator between two HMM records must error"
    );

    // Single record without final `//` must fail.
    assert!(
        parse_hmm_reader(Cursor::new(m1_no_term.as_bytes())).is_err(),
        "single HMM record missing final '//' must error"
    );

    // Nonempty file containing only unrelated text must fail.
    assert!(
        parse_hmm_reader(Cursor::new(b"junk\n".as_slice())).is_err(),
        "junk-only HMM input must error"
    );

    // Empty file must fail.
    assert!(
        parse_hmm_reader(Cursor::new(b"".as_slice())).is_err(),
        "empty HMM input must error"
    );
}

#[test]
fn cli_rejects_nonfinite_cutoffs_and_emits_valid_json_for_control_char_paths() {
    use std::process::Command;

    let dir = std::env::temp_dir().join(format!("hmmscan_json_nan_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let hmm_ok = synthetic_hmm_text("ModelOk", "PF00001.1", 20.0, 25.0, 15.0);
    let hmm_nan_ga = hmm_ok.replace("GA    20.00 20.00", "GA    NaN NaN;");
    assert_ne!(hmm_nan_ga, hmm_ok);
    let hmm_ok_path = dir.join("ok.hmm");
    let hmm_nan_path = dir.join("nan.hmm");
    let faa_path = dir.join("empty.faa");
    std::fs::write(&hmm_ok_path, &hmm_ok).unwrap();
    std::fs::write(&hmm_nan_path, &hmm_nan_ga).unwrap();
    std::fs::write(&faa_path, "").unwrap();

    let bin = env!("CARGO_BIN_EXE_hmmscan-rs");

    // Nonfinite CLI cutoffs must fail before producing JSON.
    for bad_flags in [
        &["--F3", "NaN"][..],
        &["--F2", "inf"][..],
        &["--F1", "1.5"][..],
        &["-E", "NaN"][..],
        &["-E", "-1"][..],
        &["-T", "NaN"][..],
        &["--domT", "inf"][..],
    ] {
        let json_out = dir.join("bad.json");
        let _ = std::fs::remove_file(&json_out);
        let out = Command::new(bin)
            .arg("search")
            .args(bad_flags)
            .arg("--json")
            .arg(&json_out)
            .arg(&hmm_ok_path)
            .arg(&faa_path)
            .output()
            .unwrap();
        assert!(
            !out.status.success(),
            "nonfinite/invalid flags {:?} must fail",
            bad_flags
        );
        assert!(!json_out.exists());
    }

    // Model with `GA NaN NaN;` must fail parsing / --cut_ga.
    let out_nan_ga = Command::new(bin)
        .args(["search", "--cut_ga"])
        .arg(&hmm_nan_path)
        .arg(&faa_path)
        .output()
        .unwrap();
    assert!(!out_nan_ga.status.success(), "GA NaN NaN must be rejected");

    // Legal filename containing U+001F must be escaped as `\u001f` (RFC 8259), not `\u{1f}`.
    let ctrl_hmm = dir.join("m\x1fctrl.hmm");
    let json_path = dir.join("stats.json");
    std::fs::write(&ctrl_hmm, &hmm_ok).unwrap();
    let out_ctrl = Command::new(bin)
        .args(["search", "--json"])
        .arg(&json_path)
        .arg(&ctrl_hmm)
        .arg(&faa_path)
        .output()
        .unwrap();
    assert!(
        out_ctrl.status.success(),
        "valid control-char filename search failed: {}",
        String::from_utf8_lossy(&out_ctrl.stderr)
    );
    let json_text = std::fs::read_to_string(&json_path).unwrap();
    assert!(
        json_text.contains("\\u001f"),
        "expected RFC 8259 \\u001f escape in JSON:\n{}",
        json_text
    );
    assert!(
        !json_text.contains("\\u{1f}"),
        "must not emit Rust debug escape \\u{{1f}} in JSON:\n{}",
        json_text
    );
    // Validate via python3 json.loads if available.
    if let Ok(py) = Command::new("python3")
        .args(["-c", "import json, sys; d=json.load(open(sys.argv[1])); assert '\\x1f' in d['query_file']"])
        .arg(&json_path)
        .output()
    {
        assert!(
            py.status.success(),
            "python3 strict JSON parser rejected output:\n{}\nstderr: {}",
            json_text,
            String::from_utf8_lossy(&py.stderr)
        );
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fasta_preserves_valid_ascii_id_when_description_has_invalid_utf8() {
    let mut raw = Vec::new();
    raw.extend_from_slice(b">zz desc ");
    raw.push(0xff);
    raw.extend_from_slice(b"\nACDEFGHIK\n>yy other ");
    raw.push(0xfe);
    raw.extend_from_slice(b"\nLMNPQRSTV\n");

    let db = ProteinDb::from_reader(Cursor::new(raw)).unwrap();
    assert_eq!(db.len(), 2);
    assert_eq!(db.id(0), "zz");
    assert_eq!(db.id(1), "yy");
    assert_ne!(db.id(0), db.id(1));
    assert!(!db.id(0).is_empty());
}

#[test]
fn wavefront_msv_large_model_and_avx2_stage3b_match_scalar() {
    // 1. Verify AVX2 Stage 3b (`evaluate_hit_full`) matches scalar (`evaluate_hit_full_scalar`)
    //    across exact, flanked, gapped, and tandem 2-domain hits with bias enabled & disabled.
    let (biased_txt, cons) = synthetic_biased_hmm_text("AvxStage3b", "AVX001", 35.0, 45.0);
    let models = parse_hmm_reader(Cursor::new(biased_txt.as_bytes())).unwrap();
    let prof = Profile::from_model(&models[0], 0);
    let faa = format!(
        ">exact\n{}\n>flanked\n{}{}{}\n>gapped\n{}WWWWW{}\n>tandem\n{}{}{}{}{}\n",
        cons,
        "M".repeat(40),
        cons,
        "G".repeat(40),
        &cons[..15],
        &cons[15..],
        "A".repeat(15),
        cons,
        "G".repeat(25),
        cons,
        "S".repeat(15),
    );
    let db = ProteinDb::from_reader(Cursor::new(faa.as_bytes())).unwrap();
    let mut ws = DpWorkspace::new(prof.length);

    for use_bias in [false, true] {
        for idx in 0..db.len() {
            let seq = db.seq(idx);
            let ev_fast = evaluate_hit_full(&prof, seq, db.len(), use_bias, Some(35.0), &mut ws);
            let ev_scal =
                evaluate_hit_full_scalar(&prof, seq, db.len(), use_bias, Some(35.0), &mut ws);
            assert!(
                (ev_fast.raw_fwd_bits - ev_scal.raw_fwd_bits).abs() < 0.15,
                "seq {} bias={} raw_fwd fast={:.3} vs scalar={:.3}",
                db.id(idx),
                use_bias,
                ev_fast.raw_fwd_bits,
                ev_scal.raw_fwd_bits
            );
            assert!(
                (ev_fast.seq_score - ev_scal.seq_score).abs() < 0.25,
                "seq {} bias={} seq_score fast={:.3} vs scalar={:.3}",
                db.id(idx),
                use_bias,
                ev_fast.seq_score,
                ev_scal.seq_score
            );
            assert!(
                (ev_fast.seq_bias - ev_scal.seq_bias).abs() < 0.25,
                "seq {} bias={} seq_bias fast={:.3} vs scalar={:.3}",
                db.id(idx),
                use_bias,
                ev_fast.seq_bias,
                ev_scal.seq_bias
            );
            assert!(
                (ev_fast.dom_score - ev_scal.dom_score).abs() < 0.25,
                "seq {} bias={} dom_score fast={:.3} vs scalar={:.3}",
                db.id(idx),
                use_bias,
                ev_fast.dom_score,
                ev_scal.dom_score
            );
            assert_eq!(
                ev_fast.dom, ev_scal.dom,
                "seq {} bias={} dom count fast={} vs scalar={}",
                db.id(idx),
                use_bias,
                ev_fast.dom,
                ev_scal.dom
            );
        }
    }

    // 2. Verify 4-row wavefront MSV (`q32 >= 9`, e.g. M = 330 -> q32 = 11) matches scalar MSV
    //    across sequence lengths hitting every remainder `l % 4 in 0..4`.
    let m = 330usize;
    let mut big_hmm = String::new();
    big_hmm.push_str("HMMER3/f [3.4 | Aug 2023]\nNAME  Big330\nACC   BG0330\nLENG  330\nALPH  amino\n");
    big_hmm.push_str("GA    20.00 20.00\nTC    25.00 25.00\nNC    15.00 15.00\n");
    big_hmm.push_str("STATS LOCAL MSV       -10.0000  0.71000\n");
    big_hmm.push_str("STATS LOCAL VITERBI   -11.0000  0.71000\n");
    big_hmm.push_str("STATS LOCAL FORWARD    -5.0000  0.71000\n");
    big_hmm.push_str("HMM          A        C        D        E        F        G        H        I        K        L        M        N        P        Q        R        S        T        V        W        Y\n");
    big_hmm.push_str("            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n");
    let bg_line: String = AA_BG
        .iter()
        .map(|p| format!("{:.5}", -p.ln()))
        .collect::<Vec<_>>()
        .join("  ");
    big_hmm.push_str(&format!("  COMPO   {}\n          {}\n", bg_line, bg_line));
    big_hmm.push_str("          0.01005  5.29832  5.29832  0.69315  0.69315  0.00000        *\n");
    for k in 1..=m {
        let fav = (k * 7 + 3) % 20;
        let mut probs = [0.0_f64; 20];
        let mut sum = 0.0;
        for a in 0..20 {
            probs[a] = if a == fav { 0.70 } else { 0.30 * AA_BG[a] };
            sum += probs[a];
        }
        let em_str: String = probs
            .iter()
            .map(|p| format!("{:.5}", -(p / sum).ln()))
            .collect::<Vec<_>>()
            .join("  ");
        big_hmm.push_str(&format!("    {:>3}   {}      {} - - -\n", k, em_str, k));
        big_hmm.push_str(&format!("          {}\n", bg_line));
        if k < m {
            big_hmm.push_str("          0.02020  4.60517  4.60517  0.69315  0.69315  0.51083  0.91629\n");
        } else {
            big_hmm.push_str("          0.00000        *        *  0.69315  0.69315  0.00000        *\n");
        }
    }
    big_hmm.push_str("//\n");

    let big_models = parse_hmm_reader(Cursor::new(big_hmm.as_bytes())).unwrap();
    let big_prof = Profile::from_model(&big_models[0], 0);
    assert_eq!(big_prof.q32, 11);
    let mut big_ws = DpWorkspace::new(big_prof.length);

    const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    for &seq_len in &[1usize, 3, 4, 5, 17, 64, 101, 250] {
        let mut s = String::with_capacity(seq_len);
        for i in 0..seq_len {
            let idx = if i >= 10 && i < 35 {
                ((i - 10 + 1) * 7 + 3) % 20
            } else {
                (i * 13 + 5) % 20
            };
            s.push(AA[idx] as char);
        }
        let sdb = ProteinDb::from_reader(Cursor::new(format!(">s\n{}\n", s).into_bytes())).unwrap();
        let seq = sdb.seq(0);
        let msv_sc = msv_score_scalar(&big_prof, seq, &mut big_ws);
        if let MsvOutcome::Score(msv_v) = msv_score(&big_prof, seq, &mut big_ws, 1e9) {
            assert!(
                (msv_v - msv_sc).abs() <= 1.5,
                "M=330 L={} MSV wavefront={} vs scalar={}",
                seq_len,
                msv_v,
                msv_sc
            );
        }
        let vit_sc = viterbi_score_scalar(&big_prof, seq, &mut big_ws);
        let vit_v = viterbi_score(&big_prof, seq, &mut big_ws);
        assert!(
            (vit_v - vit_sc).abs() < 1e-3,
            "M=330 L={} Viterbi AVX2={} vs scalar={}",
            seq_len,
            vit_v,
            vit_sc
        );
    }
}

#[test]
fn load_profiles_parallel_matches_serial_and_validates_errors() {
    let dir = std::env::temp_dir().join(format!("hmmscan_par_load_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    // Repeat 40 copies (~100 KB > 64 KB parallel threshold) to exercise multi-worker chunking.
    let mut multi = String::new();
    for i in 0..40 {
        multi.push_str(&synthetic_hmm_text(
            &format!("Mod{:02}", i),
            &format!("PF{:05}.1", i),
            15.0,
            20.0,
            10.0,
        ));
    }
    let ok_path = dir.join("multi.hmm");
    std::fs::write(&ok_path, &multi).unwrap();

    let serial_models = parse_hmm_file(&ok_path).unwrap();
    let serial_profs: Vec<Profile> = serial_models
        .iter()
        .enumerate()
        .map(|(i, m)| Profile::from_model(m, i))
        .collect();
    let par_profs = load_profiles_parallel(&ok_path, 4).unwrap();
    assert_eq!(par_profs.len(), serial_profs.len());
    for (p, s) in par_profs.iter().zip(serial_profs.iter()) {
        assert_eq!(p.index, s.index);
        assert_eq!(p.name, s.name);
        assert_eq!(p.acc, s.acc);
        assert_eq!(p.length, s.length);
        assert_eq!(p.em_lod, s.em_lod);
        assert_eq!(p.t_mm, s.t_mm);
    }

    // Missing terminator in the middle must still fail in parallel mode.
    let bad = multi.replacen("//\n", "", 1);
    let bad_path = dir.join("bad.hmm");
    std::fs::write(&bad_path, &bad).unwrap();
    assert!(load_profiles_parallel(&bad_path, 4).is_err());

    let _ = std::fs::remove_dir_all(&dir);
}



