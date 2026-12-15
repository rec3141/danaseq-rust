//! eukscreen-rs: Zero-dependency pure-Rust eukaryotic & organelle contig screener.

mod default_model;
mod depths;
mod fasta;
mod features;
mod metrics;
mod model;
mod prok_structure;

use std::collections::HashMap;
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use depths::DepthTable;
use fasta::{
    is_seekable_file, paths_refer_to_same_file, read_fasta, write_split_fasta_by_index, ClassLabel,
    Contig,
};
use features::{extract_features, ContigFeatures, KmerTables, NUM_FEATURES, NUM_UNIVERSAL_FEATURES};
use metrics::{
    compute_binary_metrics, compute_metrics_with_abstentions, stratified_group_kfold,
};
use model::{sigmoid, EnsembleModel, GbdtModel, MlpModel};

struct CliArgs {
    train: bool,
    input: Option<PathBuf>,
    output: Option<PathBuf>,
    labels: Option<PathBuf>,
    model_path: Option<PathBuf>,
    model_out: Option<PathBuf>,
    emit_rust: Option<PathBuf>,
    depths: Option<PathBuf>,
    split_fasta: Option<PathBuf>,
    min_len: usize,
    threads: usize,
    cv_folds: usize,
    euk_threshold: f64,
    seed: u64,
    balance_groups: bool,
    mlp_features: usize,
    gbdt_features: usize,
    no_structure_gate: bool,
}

impl Default for CliArgs {
    fn default() -> Self {
        Self {
            train: false,
            input: None,
            output: None,
            labels: None,
            model_path: None,
            model_out: None,
            emit_rust: None,
            depths: None,
            split_fasta: None,
            min_len: 3000,
            threads: 4,
            cv_folds: 5,
            euk_threshold: 0.50,
            seed: 42,
            balance_groups: true,
            mlp_features: NUM_FEATURES,
            gbdt_features: NUM_UNIVERSAL_FEATURES,
            no_structure_gate: false,
        }
    }
}

fn print_usage() {
    eprintln!(
        "eukscreen-rs 0.2.0 — pure-Rust eukaryotic & organelle contig screener\n\n\
         USAGE:\n\
           Predict: eukscreen-rs -i <contigs.fa[.gz]> -o <out.tsv> [OPTIONS]\n\
           Train:   eukscreen-rs --train -i <train.fa[.gz]> --labels <labels.tsv> --model-out <model.json> [OPTIONS]\n\n\
         OPTIONS:\n\
           -i, --input <PATH>          Input contigs FASTA (plain or .gz)\n\
           -o, --output <PATH>         Output Tiara-compatible TSV\n\
           -m, --min-len <INT>         Minimum contig length in bp (default: 3000)\n\
           -t, --threads <INT>         Worker threads (default: 4)\n\
               --model <PATH>          External JSON model file (default: built-in weights)\n\
               --depths <PATH>         Optional MetaBAT2 depths.txt or 2-col TSV for organelle copy-number boost\n\
               --split-fasta <DIR>     Write prok.fa and euk_org.fa into DIR\n\
               --euk-threshold <FLOAT> Non-prokaryotic probability cutoff (default: 0.50)\n\
               --no-structure-gate     Disable prokaryotic operon/RBS/coding-density structure gate\n\
               --labels <PATH>         TSV of contig_id\\tlabel[\\tgroup_id] (for --train or inline evaluation)\n\
               --train                 Train MLP+GBDT ensemble with GroupKFold CV\n\
               --model-out <PATH>      Save trained model JSON\n\
               --emit-rust <PATH>      Emit Rust source module containing trained model weights\n\
               --cv-folds <INT>        Cross-validation folds during --train (default: 5; 0 to skip)\n\
               --seed <INT>            RNG seed (default: 42)\n\
           -h, --help                  Print this help message"
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let mut args = CliArgs::default();
    let argv: Vec<String> = env::args().collect();
    if argv.len() <= 1 {
        print_usage();
        std::process::exit(0);
    }
    let mut i = 1usize;
    while i < argv.len() {
        let flag = argv[i].as_str();
        let next = |idx: &mut usize, name: &str| -> Result<String, String> {
            *idx += 1;
            argv.get(*idx)
                .cloned()
                .ok_or_else(|| format!("missing value for {}", name))
        };
        match flag {
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
            "--train" => args.train = true,
            "--no-balance-groups" => args.balance_groups = false,
            "--no-structure-gate" => args.no_structure_gate = true,
            "-i" | "--input" => args.input = Some(PathBuf::from(next(&mut i, flag)?)),
            "-o" | "--output" => args.output = Some(PathBuf::from(next(&mut i, flag)?)),
            "--labels" => args.labels = Some(PathBuf::from(next(&mut i, flag)?)),
            "--model" => args.model_path = Some(PathBuf::from(next(&mut i, flag)?)),
            "--model-out" => args.model_out = Some(PathBuf::from(next(&mut i, flag)?)),
            "--emit-rust" => args.emit_rust = Some(PathBuf::from(next(&mut i, flag)?)),
            "--depths" => args.depths = Some(PathBuf::from(next(&mut i, flag)?)),
            "--split-fasta" => args.split_fasta = Some(PathBuf::from(next(&mut i, flag)?)),
            "-m" | "--min-len" => {
                args.min_len = next(&mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-len".to_string())?;
            }
            "-t" | "--threads" => {
                args.threads = next(&mut i, flag)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            "--cv-folds" => {
                args.cv_folds = next(&mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --cv-folds".to_string())?;
            }
            "--euk-threshold" => {
                args.euk_threshold = next(&mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --euk-threshold".to_string())?;
                if !args.euk_threshold.is_finite() || !(0.0..=1.0).contains(&args.euk_threshold) {
                    return Err("invalid --euk-threshold: must be finite in [0, 1]".to_string());
                }
            }
            "--seed" => {
                args.seed = next(&mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --seed".to_string())?;
            }
            "--mlp-features" => {
                args.mlp_features = next(&mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --mlp-features".to_string())?;
            }
            "--gbdt-features" => {
                args.gbdt_features = next(&mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --gbdt-features".to_string())?;
            }
            other => return Err(format!("unknown argument: {}", other)),
        }
        i += 1;
    }
    Ok(args)
}

#[derive(Debug, Clone)]
struct LabelRecord {
    is_euk: bool,
    group: String,
}

fn parse_label_str(s: &str) -> Option<bool> {
    match s.trim().to_ascii_lowercase().as_str() {
        "euk" | "eukarya" | "eukaryote" | "fungi" | "org" | "organelle" | "1" | "true" => {
            Some(true)
        }
        "prok" | "prokarya" | "prokaryote" | "bacteria" | "archaea" | "bac" | "arc" | "0"
        | "false" => Some(false),
        _ => None,
    }
}

fn read_labels(path: &Path) -> Result<HashMap<String, LabelRecord>, String> {
    let file = File::open(path)
        .map_err(|e| format!("failed to open labels {}: {}", path.display(), e))?;
    let reader = BufReader::new(file);
    let mut map = HashMap::new();
    for (idx, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("error reading labels: {}", e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with('@') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        let is_euk = match parse_label_str(cols[1]) {
            Some(v) => v,
            None => {
                if idx == 0 {
                    continue; // Header row.
                }
                continue;
            }
        };
        let group = if cols.len() >= 3 && !cols[2].trim().is_empty() {
            cols[2].trim().to_string()
        } else {
            cols[0].to_string()
        };
        map.insert(cols[0].to_string(), LabelRecord { is_euk, group });
    }
    Ok(map)
}

/// Extracts features for all contigs in parallel using `std::thread::scope`.
fn extract_all_features(contigs: &[Contig], threads: usize) -> Vec<ContigFeatures> {
    let tables = KmerTables::build();
    let n = contigs.len();
    if n == 0 {
        return Vec::new();
    }
    let n_workers = threads.min(n).max(1);
    if n_workers == 1 {
        return contigs
            .iter()
            .map(|c| extract_features(&c.seq, &tables))
            .collect();
    }

    let next_idx = AtomicUsize::new(0);
    let results: Vec<std::sync::Mutex<Vec<(usize, ContigFeatures)>>> =
        (0..n_workers).map(|_| std::sync::Mutex::new(Vec::new())).collect();

    std::thread::scope(|scope| {
        for wid in 0..n_workers {
            let next_ref = &next_idx;
            let tables_ref = &tables;
            let bucket = &results[wid];
            scope.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let feat = extract_features(&contigs[i].seq, tables_ref);
                    local.push((i, feat));
                }
                *bucket.lock().unwrap() = local;
            });
        }
    });

    let mut ordered: Vec<Option<ContigFeatures>> = vec![None; n];
    for bucket in results {
        for (i, feat) in bucket.into_inner().unwrap() {
            ordered[i] = Some(feat);
        }
    }
    ordered.into_iter().map(|o| o.unwrap()).collect()
}

/// Computes class-balanced and optional group-balanced sample weights normalized to mean 1.0.
fn compute_sample_weights(ys: &[bool], groups: &[String], balance_groups: bool) -> Vec<f64> {
    let n = ys.len();
    let mut group_counts: HashMap<&str, usize> = HashMap::new();
    if balance_groups {
        for g in groups {
            *group_counts.entry(g.as_str()).or_insert(0) += 1;
        }
    }

    let mut raw = vec![1.0f64; n];
    if balance_groups {
        for i in 0..n {
            let c = *group_counts.get(groups[i].as_str()).unwrap_or(&1) as f64;
            // Inverse square-root damping gives every genome strong voice without amplifying tiny 1-contig bins excessively.
            raw[i] = 1.0 / c.sqrt();
        }
    }

    let mut sum_pos = 0.0f64;
    let mut sum_neg = 0.0f64;
    for i in 0..n {
        if ys[i] {
            sum_pos += raw[i];
        } else {
            sum_neg += raw[i];
        }
    }

    let target_half = (n as f64) * 0.5;
    let scale_pos = target_half / sum_pos.max(1e-9);
    let scale_neg = target_half / sum_neg.max(1e-9);

    for i in 0..n {
        raw[i] *= if ys[i] { scale_pos } else { scale_neg };
    }
    raw
}

fn run_train(args: &CliArgs) -> Result<(), String> {
    let t0 = Instant::now();
    let input = args
        .input
        .as_ref()
        .ok_or_else(|| "--train requires -i <fasta>".to_string())?;
    let labels_path = args
        .labels
        .as_ref()
        .ok_or_else(|| "--train requires --labels <tsv>".to_string())?;

    let label_map = read_labels(labels_path)?;
    if label_map.is_empty() {
        return Err("no valid labels loaded".to_string());
    }
    let allowed: HashMap<String, usize> = label_map
        .keys()
        .enumerate()
        .map(|(i, k)| (k.clone(), i))
        .collect();

    eprintln!(
        "[train] Loading labeled contigs (min_len={} bp, {} label entries)...",
        args.min_len,
        label_map.len()
    );
    let (contigs, total_seen) = read_fasta(input, args.min_len, Some(&allowed))?;
    if contigs.is_empty() {
        return Err("zero labeled contigs matched input FASTA".to_string());
    }
    eprintln!(
        "[train] Loaded {} labeled contigs (of {} seen in FASTA) in {:.2}s",
        contigs.len(),
        total_seen,
        t0.elapsed().as_secs_f64()
    );

    let t_feat = Instant::now();
    let feats = extract_all_features(&contigs, args.threads);
    eprintln!(
        "[train] Extracted {} features x {} contigs in {:.2}s ({} threads)",
        NUM_FEATURES,
        feats.len(),
        t_feat.elapsed().as_secs_f64(),
        args.threads
    );

    let xs: Vec<[f64; NUM_FEATURES]> = feats.iter().map(|f| f.values).collect();
    let ys: Vec<bool> = contigs.iter().map(|c| label_map[&c.id].is_euk).collect();
    let groups: Vec<String> = contigs
        .iter()
        .map(|c| label_map[&c.id].group.clone())
        .collect();

    let n_pos = ys.iter().filter(|&&y| y).count();
    let n_neg = ys.len() - n_pos;
    eprintln!(
        "[train] Class counts: euk={} prok={} (balance_groups={})",
        n_pos, n_neg, args.balance_groups
    );

    let mut best_mlp_weight = 0.45f64;

    if args.cv_folds >= 2 {
        let folds = stratified_group_kfold(&ys, &groups, args.cv_folds);
        let mut oof_mlp = vec![0.0f64; ys.len()];
        let mut oof_gbdt = vec![0.0f64; ys.len()];

        eprintln!("[cv] Running {}-fold GroupKFold CV...", args.cv_folds);
        for fold in 0..args.cv_folds {
            let mut tr_x = Vec::new();
            let mut tr_y = Vec::new();
            let mut tr_g = Vec::new();
            let mut va_idx = Vec::new();
            for i in 0..ys.len() {
                if folds[i] == fold {
                    va_idx.push(i);
                } else {
                    tr_x.push(xs[i]);
                    tr_y.push(ys[i]);
                    tr_g.push(groups[i].clone());
                }
            }
            let tr_w = compute_sample_weights(&tr_y, &tr_g, args.balance_groups);
            let mlp = MlpModel::train(&tr_x, &tr_y, &tr_w, 45, args.mlp_features, args.seed + fold as u64);
            let gbdt = GbdtModel::train(
                &tr_x,
                &tr_y,
                &tr_w,
                140,
                4,
                0.08,
                args.gbdt_features,
                (args.seed + fold as u64) ^ 0xA5A5_5A5A,
            );
            for &i in &va_idx {
                oof_mlp[i] = mlp.predict_logit(&xs[i]);
                oof_gbdt[i] = gbdt.predict_logit(&xs[i]);
            }
            let va_y: Vec<bool> = va_idx.iter().map(|&i| ys[i]).collect();
            let va_p: Vec<f64> = va_idx
                .iter()
                .map(|&i| sigmoid(0.45 * oof_mlp[i] + 0.55 * oof_gbdt[i]))
                .collect();
            let fm = compute_binary_metrics(&va_y, &va_p, args.euk_threshold);
            eprintln!(
                "[cv] fold {}: n={} AUROC={:.5} F1={:.4} sens={:.4} spec={:.4}",
                fold, fm.n, fm.auroc, fm.f1, fm.sensitivity, fm.specificity
            );
        }

        let p_mlp: Vec<f64> = oof_mlp.iter().map(|&l| sigmoid(l)).collect();
        let p_gbdt: Vec<f64> = oof_gbdt.iter().map(|&l| sigmoid(l)).collect();
        let m_mlp = compute_binary_metrics(&ys, &p_mlp, args.euk_threshold);
        let m_gbdt = compute_binary_metrics(&ys, &p_gbdt, args.euk_threshold);
        eprintln!(
            "[cv] OOF MLP-only:  AUROC={:.5} F1={:.4} sens={:.4} spec={:.4}",
            m_mlp.auroc, m_mlp.f1, m_mlp.sensitivity, m_mlp.specificity
        );
        eprintln!(
            "[cv] OOF GBDT-only: AUROC={:.5} F1={:.4} sens={:.4} spec={:.4}",
            m_gbdt.auroc, m_gbdt.f1, m_gbdt.sensitivity, m_gbdt.specificity
        );

        // Select blend weight on out-of-fold AUROC + F1.
        let mut best_score = -1.0f64;
        for step in 2..=8 {
            let w = step as f64 * 0.1;
            let p_ens: Vec<f64> = oof_mlp
                .iter()
                .zip(oof_gbdt.iter())
                .map(|(&lm, &lg)| sigmoid(w * lm + (1.0 - w) * lg))
                .collect();
            let m = compute_binary_metrics(&ys, &p_ens, args.euk_threshold);
            let score = m.auroc + 0.5 * m.f1;
            if score > best_score {
                best_score = score;
                best_mlp_weight = w;
            }
        }
        let p_ens: Vec<f64> = oof_mlp
            .iter()
            .zip(oof_gbdt.iter())
            .map(|(&lm, &lg)| sigmoid(best_mlp_weight * lm + (1.0 - best_mlp_weight) * lg))
            .collect();
        let m_ens = compute_binary_metrics(&ys, &p_ens, args.euk_threshold);
        eprintln!(
            "[cv] OOF Ensemble (w_mlp={:.2}): AUROC={:.5} F1={:.4} sens={:.4} spec={:.4} TP={} FN={} TN={} FP={}",
            best_mlp_weight,
            m_ens.auroc,
            m_ens.f1,
            m_ens.sensitivity,
            m_ens.specificity,
            m_ens.tp,
            m_ens.fn_,
            m_ens.tn,
            m_ens.fp
        );
    }

    let t_fit = Instant::now();
    let weights = compute_sample_weights(&ys, &groups, args.balance_groups);
    let mut final_model = EnsembleModel::train(
        &xs,
        &ys,
        &weights,
        args.mlp_features,
        args.gbdt_features,
        args.seed,
    );
    final_model.mlp_weight = best_mlp_weight;
    let json = final_model.to_json();
    eprintln!(
        "[train] Trained full ensemble in {:.2}s (serialized size: {:.1} KB)",
        t_fit.elapsed().as_secs_f64(),
        json.len() as f64 / 1024.0
    );

    if let Some(out_path) = &args.model_out {
        fs::write(out_path, &json)
            .map_err(|e| format!("failed to write {}: {}", out_path.display(), e))?;
        eprintln!("[train] Saved model JSON to {}", out_path.display());
    }

    if let Some(rs_path) = &args.emit_rust {
        let mut out = File::create(rs_path)
            .map_err(|e| format!("failed to create {}: {}", rs_path.display(), e))?;
        writeln!(
            out,
            "//! Built-in default classifier weights trained on CAMI III (fASV fungi vs ASV prokaryotes).\n\
             //! Generated directly by `eukscreen-rs --train --emit-rust`.\n\n\
             pub const DEFAULT_MODEL_JSON: &str = r#\"{}\"#;",
            json
        )
        .map_err(|e| format!("write error: {}", e))?;
        eprintln!("[train] Emitted Rust model module to {}", rs_path.display());
    }

    eprintln!("[train] Done in {:.2}s", t0.elapsed().as_secs_f64());
    Ok(())
}

fn load_model(args: &CliArgs) -> Result<EnsembleModel, String> {
    if let Some(path) = &args.model_path {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read model {}: {}", path.display(), e))?;
        EnsembleModel::from_json(&text)
    } else if !default_model::DEFAULT_MODEL_JSON.is_empty() {
        EnsembleModel::from_json(default_model::DEFAULT_MODEL_JSON)
    } else {
        Err("no built-in model weights embedded; supply --model <path> or run --train".to_string())
    }
}

fn run_predict(args: &CliArgs) -> Result<(), String> {
    let t0 = Instant::now();
    let input = args
        .input
        .as_ref()
        .ok_or_else(|| "predict mode requires -i <fasta>".to_string())?;
    let output = args
        .output
        .as_ref()
        .ok_or_else(|| "predict mode requires -o <out.tsv>".to_string())?;

    if paths_refer_to_same_file(input, output) {
        return Err(format!(
            "output TSV {} aliases input FASTA {}; choose a different -o path",
            output.display(),
            input.display()
        ));
    }
    if let Some(split_dir) = &args.split_fasta {
        if !is_seekable_file(input)? {
            return Err(format!(
                "--split-fasta requires a regular seekable input file; {} cannot be re-read",
                input.display()
            ));
        }
        let prok_path = split_dir.join("prok.fa");
        let euk_path = split_dir.join("euk_org.fa");
        if paths_refer_to_same_file(input, &prok_path)
            || paths_refer_to_same_file(input, &euk_path)
        {
            return Err(format!(
                "split output directory {} aliases input FASTA {}; choose a different --split-fasta directory",
                split_dir.display(),
                input.display()
            ));
        }
        if paths_refer_to_same_file(output, &prok_path)
            || paths_refer_to_same_file(output, &euk_path)
        {
            return Err(format!(
                "split output directory {} aliases output TSV {}; choose distinct output paths",
                split_dir.display(),
                output.display()
            ));
        }
    }

    let model = load_model(args)?;
    let depth_table = match &args.depths {
        Some(p) => Some(DepthTable::from_file(p)?),
        None => None,
    };

    let (contigs, total_seen) = read_fasta(input, args.min_len, None)?;
    let t_read = t0.elapsed().as_secs_f64();
    let feats = extract_all_features(&contigs, args.threads);
    let t_feat = t0.elapsed().as_secs_f64() - t_read;

    let mut writer = BufWriter::with_capacity(
        1 << 18,
        File::create(output)
            .map_err(|e| format!("failed to create {}: {}", output.display(), e))?,
    );
    writeln!(
        writer,
        "sequence_id\tclass_fst_stage\tprob_prok\tprob_euk\tprob_org\tcoding_density\tmean_orf_bp\tgc\trbs_frac\toperon_frac\tprok_structure_score"
    )
    .map_err(|e| format!("write error: {}", e))?;

    let mut class_map: HashMap<usize, ClassLabel> = HashMap::with_capacity(contigs.len());
    let mut eval_pred_map: HashMap<String, (ClassLabel, f64)> = HashMap::new();
    let mut n_prok = 0usize;
    let mut n_euk = 0usize;
    let mut n_org = 0usize;
    let mut n_unk = 0usize;
    let use_gate = !args.no_structure_gate;

    for (c, f) in contigs.iter().zip(feats.iter()) {
        let rel_d = depth_table.as_ref().and_then(|dt| dt.relative_depth(&c.id));
        let pred = model.predict_with_gate(f, rel_d, args.euk_threshold, use_gate);
        match pred.class_label {
            ClassLabel::Prokarya => n_prok += 1,
            ClassLabel::Eukarya => n_euk += 1,
            ClassLabel::Organelle => n_org += 1,
            ClassLabel::Unknown => n_unk += 1,
        }
        writeln!(
            writer,
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.1}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
            c.id,
            pred.class_label.as_str(),
            pred.prob_prok,
            pred.prob_euk,
            pred.prob_org,
            f.prok_structure.prok_coding_density,
            f.mean_orf_bp,
            f.gc,
            f.prok_structure.rbs_frac,
            f.prok_structure.operon_frac,
            f.prok_structure.prok_structure_score
        )
        .map_err(|e| format!("write error: {}", e))?;

        if args.split_fasta.is_some() {
            class_map.insert(c.record_index, pred.class_label);
        }
        if args.labels.is_some() {
            eval_pred_map.insert(c.id.clone(), (pred.class_label, pred.prob_euk + pred.prob_org));
        }
    }
    writer.flush().map_err(|e| format!("flush error: {}", e))?;

    if let Some(split_dir) = &args.split_fasta {
        let (sp_prok, sp_euk) = write_split_fasta_by_index(input, split_dir, &class_map)?;
        eprintln!(
            "[eukscreen] Split FASTA written to {}: prok.fa={} contigs, euk_org.fa={} contigs",
            split_dir.display(),
            sp_prok,
            sp_euk
        );
    }

    if let Some(labels_path) = &args.labels {
        let label_map = read_labels(labels_path)?;
        let mut ys = Vec::new();
        let mut ps = Vec::new();
        let mut preds = Vec::new();
        let mut abstained = Vec::new();
        for (id, rec) in &label_map {
            if let Some(&(cls, p)) = eval_pred_map.get(id) {
                ys.push(rec.is_euk);
                ps.push(p);
                preds.push(cls.is_non_prok());
                abstained.push(cls == ClassLabel::Unknown);
            }
        }
        if !ys.is_empty() {
            let m = compute_metrics_with_abstentions(&ys, &ps, &preds, &abstained);
            eprintln!(
                "[eval] n={} classified={} abstained={} AUROC={:.5} F1={:.4} sens={:.4} spec={:.4} prec={:.4} TP={} FN={} TN={} FP={}",
                m.n,
                m.classified,
                m.abstained,
                m.auroc,
                m.f1,
                m.sensitivity,
                m.specificity,
                m.precision,
                m.tp,
                m.fn_,
                m.tn,
                m.fp
            );
        }
    }

    eprintln!(
        "[eukscreen] Classified {}/{} contigs (>= {} bp) in {:.3}s (read {:.3}s, feat {:.3}s): prok={} euk={} org={} unk={}",
        contigs.len(),
        total_seen,
        args.min_len,
        t0.elapsed().as_secs_f64(),
        t_read,
        t_feat,
        n_prok,
        n_euk,
        n_org,
        n_unk
    );
    Ok(())
}

fn main() {
    let args = match parse_args() {
        Ok(a) => a,
        Err(e) => {
            eprintln!("error: {}", e);
            std::process::exit(2);
        }
    };

    let res = if args.train {
        run_train(&args)
    } else {
        run_predict(&args)
    };

    if let Err(e) = res {
        eprintln!("error: {}", e);
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sample_weights_balance_classes() {
        let ys = vec![true, true, false, false, false, false];
        let groups = vec![
            "g1".to_string(),
            "g1".to_string(),
            "g2".to_string(),
            "g2".to_string(),
            "g2".to_string(),
            "g3".to_string(),
        ];
        let w = compute_sample_weights(&ys, &groups, true);
        let pos_sum: f64 = w.iter().zip(ys.iter()).filter(|(_, &y)| y).map(|(&x, _)| x).sum();
        let neg_sum: f64 = w.iter().zip(ys.iter()).filter(|(_, &y)| !y).map(|(&x, _)| x).sum();
        assert!((pos_sum - neg_sum).abs() < 1e-6);
    }

    #[test]
    fn builtin_model_loads_and_separates_domains() {
        if default_model::DEFAULT_MODEL_JSON.is_empty() {
            return;
        }
        let model = EnsembleModel::from_json(default_model::DEFAULT_MODEL_JSON)
            .expect("built-in model JSON must parse");
        let tables = KmerTables::build();

        // Synthetic 4.5 kb bacterial operon with Shine-Dalgarno RBS and short intergenic gaps.
        let codons: [&[u8; 3]; 12] = [
            b"GCG", b"CTG", b"GAA", b"AAA", b"ATC", b"CCG", b"GTG", b"ACC", b"GAT", b"TTC", b"GGC",
            b"CAG",
        ];
        let mut prok_seq = Vec::new();
        for g in 0..5 {
            prok_seq.extend_from_slice(b"TTTAAAGGAGGTTAAC");
            prok_seq.extend_from_slice(b"ATG");
            for c in 0..300 {
                prok_seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
            }
            prok_seq.extend_from_slice(b"TAA");
        }
        let pf = extract_features(&prok_seq, &tables);
        let pp = model.predict(&pf, None, 0.5);
        assert_eq!(pp.class_label, ClassLabel::Prokarya, "prok pred={:?}", pp);

        // Synthetic 4.5 kb intron/repeat-rich eukaryotic sequence.
        let mut euk_seq = Vec::new();
        let mut st: u64 = 0x123456789ABCDEF;
        let lut = [b'A', b'C', b'G', b'T'];
        for i in 0..4500 {
            if i % 80 == 0 {
                euk_seq.extend_from_slice(b"AAAAAAA");
            }
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            let r = (st >> 32) % 10;
            euk_seq.push(if r < 3 { lut[0] } else if r < 6 { lut[3] } else if r < 8 { lut[1] } else { lut[2] });
        }
        let ef = extract_features(&euk_seq, &tables);
        let ep = model.predict(&ef, None, 0.5);
        assert!(ep.class_label.is_non_prok(), "euk pred={:?}", ep);
    }

    fn make_compact_yeast_contig() -> Vec<u8> {
        // Realistic ~38% GC yeast coding sequences (~72% coding density) with wide AT-rich
        // intergenic promoters, alternating strands, poly-A tracts, and no Shine-Dalgarno RBS.
        let yeast_codons: [&[u8; 3]; 32] = [
            b"GCT", b"GCC", b"ACT", b"ACA", b"ATT", b"ATC", b"ATA", b"GAT",
            b"GAC", b"GAA", b"GAG", b"AAA", b"AAG", b"TTA", b"TTG", b"CTT",
            b"CCA", b"CCT", b"TCT", b"TCA", b"AGT", b"GTT", b"GTC", b"CAA",
            b"CAG", b"TTT", b"TTC", b"AAT", b"AAC", b"TAT", b"GGT", b"AGA",
        ];
        let mut seq = Vec::new();
        let mut st: u64 = 0xCAFEBABE12345678;
        let at_lut = [b'A', b'T', b'A', b'T', b'C', b'T', b'A', b'G'];
        for g in 0..4 {
            for k in 0..450 {
                if k % 110 == 40 {
                    seq.extend_from_slice(b"AAAAAAA");
                }
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
                seq.push(at_lut[((st >> 32) as usize) % at_lut.len()]);
            }
            let mut gene = Vec::new();
            gene.extend_from_slice(b"AAAATG");
            for _ in 0..390 {
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
                gene.extend_from_slice(yeast_codons[((st >> 32) as usize) % yeast_codons.len()]);
            }
            gene.extend_from_slice(b"TAA");
            if g % 2 == 1 {
                let rc: Vec<u8> = gene
                    .iter()
                    .rev()
                    .map(|&b| match b {
                        b'A' => b'T',
                        b'T' => b'A',
                        b'C' => b'G',
                        b'G' => b'C',
                        _ => b'N',
                    })
                    .collect();
                seq.extend_from_slice(&rc);
            } else {
                seq.extend_from_slice(&gene);
            }
        }
        seq
    }

    fn make_spliced_algal_contig() -> Vec<u8> {
        // Short 180-240 bp exons separated by 180 bp GT..AG introns with in-frame stops.
        let exon_codons: [&[u8; 3]; 10] = [
            b"GCT", b"CTG", b"ATC", b"GAA", b"CCA", b"GTG", b"TTC", b"GAC", b"AAC", b"CAG",
        ];
        let mut seq = Vec::new();
        let mut st: u64 = 0x987654321FEDCBA0;
        let lut = [b'A', b'C', b'G', b'T'];
        for e in 0..14 {
            seq.extend_from_slice(b"ATG");
            for c in 0..65 {
                seq.extend_from_slice(exon_codons[(c + e * 3) % exon_codons.len()]);
            }
            // Canonical GT-AG intron containing stop codons and low complexity.
            seq.extend_from_slice(b"GTAAGT");
            for k in 0..170 {
                if k % 30 == 0 {
                    seq.extend_from_slice(b"TAATGA");
                }
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
                seq.push(lut[((st >> 32) as usize) % 4]);
            }
            seq.extend_from_slice(b"TTTCAG");
        }
        seq
    }

    #[test]
    fn streamlined_operon_compact_yeast_and_spliced_alga_classification() {
        if default_model::DEFAULT_MODEL_JSON.is_empty() {
            return;
        }
        let model = EnsembleModel::from_json(default_model::DEFAULT_MODEL_JSON)
            .expect("built-in model JSON must parse");
        let tables = KmerTables::build();

        // Streamlined bacterial operon (high CD, tight spacing, SD RBS) -> prokarya.
        let codons: [&[u8; 3]; 12] = [
            b"GCG", b"CTG", b"GAA", b"AAA", b"ATC", b"CCG", b"GTG", b"ACC", b"GAT", b"TTC", b"GGC",
            b"CAG",
        ];
        let mut bac_seq = Vec::new();
        for g in 0..5 {
            bac_seq.extend_from_slice(b"TTTAAAGGAGGTTAAC");
            bac_seq.extend_from_slice(b"ATG");
            for c in 0..290 {
                bac_seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
            }
            bac_seq.extend_from_slice(b"TAA");
        }
        let bf = extract_features(&bac_seq, &tables);
        let bp = model.predict_with_gate(&bf, None, 0.5, true);
        assert_eq!(bp.class_label, ClassLabel::Prokarya, "bac pred={:?}", bp);
        assert!(bf.prok_structure.prok_structure_score >= 0.70);

        // Compact yeast contig (CD ~0.72, wide intergenic spacers, no SD RBS) -> eukarya.
        let yf = extract_features(&make_compact_yeast_contig(), &tables);
        let yp = model.predict_with_gate(&yf, None, 0.5, true);
        assert!(
            yf.prok_structure.prok_coding_density > 0.65 && yf.prok_structure.prok_coding_density < 0.78,
            "yeast cd={}",
            yf.prok_structure.prok_coding_density
        );
        assert_eq!(yp.class_label, ClassLabel::Eukarya, "yeast pred={:?}", yp);

        // Spliced algal/fungal contig (short exons + GT-AG introns) -> eukarya.
        let af = extract_features(&make_spliced_algal_contig(), &tables);
        let ap = model.predict_with_gate(&af, None, 0.5, true);
        assert_eq!(ap.class_label, ClassLabel::Eukarya, "alga pred={:?}", ap);
        assert!(af.prok_structure.prok_structure_score < 0.15);
    }

    #[test]
    fn threads_1_vs_2_bit_exact_determinism() {
        let model = EnsembleModel::from_json(default_model::DEFAULT_MODEL_JSON)
            .expect("built-in model JSON must parse");
        let codons: [&[u8; 3]; 12] = [
            b"GCG", b"CTG", b"GAA", b"AAA", b"ATC", b"CCG", b"GTG", b"ACC", b"GAT", b"TTC", b"GGC",
            b"CAG",
        ];
        let mut bac_seq = Vec::new();
        for g in 0..4 {
            bac_seq.extend_from_slice(b"TTTAAAGGAGGTTAACATG");
            for c in 0..280 {
                bac_seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
            }
            bac_seq.extend_from_slice(b"TAA");
        }
        let contigs = vec![
            Contig { id: "c_bac".to_string(), seq: bac_seq.clone(), record_index: 0 },
            Contig { id: "c_yeast".to_string(), seq: make_compact_yeast_contig(), record_index: 1 },
            Contig { id: "c_alga".to_string(), seq: make_spliced_algal_contig(), record_index: 2 },
            Contig { id: "c_bac2".to_string(), seq: bac_seq, record_index: 3 },
        ];
        let f1 = extract_all_features(&contigs, 1);
        let f2 = extract_all_features(&contigs, 2);
        assert_eq!(f1.len(), f2.len());
        for (a, b) in f1.iter().zip(f2.iter()) {
            let pa = model.predict_with_gate(a, None, 0.5, true);
            let pb = model.predict_with_gate(b, None, 0.5, true);
            assert_eq!(pa.class_label, pb.class_label);
            assert_eq!(pa.prob_prok.to_bits(), pb.prob_prok.to_bits());
            assert_eq!(pa.prob_euk.to_bits(), pb.prob_euk.to_bits());
            assert_eq!(pa.prob_org.to_bits(), pb.prob_org.to_bits());
            assert_eq!(
                a.prok_structure.prok_structure_score.to_bits(),
                b.prok_structure.prok_structure_score.to_bits()
            );
        }
    }

    #[test]
    fn predict_rejects_split_alias_and_counts_unknown_abstentions() {
        let dir = std::env::temp_dir().join(format!("eukscreen_test_predict_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let split_dir = dir.join("split");
        fs::create_dir_all(&split_dir).unwrap();

        let prok_fa = split_dir.join("prok.fa");
        let rec = ">x\nNNNNNNNNNNNNNNNN\n";
        fs::write(&prok_fa, rec).unwrap();
        let out_tsv = dir.join("out.tsv");

        let alias_args = CliArgs {
            input: Some(prok_fa.clone()),
            output: Some(out_tsv.clone()),
            split_fasta: Some(split_dir.clone()),
            min_len: 1,
            threads: 1,
            ..CliArgs::default()
        };
        let err = run_predict(&alias_args).unwrap_err();
        assert!(err.contains("aliases input FASTA"), "unexpected err: {}", err);
        assert_eq!(fs::read_to_string(&prok_fa).unwrap(), rec);

        // Non-aliasing run on N-only positive-labeled contig writes `unknown` and routes to prok.fa.
        let labels_tsv = dir.join("labels.tsv");
        fs::write(&labels_tsv, "x\teukarya\n").unwrap();
        let clean_split = dir.join("split_ok");
        let ok_args = CliArgs {
            input: Some(prok_fa),
            output: Some(out_tsv.clone()),
            labels: Some(labels_tsv),
            split_fasta: Some(clean_split.clone()),
            min_len: 1,
            threads: 1,
            ..CliArgs::default()
        };
        run_predict(&ok_args).unwrap();
        let tsv_text = fs::read_to_string(&out_tsv).unwrap();
        assert!(tsv_text.contains("x\tunknown\t"), "tsv:\n{}", tsv_text);
        assert!(fs::read_to_string(clean_split.join("prok.fa")).unwrap().contains(">x"));

        let _ = fs::remove_dir_all(&dir);
    }
}
