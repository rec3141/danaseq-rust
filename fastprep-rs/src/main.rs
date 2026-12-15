//! `fastprep-rs`: Zero-dependency pure-Rust single-pass streaming Illumina paired-end preprocessor.
//!
//! Fuses PCR/optical deduplication, adapter trimming (k-mer + mink + hdist=1 + TBO/TPE),
//! PhiX/artifact k-mer filtering, sliding-window k-mer Shannon entropy filtering,
//! Mott quality trimming with strict pair-synchronized minlen, optional overlap merging,
//! and FastQC-style JSON reporting into one streaming pass with native zlib gzip I/O.

mod builtins;
mod dedupe;
mod entropy;
mod fastq;
mod gzip;
mod kmer;
mod merge;
mod qc;
mod trim;

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::io;
use std::path::PathBuf;
use std::sync::mpsc::{self, SyncSender};
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use builtins::{BUILTIN_ADAPTER_SEQS, BUILTIN_ARTIFACT_SEQS, BUILTIN_PHIX_SEQS};
use dedupe::Deduplicator;
use entropy::EntropyFilter;
use fastq::{pairs_match, FastqReader, ReadPair};
use gzip::{read_fasta_sequences, validate_no_path_collisions, AutoWriter};
use kmer::{AdapterIndex, FilterIndex};
use merge::{detect_tbo_insert_size, merge_pair, MergeConfig};
use qc::{QcStats, ReadMetrics};
use trim::{check_quality_filter, quality_trim_record, QTrimMode, QualFilterOutcome};

const BATCH_SIZE: usize = 8192;

#[derive(Clone, Debug)]
enum RefSource {
    Builtin,
    None,
    File(PathBuf),
}

#[derive(Clone, Debug)]
struct Config {
    // Inputs
    in1: Option<PathBuf>,
    in2: Option<PathBuf>,
    interleaved: Option<PathBuf>,

    // Outputs
    out_interleaved: Option<PathBuf>,
    out1: Option<PathBuf>,
    out2: Option<PathBuf>,
    out_merged: Option<PathBuf>,
    qc_json: Option<PathBuf>,

    // Compute & I/O
    threads: usize,
    gzip_level: u8,
    max_pairs: Option<u64>,
    strict_headers: bool,

    // Stage 1: Deduplication
    dedupe: bool,
    optical_dist: i32,
    optical_only: bool,

    // Stage 2: Adapter trimming
    adapters: RefSource,
    adapter_k: usize,
    adapter_mink: usize,
    adapter_hdist: usize,
    tbo: bool,
    tpe: bool,

    // Stage 3: PhiX / artifact / entropy filter
    phix: RefSource,
    artifacts: RefSource,
    filter_k: usize,
    phix_min_hits: usize,
    min_entropy: f64,
    entropy_window: usize,
    entropy_k: usize,

    // Stage 4: Quality trimming, minlen & quality/N-base filter
    qtrim: u8,
    qtrim_mode: QTrimMode,
    minlen: usize,
    qual_filter: bool,
    qualified_quality: u8,
    unqualified_percent_limit: u8,
    n_base_limit: usize,

    // Stage 5: Optional overlap merging
    merge: bool,
    merge_cfg: MergeConfig,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            in1: None,
            in2: None,
            interleaved: None,
            out_interleaved: None,
            out1: None,
            out2: None,
            out_merged: None,
            qc_json: None,
            threads: 4,
            gzip_level: 2,
            max_pairs: None,
            strict_headers: false,
            dedupe: true,
            optical_dist: 100,
            optical_only: false,
            adapters: RefSource::Builtin,
            adapter_k: 23,
            adapter_mink: 11,
            adapter_hdist: 1,
            tbo: true,
            tpe: true,
            phix: RefSource::Builtin,
            artifacts: RefSource::Builtin,
            filter_k: 31,
            phix_min_hits: 1,
            min_entropy: 0.95,
            entropy_window: 50,
            entropy_k: 5,
            qtrim: 10,
            qtrim_mode: QTrimMode::Both,
            minlen: 50,
            qual_filter: true,
            qualified_quality: 15,
            unqualified_percent_limit: 40,
            n_base_limit: 5,
            merge: false,
            merge_cfg: MergeConfig::default(),
        }
    }
}

struct SharedEngine {
    adapter_index: Option<AdapterIndex>,
    filter_index: Option<FilterIndex>,
    entropy_filter: Option<EntropyFilter>,
    tbo: bool,
    tpe: bool,
    phix_min_hits: usize,
    qtrim: u8,
    qtrim_mode: QTrimMode,
    minlen: usize,
    qual_filter: bool,
    qualified_quality: u8,
    unqualified_percent_limit: u8,
    n_base_limit: usize,
    merge: bool,
    merge_cfg: MergeConfig,
    want_interleaved: bool,
    want_split: bool,
    want_merged: bool,
}

struct ProcessedBatch {
    batch_id: usize,
    out_interleaved: Vec<u8>,
    out1: Vec<u8>,
    out2: Vec<u8>,
    out_merged: Vec<u8>,
    qc: QcStats,
}

fn usage_text() -> &'static str {
    "fastprep-rs 0.1.0 — Pure-Rust single-pass streaming Illumina paired-end preprocessor\n\
     \n\
     INPUTS (required: either -1/-2 or --interleaved):\n\
       -1, --in1 <FILE>             Read 1 FASTQ (.fq/.fastq[.gz])\n\
       -2, --in2 <FILE>             Read 2 FASTQ (.fq/.fastq[.gz])\n\
       --interleaved <FILE>         Interleaved paired-end FASTQ (.fq[.gz])\n\
     \n\
     OUTPUTS:\n\
       --out-interleaved <FILE>     Output surviving paired reads interleaved (.fq[.gz])\n\
       --out1 <FILE>                Output surviving R1 reads (.fq[.gz])\n\
       --out2 <FILE>                Output surviving R2 reads (.fq[.gz])\n\
       --out-merged <FILE>          Output merged reads (.fq[.gz]); implies --merge\n\
       --qc-json <FILE>             Write FastQC-style summary statistics JSON\n\
     \n\
     STAGE CONTROLS (standalone fastprep-rs defaults):\n\
       --dedupe / --no-dedupe       Enable/disable canonical PCR+optical dedup [default: on]\n\
       --optical-dist <INT>         Optical tile distance px for native headers [default: 100]\n\
       --optical-only               Only drop optical duplicates (keep distant PCR copies)\n\
       --adapters <builtin|none|FA> Adapter reference [default: builtin]\n\
       --no-adapters                Disable adapter trimming\n\
       --adapter-k <INT>            Adapter k-mer length [default: 23]\n\
       --adapter-mink <INT>         Right-end partial adapter min length [default: 11]\n\
       --adapter-hdist <0|1>        Adapter Hamming mismatch tolerance [default: 1]\n\
       --tbo / --no-tbo             Trim-by-overlap read-through detection [default: on]\n\
       --tpe / --no-tpe             Trim equal-length pairs evenly on adapter hit [default: on]\n\
       --phix <builtin|none|FA>     PhiX contaminant reference [default: builtin]\n\
       --artifacts <builtin|none|FA> Sequencing artifacts reference [default: builtin]\n\
       --no-phix                    Disable PhiX + artifact k-mer filtering\n\
       --filter-k <INT>             PhiX/artifact k-mer length [default: 31]\n\
       --min-entropy <FLOAT>        Min sliding-window k-mer entropy (0=off) [default: 0.95]\n\
       --no-entropy                 Disable low-complexity entropy filter\n\
       --entropy-window <INT>       Entropy sliding window bp [default: 50]\n\
       --entropy-k <INT>            Entropy k-mer length [default: 5]\n\
       --qtrim <INT>                Integer (Q - trimq) Mott Phred threshold, pre-merge (0=off) [default: 10]\n\
       --no-qtrim                   Disable quality trimming\n\
       --qtrim-mode <rl|r|l|none>   Ends to quality-trim [default: rl]\n\
       --minlen <INT>               Pair-synchronized minimum read length [default: 50]\n\
       -q, --qualified-quality <INT>   Phred threshold for a qualified base [default: 15]\n\
       -u, --unqualified-percent-limit <INT> Max % of unqualified bases per read [default: 40]\n\
       -n, --n-base-limit <INT>     Max ambiguous N bases per read [default: 5]\n\
       -Q, --no-qual-filter         Disable per-read unqualified-% and N-base filters\n\
       --merge / --no-merge         Enable/disable paired-end overlap merging [default: off]\n\
       --merge-min-overlap <INT>    Minimum overlap length to merge [default: 12]\n\
       --merge-max-mm-rate <FLOAT>  Max overlap mismatch rate [default: 0.10]\n\
       --merge-strict               Stricter merge thresholds (min_overlap=16, rate=0.05)\n\
     \n\
     NOTES:\n\
       Pipeline order: dedupe -> adapter trim (tbo/tpe) -> PhiX/artifact/entropy filter ->\n\
       pre-merge integer Mott qtrim/minlen -> optional overlap merge. Does not perform\n\
       force-trim-modulo (ftm) or tile quality filtering.\n\
     \n\
     GENERAL:\n\
       -t, --threads <INT>          Worker threads [default: 4]\n\
       --gzip-level <1-9>           Native zlib output compression level [default: 2]\n\
       --max-pairs <INT>            Stop after reading N input pairs (testing/benchmarking)\n\
       --strict-headers             Abort on any normalized pair ID mismatch\n\
       -h, --help                   Show this help message\n\
       -V, --version                Show version"
}

fn print_usage() {
    eprintln!("{}", usage_text());
}

fn parse_ref_source(val: &str) -> RefSource {
    match val.to_ascii_lowercase().as_str() {
        "builtin" | "default" => RefSource::Builtin,
        "none" | "off" | "false" => RefSource::None,
        _ => RefSource::File(PathBuf::from(val)),
    }
}

fn parse_args<I: IntoIterator<Item = String>>(args: I) -> Result<Option<Config>, String> {
    let mut cfg = Config::default();
    let mut it = args.into_iter();
    let _prog = it.next();

    let next_val = |it: &mut std::vec::IntoIter<String>, flag: &str| -> Result<String, String> {
        it.next()
            .ok_or_else(|| format!("missing value for argument {flag}"))
    };

    let vec_args: Vec<String> = it.collect();
    let mut iter = vec_args.into_iter();

    while let Some(arg) = iter.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print_usage();
                return Ok(None);
            }
            "-V" | "--version" => {
                println!("fastprep-rs 0.1.0");
                return Ok(None);
            }
            "-1" | "--in1" => cfg.in1 = Some(PathBuf::from(next_val(&mut iter, &arg)?)),
            "-2" | "--in2" => cfg.in2 = Some(PathBuf::from(next_val(&mut iter, &arg)?)),
            "--interleaved" => cfg.interleaved = Some(PathBuf::from(next_val(&mut iter, &arg)?)),
            "--out-interleaved" => {
                cfg.out_interleaved = Some(PathBuf::from(next_val(&mut iter, &arg)?))
            }
            "--out1" => cfg.out1 = Some(PathBuf::from(next_val(&mut iter, &arg)?)),
            "--out2" => cfg.out2 = Some(PathBuf::from(next_val(&mut iter, &arg)?)),
            "--out-merged" => {
                cfg.out_merged = Some(PathBuf::from(next_val(&mut iter, &arg)?));
                cfg.merge = true;
            }
            "--qc-json" => cfg.qc_json = Some(PathBuf::from(next_val(&mut iter, &arg)?)),
            "-t" | "--threads" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads: {v}"))?
                    .max(1);
            }
            "--gzip-level" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.gzip_level = v
                    .parse::<u8>()
                    .map_err(|_| format!("invalid --gzip-level: {v}"))?
                    .clamp(1, 9);
            }
            "--max-pairs" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.max_pairs = Some(
                    v.parse::<u64>()
                        .map_err(|_| format!("invalid --max-pairs: {v}"))?,
                );
            }
            "--strict-headers" => cfg.strict_headers = true,
            "--dedupe" => cfg.dedupe = true,
            "--no-dedupe" => cfg.dedupe = false,
            "--optical-dist" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.optical_dist = v
                    .parse::<i32>()
                    .map_err(|_| format!("invalid --optical-dist: {v}"))?;
            }
            "--optical-only" => {
                cfg.dedupe = true;
                cfg.optical_only = true;
            }
            "--adapters" => cfg.adapters = parse_ref_source(&next_val(&mut iter, &arg)?),
            "--no-adapters" => {
                cfg.adapters = RefSource::None;
                cfg.tbo = false;
                cfg.tpe = false;
            }
            "--adapter-k" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.adapter_k = v.parse().map_err(|_| format!("invalid --adapter-k: {v}"))?;
            }
            "--adapter-mink" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.adapter_mink = v
                    .parse()
                    .map_err(|_| format!("invalid --adapter-mink: {v}"))?;
            }
            "--adapter-hdist" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.adapter_hdist = v
                    .parse()
                    .map_err(|_| format!("invalid --adapter-hdist: {v}"))?;
            }
            "--tbo" => cfg.tbo = true,
            "--no-tbo" => cfg.tbo = false,
            "--tpe" => cfg.tpe = true,
            "--no-tpe" => cfg.tpe = false,
            "--phix" => cfg.phix = parse_ref_source(&next_val(&mut iter, &arg)?),
            "--artifacts" => cfg.artifacts = parse_ref_source(&next_val(&mut iter, &arg)?),
            "--no-phix" => {
                cfg.phix = RefSource::None;
                cfg.artifacts = RefSource::None;
            }
            "--filter-k" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.filter_k = v.parse().map_err(|_| format!("invalid --filter-k: {v}"))?;
            }
            "--phix-min-hits" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.phix_min_hits = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --phix-min-hits: {v}"))?
                    .max(1);
            }
            "--min-entropy" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.min_entropy = v
                    .parse()
                    .map_err(|_| format!("invalid --min-entropy: {v}"))?;
            }
            "--no-entropy" => cfg.min_entropy = 0.0,
            "--entropy-window" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.entropy_window = v
                    .parse()
                    .map_err(|_| format!("invalid --entropy-window: {v}"))?;
            }
            "--entropy-k" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.entropy_k = v
                    .parse()
                    .map_err(|_| format!("invalid --entropy-k: {v}"))?;
            }
            "--qtrim" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.qtrim = v.parse().map_err(|_| format!("invalid --qtrim: {v}"))?;
                if cfg.qtrim == 0 {
                    cfg.qtrim_mode = QTrimMode::None;
                }
            }
            "--no-qtrim" => {
                cfg.qtrim = 0;
                cfg.qtrim_mode = QTrimMode::None;
            }
            "--qtrim-mode" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.qtrim_mode = QTrimMode::parse(&v)
                    .ok_or_else(|| format!("invalid --qtrim-mode (use rl|r|l|none): {v}"))?;
            }
            "--minlen" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.minlen = v.parse().map_err(|_| format!("invalid --minlen: {v}"))?;
            }
            "-q" | "--qualified-quality" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.qualified_quality = v
                    .parse()
                    .map_err(|_| format!("invalid --qualified-quality: {v}"))?;
            }
            "-u" | "--unqualified-percent-limit" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.unqualified_percent_limit = v
                    .parse::<u8>()
                    .map_err(|_| format!("invalid --unqualified-percent-limit: {v}"))?
                    .min(100);
            }
            "-n" | "--n-base-limit" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.n_base_limit = v
                    .parse()
                    .map_err(|_| format!("invalid --n-base-limit: {v}"))?;
            }
            "-Q" | "--no-qual-filter" => {
                cfg.qual_filter = false;
            }
            "--merge" => cfg.merge = true,
            "--no-merge" => cfg.merge = false,
            "--merge-min-overlap" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.merge_cfg.min_overlap = v
                    .parse()
                    .map_err(|_| format!("invalid --merge-min-overlap: {v}"))?;
            }
            "--merge-max-mm-rate" => {
                let v = next_val(&mut iter, &arg)?;
                cfg.merge_cfg.max_mismatch_rate = v
                    .parse()
                    .map_err(|_| format!("invalid --merge-max-mm-rate: {v}"))?;
            }
            "--merge-strict" => {
                cfg.merge = true;
                cfg.merge_cfg.min_overlap = 16;
                cfg.merge_cfg.max_mismatch_rate = 0.05;
                cfg.merge_cfg.max_mismatches = 8;
                cfg.merge_cfg.min_score_margin = 10.0;
            }
            other => return Err(format!("unknown argument: {other}")),
        }
    }

    // Validate input specification
    let has_split_in = cfg.in1.is_some() || cfg.in2.is_some();
    let has_inter_in = cfg.interleaved.is_some();
    if has_split_in && has_inter_in {
        return Err("specify either -1/-2 OR --interleaved, not both".to_string());
    }
    if has_split_in && (cfg.in1.is_none() || cfg.in2.is_none()) {
        return Err("both -1 and -2 are required for paired-file input".to_string());
    }
    if !has_split_in && !has_inter_in {
        return Err("missing input: specify -1 <r1> -2 <r2> or --interleaved <in>".to_string());
    }
    if cfg.out1.is_some() != cfg.out2.is_some() {
        return Err("both --out1 and --out2 must be provided together".to_string());
    }
    Ok(Some(cfg))
}

fn build_engine(cfg: &Config) -> io::Result<SharedEngine> {
    // Build adapter index
    let adapter_index = match &cfg.adapters {
        RefSource::None => None,
        RefSource::Builtin => {
            let seqs: Vec<&[u8]> = BUILTIN_ADAPTER_SEQS.iter().map(|s| s.as_bytes()).collect();
            Some(AdapterIndex::build(
                &seqs,
                cfg.adapter_k,
                cfg.adapter_mink,
                cfg.adapter_hdist,
            ))
        }
        RefSource::File(p) => {
            let owned = read_fasta_sequences(p)?;
            let refs: Vec<&[u8]> = owned.iter().map(|v| v.as_slice()).collect();
            Some(AdapterIndex::build(
                &refs,
                cfg.adapter_k,
                cfg.adapter_mink,
                cfg.adapter_hdist,
            ))
        }
    };

    // Build PhiX + artifact k-mer filter index
    let mut filter_owned: Vec<Vec<u8>> = Vec::new();
    match &cfg.phix {
        RefSource::None => {}
        RefSource::Builtin => {
            for s in BUILTIN_PHIX_SEQS {
                filter_owned.push(s.as_bytes().to_vec());
            }
        }
        RefSource::File(p) => {
            filter_owned.extend(read_fasta_sequences(p)?);
        }
    }
    match &cfg.artifacts {
        RefSource::None => {}
        RefSource::Builtin => {
            for s in BUILTIN_ARTIFACT_SEQS {
                filter_owned.push(s.as_bytes().to_vec());
            }
        }
        RefSource::File(p) => {
            filter_owned.extend(read_fasta_sequences(p)?);
        }
    }
    let filter_index = if filter_owned.is_empty() {
        None
    } else {
        let refs: Vec<&[u8]> = filter_owned.iter().map(|v| v.as_slice()).collect();
        Some(FilterIndex::build(&refs, cfg.filter_k))
    };

    let entropy_filter = if cfg.min_entropy > 0.0 {
        Some(EntropyFilter::new(
            cfg.entropy_window,
            cfg.entropy_k,
            cfg.min_entropy,
        ))
    } else {
        None
    };

    Ok(SharedEngine {
        adapter_index,
        filter_index,
        entropy_filter,
        tbo: cfg.tbo,
        tpe: cfg.tpe,
        phix_min_hits: cfg.phix_min_hits,
        qtrim: cfg.qtrim,
        qtrim_mode: cfg.qtrim_mode,
        minlen: cfg.minlen,
        qual_filter: cfg.qual_filter,
        qualified_quality: cfg.qualified_quality,
        unqualified_percent_limit: cfg.unqualified_percent_limit,
        n_base_limit: cfg.n_base_limit,
        merge: cfg.merge,
        merge_cfg: cfg.merge_cfg,
        want_interleaved: cfg.out_interleaved.is_some(),
        want_split: cfg.out1.is_some() && cfg.out2.is_some(),
        want_merged: cfg.out_merged.is_some(),
    })
}

/// Process a batch of deduplicated read pairs through all fused stages in one pass.
fn process_batch(batch_id: usize, pairs: Vec<ReadPair>, eng: &SharedEngine) -> ProcessedBatch {
    let mut qc = QcStats::default();
    let est_bytes = pairs.len() * 400;
    let mut out_interleaved = if eng.want_interleaved {
        Vec::with_capacity(est_bytes)
    } else {
        Vec::new()
    };
    let mut out1 = if eng.want_split {
        Vec::with_capacity(est_bytes / 2)
    } else {
        Vec::new()
    };
    let mut out2 = if eng.want_split {
        Vec::with_capacity(est_bytes / 2)
    } else {
        Vec::new()
    };
    let mut out_merged = if eng.want_merged {
        Vec::with_capacity(est_bytes / 4)
    } else {
        Vec::new()
    };

    for mut pair in pairs {
        // Record pre-QC stats for surviving (post-dedupe) input reads
        qc.pre_qc.record(&pair.r1);
        qc.pre_qc.record(&pair.r2);

        let orig_len1 = pair.r1.len();
        let orig_len2 = pair.r2.len();

        // Stage 2: Adapter trimming (TBO read-through + k-mer/mink/hdist=1 + TPE)
        if eng.tbo {
            if let Some(ins) = detect_tbo_insert_size(&pair.r1.seq, &pair.r2.seq) {
                let t1 = pair.r1.len().saturating_sub(ins);
                let t2 = pair.r2.len().saturating_sub(ins);
                if t1 > 0 || t2 > 0 {
                    if t1 > 0 {
                        pair.r1.seq.truncate(ins);
                        pair.r1.qual.truncate(ins);
                    }
                    if t2 > 0 {
                        pair.r2.seq.truncate(ins);
                        pair.r2.qual.truncate(ins);
                    }
                    qc.tbo_pairs_trimmed += 1;
                    qc.adapter_bases_trimmed += (t1 + t2) as u64;
                }
            }
        }

        if let Some(ref ad) = eng.adapter_index {
            let mut trimmed_any = false;
            if let Some(pos1) = ad.find_right_trim_pos(&pair.r1.seq) {
                let removed = pair.r1.len() - pos1;
                pair.r1.seq.truncate(pos1);
                pair.r1.qual.truncate(pos1);
                qc.r1_adapter_trimmed += 1;
                qc.adapter_bases_trimmed += removed as u64;
                trimmed_any = true;
            }
            if let Some(pos2) = ad.find_right_trim_pos(&pair.r2.seq) {
                let removed = pair.r2.len() - pos2;
                pair.r2.seq.truncate(pos2);
                pair.r2.qual.truncate(pos2);
                qc.r2_adapter_trimmed += 1;
                qc.adapter_bases_trimmed += removed as u64;
                trimmed_any = true;
            }
            // TPE: when both mates started at equal length and one hit adapter, trim both evenly
            if eng.tpe && trimmed_any && orig_len1 == orig_len2 && pair.r1.len() != pair.r2.len() {
                let target = pair.r1.len().min(pair.r2.len());
                let extra = (pair.r1.len() - target) + (pair.r2.len() - target);
                pair.r1.seq.truncate(target);
                pair.r1.qual.truncate(target);
                pair.r2.seq.truncate(target);
                pair.r2.qual.truncate(target);
                qc.tpe_pairs_trimmed += 1;
                qc.adapter_bases_trimmed += extra as u64;
            }
        }

        // Stage 3: PhiX / artifact k=31 filter + sliding-window k-mer Shannon entropy filter
        if let Some(ref flt) = eng.filter_index {
            if flt.matches(&pair.r1.seq, eng.phix_min_hits)
                || flt.matches(&pair.r2.seq, eng.phix_min_hits)
            {
                qc.phix_artifact_pairs_removed += 1;
                continue;
            }
        }
        if let Some(ref ent) = eng.entropy_filter {
            if !ent.passes(&pair.r1.seq) || !ent.passes(&pair.r2.seq) {
                qc.low_entropy_pairs_removed += 1;
                continue;
            }
        }
        qc.pairs_after_filter += 1;

        // Stage 4: Mott Phred quality trimming + strict pair-sync minlen filter
        if eng.qtrim > 0 && eng.qtrim_mode != QTrimMode::None {
            let q1 = quality_trim_record(&mut pair.r1, eng.qtrim, eng.qtrim_mode);
            let q2 = quality_trim_record(&mut pair.r2, eng.qtrim, eng.qtrim_mode);
            qc.qtrim_bases_trimmed += (q1 + q2) as u64;
        }
        if pair.r1.len() < eng.minlen || pair.r2.len() < eng.minlen {
            qc.minlen_pairs_removed += 1;
            continue;
        }
        if eng.qual_filter {
            let f1 = check_quality_filter(
                &pair.r1,
                eng.qualified_quality,
                eng.unqualified_percent_limit,
                eng.n_base_limit,
            );
            let f2 = check_quality_filter(
                &pair.r2,
                eng.qualified_quality,
                eng.unqualified_percent_limit,
                eng.n_base_limit,
            );
            match (f1, f2) {
                (QualFilterOutcome::Pass, QualFilterOutcome::Pass) => {}
                (QualFilterOutcome::LowQuality, _) | (_, QualFilterOutcome::LowQuality) => {
                    qc.low_quality_pairs_removed += 1;
                    continue;
                }
                (QualFilterOutcome::TooManyN, _) | (_, QualFilterOutcome::TooManyN) => {
                    qc.too_many_n_pairs_removed += 1;
                    continue;
                }
            }
        }
        qc.pairs_after_qtrim += 1;

        // Stage 5: Optional paired-end overlap merging
        if eng.merge {
            if let Some((merged_rec, ins)) = merge_pair(&pair.r1, &pair.r2, &eng.merge_cfg) {
                qc.merged_pairs += 1;
                qc.record_insert_size(ins);
                qc.post_merged_qc.record(&merged_rec);
                if eng.want_merged {
                    merged_rec.write_to_buf(&mut out_merged);
                }
                continue;
            }
        }

        qc.unmerged_pairs += 1;
        qc.post_qc.record(&pair.r1);
        qc.post_qc.record(&pair.r2);
        if eng.want_interleaved {
            pair.r1.write_to_buf(&mut out_interleaved);
            pair.r2.write_to_buf(&mut out_interleaved);
        }
        if eng.want_split {
            pair.r1.write_to_buf(&mut out1);
            pair.r2.write_to_buf(&mut out2);
        }
    }

    ProcessedBatch {
        batch_id,
        out_interleaved,
        out1,
        out2,
        out_merged,
        qc,
    }
}

/// Spawn a dedicated background writer thread so gzip compression overlaps with compute.
fn spawn_writer_thread(
    path: PathBuf,
    gzip_level: u8,
) -> io::Result<(SyncSender<Vec<u8>>, thread::JoinHandle<io::Result<()>>)> {
    let mut writer = AutoWriter::create(&path, gzip_level)?;
    let (tx, rx) = mpsc::sync_channel::<Vec<u8>>(4);
    let handle = thread::spawn(move || -> io::Result<()> {
        for chunk in rx {
            if !chunk.is_empty() {
                writer.write_all(&chunk)?;
            }
        }
        writer.finish()
    });
    Ok((tx, handle))
}

/// Spawn lockstep pair reader thread(s), delivering paired batches of up to `BATCH_SIZE`.
fn spawn_pair_reader(
    cfg: &Config,
) -> io::Result<(
    mpsc::Receiver<io::Result<Vec<ReadPair>>>,
    thread::JoinHandle<()>,
)> {
    let (tx, rx) = mpsc::sync_channel::<io::Result<Vec<ReadPair>>>(4);
    let max_pairs = cfg.max_pairs;

    if let Some(ref inter_path) = cfg.interleaved {
        let p = inter_path.clone();
        let handle = thread::spawn(move || {
            let mut reader = match FastqReader::open(&p) {
                Ok(r) => r,
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            };
            let mut emitted: u64 = 0;
            loop {
                let want_pairs = match max_pairs {
                    Some(lim) => {
                        if emitted >= lim {
                            break;
                        }
                        ((lim - emitted) as usize).min(BATCH_SIZE)
                    }
                    None => BATCH_SIZE,
                };
                match reader.read_batch(want_pairs * 2) {
                    Ok(recs) => {
                        if recs.is_empty() {
                            break;
                        }
                        if recs.len() % 2 != 0 {
                            let _ = tx.send(Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                "interleaved FASTQ ended with an odd number of records (orphaned R1)",
                            )));
                            return;
                        }
                        let mut pairs = Vec::with_capacity(recs.len() / 2);
                        let mut it = recs.into_iter();
                        while let (Some(r1), Some(r2)) = (it.next(), it.next()) {
                            pairs.push(ReadPair { r1, r2 });
                        }
                        emitted += pairs.len() as u64;
                        if tx.send(Ok(pairs)).is_err() {
                            return;
                        }
                    }
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                }
            }
        });
        Ok((rx, handle))
    } else {
        let p1 = cfg.in1.clone().unwrap();
        let p2 = cfg.in2.clone().unwrap();
        let handle = thread::spawn(move || {
            // Decompress R1 and R2 concurrently on two reader threads.
            let (tx1, rx1) = mpsc::sync_channel::<io::Result<Vec<fastq::FastqRecord>>>(4);
            let (tx2, rx2) = mpsc::sync_channel::<io::Result<Vec<fastq::FastqRecord>>>(4);

            let t1 = thread::spawn(move || {
                let mut r1 = match FastqReader::open(&p1) {
                    Ok(r) => r,
                    Err(e) => {
                        let _ = tx1.send(Err(e));
                        return;
                    }
                };
                let mut sent = 0u64;
                loop {
                    let want = match max_pairs {
                        Some(lim) if sent >= lim => break,
                        Some(lim) => ((lim - sent) as usize).min(BATCH_SIZE),
                        None => BATCH_SIZE,
                    };
                    match r1.read_batch(want) {
                        Ok(v) if v.is_empty() => break,
                        Ok(v) => {
                            sent += v.len() as u64;
                            if tx1.send(Ok(v)).is_err() {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = tx1.send(Err(e));
                            break;
                        }
                    }
                }
            });

            let t2 = thread::spawn(move || {
                let mut r2 = match FastqReader::open(&p2) {
                    Ok(r) => r,
                    Err(e) => {
                        let _ = tx2.send(Err(e));
                        return;
                    }
                };
                let mut sent = 0u64;
                loop {
                    let want = match max_pairs {
                        Some(lim) if sent >= lim => break,
                        Some(lim) => ((lim - sent) as usize).min(BATCH_SIZE),
                        None => BATCH_SIZE,
                    };
                    match r2.read_batch(want) {
                        Ok(v) if v.is_empty() => break,
                        Ok(v) => {
                            sent += v.len() as u64;
                            if tx2.send(Ok(v)).is_err() {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = tx2.send(Err(e));
                            break;
                        }
                    }
                }
            });

            loop {
                let b1 = rx1.recv().ok();
                if let Some(Err(e)) = b1 {
                    let _ = tx.send(Err(e));
                    break;
                }
                let b2 = rx2.recv().ok();
                match (b1, b2) {
                    (None, None) => break,
                    (Some(Err(e)), _) | (_, Some(Err(e))) => {
                        let _ = tx.send(Err(e));
                        break;
                    }
                    (Some(Ok(v1)), Some(Ok(v2))) => {
                        if v1.len() != v2.len() {
                            let _ = tx.send(Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!(
                                    "paired FASTQ record count mismatch: R1 has {} records vs R2 {}",
                                    v1.len(),
                                    v2.len()
                                ),
                            )));
                            break;
                        }
                        let pairs: Vec<ReadPair> = v1
                            .into_iter()
                            .zip(v2)
                            .map(|(r1, r2)| ReadPair { r1, r2 })
                            .collect();
                        if tx.send(Ok(pairs)).is_err() {
                            break;
                        }
                    }
                    (Some(Ok(_)), None) | (None, Some(Ok(_))) => {
                        let _ = tx.send(Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "R1 and R2 FASTQ files have unequal numbers of records",
                        )));
                        break;
                    }
                }
            }
            drop(rx1);
            drop(rx2);
            let _ = t1.join();
            let _ = t2.join();
        });
        Ok((rx, handle))
    }
}

fn validate_pipeline_paths(cfg: &Config) -> io::Result<()> {
    let mut inputs: Vec<&PathBuf> = Vec::new();
    for opt in [&cfg.in1, &cfg.in2, &cfg.interleaved] {
        if let Some(ref p) = opt {
            inputs.push(p);
        }
    }
    for rs in [&cfg.adapters, &cfg.phix, &cfg.artifacts] {
        if let RefSource::File(ref p) = rs {
            inputs.push(p);
        }
    }
    let mut outputs: Vec<&PathBuf> = Vec::new();
    for opt in [
        &cfg.out_interleaved,
        &cfg.out1,
        &cfg.out2,
        &cfg.out_merged,
        &cfg.qc_json,
    ] {
        if let Some(ref p) = opt {
            outputs.push(p);
        }
    }
    validate_no_path_collisions(&inputs, &outputs)
}

fn run_pipeline(cfg: &Config) -> io::Result<QcStats> {
    let t_start = Instant::now();
    validate_pipeline_paths(cfg)?;
    let engine = Arc::new(build_engine(cfg)?);

    // Spawn dedicated output writer threads so gzip compression runs concurrently.
    let mut w_inter = if let Some(ref p) = cfg.out_interleaved {
        Some(spawn_writer_thread(p.clone(), cfg.gzip_level)?)
    } else {
        None
    };
    let mut w_out1 = if let Some(ref p) = cfg.out1 {
        Some(spawn_writer_thread(p.clone(), cfg.gzip_level)?)
    } else {
        None
    };
    let mut w_out2 = if let Some(ref p) = cfg.out2 {
        Some(spawn_writer_thread(p.clone(), cfg.gzip_level)?)
    } else {
        None
    };
    let mut w_merged = if let Some(ref p) = cfg.out_merged {
        Some(spawn_writer_thread(p.clone(), cfg.gzip_level)?)
    } else {
        None
    };

    // Spawn ordered output collector thread.
    let (res_tx, res_rx) = mpsc::sync_channel::<ProcessedBatch>(cfg.threads * 2 + 2);
    let tx_inter = w_inter.as_ref().map(|(tx, _)| tx.clone());
    let tx_out1 = w_out1.as_ref().map(|(tx, _)| tx.clone());
    let tx_out2 = w_out2.as_ref().map(|(tx, _)| tx.clone());
    let tx_merged = w_merged.as_ref().map(|(tx, _)| tx.clone());

    // Drop our local sender clones inside `w_*` only after collector finishes; take them into collector.
    let h_inter = w_inter.take().map(|(_, h)| h);
    let h_out1 = w_out1.take().map(|(_, h)| h);
    let h_out2 = w_out2.take().map(|(_, h)| h);
    let h_merged = w_merged.take().map(|(_, h)| h);

    let collector_handle = thread::spawn(move || -> io::Result<QcStats> {
        let mut next_id = 0usize;
        let mut pending: BTreeMap<usize, ProcessedBatch> = BTreeMap::new();
        let mut worker_qc = QcStats::default();

        for batch in res_rx {
            pending.insert(batch.batch_id, batch);
            while let Some(b) = pending.remove(&next_id) {
                worker_qc.merge(&b.qc);
                if let Some(ref tx) = tx_inter {
                    if !b.out_interleaved.is_empty() {
                        tx.send(b.out_interleaved).map_err(|_| {
                            io::Error::new(io::ErrorKind::BrokenPipe, "interleaved writer failed")
                        })?;
                    }
                }
                if let Some(ref tx) = tx_out1 {
                    if !b.out1.is_empty() {
                        tx.send(b.out1).map_err(|_| {
                            io::Error::new(io::ErrorKind::BrokenPipe, "out1 writer failed")
                        })?;
                    }
                }
                if let Some(ref tx) = tx_out2 {
                    if !b.out2.is_empty() {
                        tx.send(b.out2).map_err(|_| {
                            io::Error::new(io::ErrorKind::BrokenPipe, "out2 writer failed")
                        })?;
                    }
                }
                if let Some(ref tx) = tx_merged {
                    if !b.out_merged.is_empty() {
                        tx.send(b.out_merged).map_err(|_| {
                            io::Error::new(io::ErrorKind::BrokenPipe, "merged writer failed")
                        })?;
                    }
                }
                next_id += 1;
            }
        }
        Ok(worker_qc)
    });

    // Spawn worker threads with per-worker bounded channels (lock-free round-robin dispatch).
    let n_workers = cfg.threads.max(1);
    let mut worker_txs = Vec::with_capacity(n_workers);
    let mut worker_handles = Vec::with_capacity(n_workers);
    for _ in 0..n_workers {
        let (w_tx, w_rx) = mpsc::sync_channel::<(usize, Vec<ReadPair>)>(2);
        let eng = Arc::clone(&engine);
        let out_tx = res_tx.clone();
        let handle = thread::spawn(move || {
            for (batch_id, pairs) in w_rx {
                let processed = process_batch(batch_id, pairs, &eng);
                if out_tx.send(processed).is_err() {
                    break;
                }
            }
        });
        worker_txs.push(w_tx);
        worker_handles.push(handle);
    }
    drop(res_tx);

    // Stream batches from reader, run pair audit + deduplication, dispatch to workers.
    let (pair_rx, reader_handle) = spawn_pair_reader(cfg)?;
    let mut dedup = if cfg.dedupe {
        Some(Deduplicator::new(65_536, cfg.optical_dist, cfg.optical_only))
    } else {
        None
    };

    let mut coord_qc = QcStats::default();
    let mut dropped_dup_pre_qc = ReadMetrics::default();
    let mut batch_id = 0usize;
    let mut read_err: Option<io::Error> = None;

    for batch_res in pair_rx {
        let batch = match batch_res {
            Ok(b) => b,
            Err(e) => {
                read_err = Some(e);
                break;
            }
        };

        coord_qc.raw_pairs += batch.len() as u64;
        for pair in &batch {
            if pairs_match(&pair.r1.header, &pair.r2.header) {
                coord_qc.pair_id_matches += 1;
            } else {
                coord_qc.pair_id_mismatches += 1;
                if cfg.strict_headers {
                    read_err = Some(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "pair header ID mismatch: '{}' vs '{}'",
                            String::from_utf8_lossy(&pair.r1.header),
                            String::from_utf8_lossy(&pair.r2.header)
                        ),
                    ));
                    break;
                }
            }
        }
        if read_err.is_some() {
            break;
        }

        let kept_batch = if let Some(ref mut d) = dedup {
            let (flags, dstats) = d.evaluate_batch(&batch);
            coord_qc.pcr_duplicates_removed += dstats.pcr_dups;
            coord_qc.optical_duplicates_removed += dstats.optical_dups;
            coord_qc.pairs_after_dedupe += dstats.kept;
            coord_qc.native_illumina_headers += dstats.native_coords_seen;
            coord_qc.sra_or_other_headers += dstats.non_native_headers_seen;

            let mut kept = Vec::with_capacity(dstats.kept as usize);
            for (pair, keep) in batch.into_iter().zip(flags) {
                if keep {
                    kept.push(pair);
                } else {
                    dropped_dup_pre_qc.record(&pair.r1);
                    dropped_dup_pre_qc.record(&pair.r2);
                }
            }
            kept
        } else {
            for pair in &batch {
                if fastq::parse_illumina_coord(&pair.r1.header).is_some() {
                    coord_qc.native_illumina_headers += 1;
                } else {
                    coord_qc.sra_or_other_headers += 1;
                }
            }
            coord_qc.pairs_after_dedupe += batch.len() as u64;
            batch
        };

        let target_worker = batch_id % n_workers;
        if worker_txs[target_worker].send((batch_id, kept_batch)).is_err() {
            break;
        }
        batch_id += 1;
    }

    // Close worker channels and join everything cleanly.
    drop(worker_txs);
    for h in worker_handles {
        let _ = h.join();
    }
    let _ = reader_handle.join();

    let worker_qc = collector_handle
        .join()
        .map_err(|_| io::Error::new(io::ErrorKind::Other, "collector thread panicked"))??;

    // Join background writer threads and propagate any gzip/I/O errors.
    for h in [h_inter, h_out1, h_out2, h_merged].into_iter().flatten() {
        h.join()
            .map_err(|_| io::Error::new(io::ErrorKind::Other, "writer thread panicked"))??;
    }

    if let Some(e) = read_err {
        return Err(e);
    }

    let mut total_qc = coord_qc;
    total_qc.pre_qc.merge(&dropped_dup_pre_qc);
    total_qc.merge(&worker_qc);

    let wall_secs = t_start.elapsed().as_secs_f64();
    if let Some(ref json_path) = cfg.qc_json {
        let json_str = total_qc.to_json(wall_secs, cfg.threads);
        fs::write(json_path, json_str)?;
    }

    let rate = if wall_secs > 0.0 {
        total_qc.raw_pairs as f64 / wall_secs / 1e6
    } else {
        0.0
    };
    eprintln!(
        "[fastprep-rs] done in {:.2}s ({:.3} M pairs/s, {} threads) | in={} -> dedupe={} (pcr={}, opt={}) -> filter={} (phix={}, low_ent={}) -> qtrim={} (minlen={}, lowq={}, nbase={}) | merged={} unmerged={} | pair_mismatches={}",
        wall_secs,
        rate,
        cfg.threads,
        total_qc.raw_pairs,
        total_qc.pairs_after_dedupe,
        total_qc.pcr_duplicates_removed,
        total_qc.optical_duplicates_removed,
        total_qc.pairs_after_filter,
        total_qc.phix_artifact_pairs_removed,
        total_qc.low_entropy_pairs_removed,
        total_qc.pairs_after_qtrim,
        total_qc.minlen_pairs_removed,
        total_qc.low_quality_pairs_removed,
        total_qc.too_many_n_pairs_removed,
        total_qc.merged_pairs,
        total_qc.unmerged_pairs,
        total_qc.pair_id_mismatches,
    );

    Ok(total_qc)
}

fn main() {
    let cfg = match parse_args(env::args()) {
        Ok(Some(c)) => c,
        Ok(None) => return,
        Err(msg) => {
            eprintln!("error: {msg}");
            eprintln!("run with --help for usage");
            std::process::exit(2);
        }
    };

    if let Err(e) = run_pipeline(&cfg) {
        eprintln!("fatal: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq::revcomp;

    fn prng_seq(seed: &mut u64, len: usize) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut s = Vec::with_capacity(len);
        for _ in 0..len {
            *seed ^= *seed << 13;
            *seed ^= *seed >> 7;
            *seed ^= *seed << 17;
            s.push(bases[(*seed as usize) & 3]);
        }
        s
    }

    #[test]
    fn test_end_to_end_synthetic_spikein_pipeline_gzip() {
        let dir = env::temp_dir().join(format!("fastprep_rs_e2e_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let in1 = dir.join("r1.fq.gz");
        let in2 = dir.join("r2.fq.gz");
        let out_inter = dir.join("out.interleaved.fq.gz");
        let out_merged = dir.join("out.merged.fq.gz");
        let qc_json = dir.join("qc.json");

        let mut seed = 0xdeadbeefcafebabeu64;
        let mut w1 = AutoWriter::create(&in1, 2).unwrap();
        let mut w2 = AutoWriter::create(&in2, 2).unwrap();

        let write_pair = |w1: &mut AutoWriter,
                          w2: &mut AutoWriter,
                          h1: &str,
                          s1: &[u8],
                          q1: &[u8],
                          h2: &str,
                          s2: &[u8],
                          q2: &[u8]| {
            w1.write_all(format!("@{h1}\n").as_bytes()).unwrap();
            w1.write_all(s1).unwrap();
            w1.write_all(b"\n+\n").unwrap();
            w1.write_all(q1).unwrap();
            w1.write_all(b"\n").unwrap();

            w2.write_all(format!("@{h2}\n").as_bytes()).unwrap();
            w2.write_all(s2).unwrap();
            w2.write_all(b"\n+\n").unwrap();
            w2.write_all(q2).unwrap();
            w2.write_all(b"\n").unwrap();
        };

        // 1. Clean non-overlapping pair with mixed SRA headers (/1 vs space comment)
        let clean1 = prng_seq(&mut seed, 150);
        let clean2 = prng_seq(&mut seed, 150);
        let q150 = vec![b'F'; 150];
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.1/1",
            &clean1,
            &q150,
            "ERR999.1 NS500:1:FC:1:1101:100:200 length=150",
            &clean2,
            &q150,
        );

        // 2. Exact PCR duplicate of pair 1 with LOWER quality (must be dropped)
        let q150_low = vec![b'5'; 150];
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.2/1",
            &clean1,
            &q150_low,
            "ERR999.2 NS500:1:FC:1:1101:900:900 length=150",
            &clean2,
            &q150_low,
        );

        // 3. PhiX174 spike-in (must be dropped by k=31 filter)
        let phix1 = &BUILTIN_PHIX_SEQS[0].as_bytes()[200..350];
        let phix2 = revcomp(&BUILTIN_PHIX_SEQS[0].as_bytes()[400..550]);
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.3 3 length=150",
            phix1,
            &q150,
            "ERR999.3 3 length=150",
            &phix2,
            &q150,
        );

        // 4. Low-entropy poly-A/dinucleotide spike-in (must be dropped by entropy>=0.95)
        let low_ent: Vec<u8> = b"AC".iter().copied().cycle().take(150).collect();
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.4 4 length=150",
            &low_ent,
            &q150,
            "ERR999.4 4 length=150",
            &clean2,
            &q150,
        );

        // 5. Adapter-contaminated pair (115 bp bio + 35 bp TruSeq adapter; must be trimmed & survive)
        let mut ad1 = prng_seq(&mut seed, 115);
        ad1.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACA");
        let mut ad2 = prng_seq(&mut seed, 115);
        ad2.extend_from_slice(b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAG");
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.5/1",
            &ad1,
            &q150,
            "ERR999.5/2",
            &ad2,
            &q150,
        );

        // 6. Low-quality R2 (R1 clean, R2 all Q2 -> must drop BOTH mates under pair-sync minlen)
        let q150_bad = vec![b'#'; 150];
        let qtrim1 = prng_seq(&mut seed, 150);
        let qtrim2 = prng_seq(&mut seed, 150);
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.6/1",
            &qtrim1,
            &q150,
            "ERR999.6/2",
            &qtrim2,
            &q150_bad,
        );

        // 7. Overlapping pair (220 bp fragment -> 150 bp R1 + 150 bp R2 = 80 bp overlap; must merge)
        let frag = prng_seq(&mut seed, 220);
        let ov1 = &frag[..150];
        let ov2 = revcomp(&frag[70..220]);
        write_pair(
            &mut w1,
            &mut w2,
            "ERR999.7 7 length=150",
            ov1,
            &q150,
            "ERR999.7 7 length=150",
            &ov2,
            &q150,
        );

        w1.finish().unwrap();
        w2.finish().unwrap();

        let mut cfg = Config::default();
        cfg.in1 = Some(in1);
        cfg.in2 = Some(in2);
        cfg.out_interleaved = Some(out_inter.clone());
        cfg.out_merged = Some(out_merged.clone());
        cfg.qc_json = Some(qc_json.clone());
        cfg.merge = true;
        cfg.threads = 2;

        let stats = run_pipeline(&cfg).unwrap();
        assert_eq!(stats.raw_pairs, 7);
        assert_eq!(stats.pair_id_mismatches, 0);
        assert_eq!(stats.pcr_duplicates_removed, 1);
        assert_eq!(stats.pairs_after_dedupe, 6);
        assert_eq!(stats.phix_artifact_pairs_removed, 1);
        assert_eq!(stats.low_entropy_pairs_removed, 1);
        assert_eq!(stats.pairs_after_filter, 4);
        assert_eq!(stats.minlen_pairs_removed, 1);
        assert_eq!(stats.pairs_after_qtrim, 3);
        assert_eq!(stats.merged_pairs, 1);
        assert_eq!(stats.unmerged_pairs, 2);
        assert!(stats.r1_adapter_trimmed >= 1 && stats.r2_adapter_trimmed >= 1);

        // Verify output gzipped interleaved file has exactly 2 pairs = 4 records, properly paired
        let mut ir = FastqReader::open(&out_inter).unwrap();
        let irecs = ir.read_batch(100).unwrap();
        assert_eq!(irecs.len(), 4);
        assert!(pairs_match(&irecs[0].header, &irecs[1].header));
        assert!(pairs_match(&irecs[2].header, &irecs[3].header));
        // Adapter-trimmed pair (ERR999.5) must be trimmed cleanly of adapter sequence (<= 115 bp, >= 110 bp)
        // and both mates trimmed evenly by TPE
        assert!(irecs[2].len() <= 115 && irecs[2].len() >= 110);
        assert_eq!(irecs[2].len(), irecs[3].len());
        assert!(!irecs[2].seq.windows(12).any(|w| w == b"AGATCGGAAGAG"));

        // Verify merged output has exact 220 bp reconstructed fragment
        let mut mr = FastqReader::open(&out_merged).unwrap();
        let mrecs = mr.read_batch(100).unwrap();
        assert_eq!(mrecs.len(), 1);
        assert_eq!(mrecs[0].seq, frag);

        // Verify QC JSON exists and parses structurally
        let jtxt = fs::read_to_string(&qc_json).unwrap();
        assert!(jtxt.contains("\"tool\": \"fastprep-rs\""));
        assert!(jtxt.contains("\"pair_id_mismatches\": 0"));

        // Verify interleaved -> split --out1/--out2 round-trip preserves exact pairing
        let out_r1 = dir.join("split_r1.fq.gz");
        let out_r2 = dir.join("split_r2.fq.gz");
        let mut cfg2 = Config::default();
        cfg2.interleaved = Some(out_inter.clone());
        cfg2.out1 = Some(out_r1.clone());
        cfg2.out2 = Some(out_r2.clone());
        cfg2.threads = 2;
        let stats2 = run_pipeline(&cfg2).unwrap();
        assert_eq!(stats2.raw_pairs, 2);
        assert_eq!(stats2.pair_id_mismatches, 0);
        assert_eq!(stats2.unmerged_pairs, 2);
        let r1_split = FastqReader::open(&out_r1).unwrap().read_batch(10).unwrap();
        let r2_split = FastqReader::open(&out_r2).unwrap().read_batch(10).unwrap();
        assert_eq!(r1_split.len(), 2);
        assert_eq!(r2_split.len(), 2);
        for (a, b) in r1_split.iter().zip(r2_split.iter()) {
            assert!(pairs_match(&a.header, &b.header));
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_unequal_pair_files_error_cleanly() {
        let dir = env::temp_dir().join(format!("fastprep_rs_unequal_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let in1 = dir.join("r1.fq");
        let in2 = dir.join("r2.fq");
        let seq = "ACGT".repeat(30);
        let qual = "F".repeat(120);
        fs::write(&in1, format!("@r1\n{seq}\n+\n{qual}\n@r2\n{seq}\n+\n{qual}\n")).unwrap();
        fs::write(&in2, format!("@r1\n{seq}\n+\n{qual}\n")).unwrap();

        let mut cfg = Config::default();
        cfg.in1 = Some(in1);
        cfg.in2 = Some(in2);
        cfg.threads = 2;
        let res = run_pipeline(&cfg);
        assert!(res.is_err(), "unequal R1/R2 record counts must return an error");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_unequal_large_pair_files_and_strict_headers_no_deadlock() {
        use std::io::Write;
        use std::time::Duration;

        let dir = env::temp_dir().join(format!("fastprep_rs_nodeadlock_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let seq = "ACGT".repeat(15);
        let qual = "F".repeat(60);

        // 1) R1 has 100 records, R2 has 45,000 records (> 4 * BATCH_SIZE = 32,768).
        let in1_short = dir.join("short_r1.fq");
        let in2_long = dir.join("long_r2.fq");
        {
            let mut w1 = io::BufWriter::new(fs::File::create(&in1_short).unwrap());
            for i in 0..100 {
                writeln!(w1, "@r{i}/1\n{seq}\n+\n{qual}").unwrap();
            }
            let mut w2 = io::BufWriter::new(fs::File::create(&in2_long).unwrap());
            for i in 0..45_000 {
                writeln!(w2, "@r{i}/2\n{seq}\n+\n{qual}").unwrap();
            }
        }

        let mut cfg1 = Config::default();
        cfg1.in1 = Some(in1_short);
        cfg1.in2 = Some(in2_long.clone());
        cfg1.dedupe = false;
        cfg1.threads = 2;
        let (tx1, rx1) = mpsc::channel();
        thread::spawn(move || {
            let _ = tx1.send(run_pipeline(&cfg1));
        });
        let res1 = rx1
            .recv_timeout(Duration::from_secs(10))
            .expect("unequal large R1/R2 deadlocked");
        assert!(res1.is_err(), "unequal large R1/R2 must return Err");

        // 2) Equal 45,000-record files with mismatched headers under --strict-headers.
        let in1_mismatch = dir.join("mismatch_r1.fq");
        {
            let mut w1 = io::BufWriter::new(fs::File::create(&in1_mismatch).unwrap());
            for i in 0..45_000 {
                writeln!(w1, "@other{i}/1\n{seq}\n+\n{qual}").unwrap();
            }
        }
        let mut cfg2 = Config::default();
        cfg2.in1 = Some(in1_mismatch);
        cfg2.in2 = Some(in2_long);
        cfg2.strict_headers = true;
        cfg2.dedupe = false;
        cfg2.threads = 2;
        let (tx2, rx2) = mpsc::channel();
        thread::spawn(move || {
            let _ = tx2.send(run_pipeline(&cfg2));
        });
        let res2 = rx2
            .recv_timeout(Duration::from_secs(10))
            .expect("--strict-headers mismatch deadlocked");
        assert!(res2.is_err(), "--strict-headers mismatch must return Err");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_polyg_polya_reads_not_dropped_as_artifacts() {
        for base in ["A", "C", "G", "T"] {
            let run31 = base.repeat(31);
            assert!(
                !BUILTIN_ARTIFACT_SEQS.iter().any(|s| s.contains(&run31)),
                "BUILTIN_ARTIFACT_SEQS must not contain >=31 bp homopolymer {run31}"
            );
        }

        let dir = env::temp_dir().join(format!("fastprep_rs_polyg_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let in1 = dir.join("r1.fq");
        let in2 = dir.join("r2.fq");
        let out_inter = dir.join("out.fq");

        let mut seed = 0x1122334455667788u64;
        let r1a = prng_seq(&mut seed, 150);
        let mut r2_polyg = prng_seq(&mut seed, 110);
        r2_polyg.extend_from_slice(&vec![b'G'; 40]);

        let r1b = prng_seq(&mut seed, 150);
        let mut r2_polya = prng_seq(&mut seed, 110);
        r2_polya.extend_from_slice(&vec![b'A'; 40]);
        let qual = "F".repeat(150);

        fs::write(
            &in1,
            format!(
                "@p1/1\n{}\n+\n{qual}\n@p2/1\n{}\n+\n{qual}\n",
                String::from_utf8_lossy(&r1a),
                String::from_utf8_lossy(&r1b)
            ),
        )
        .unwrap();
        fs::write(
            &in2,
            format!(
                "@p1/2\n{}\n+\n{qual}\n@p2/2\n{}\n+\n{qual}\n",
                String::from_utf8_lossy(&r2_polyg),
                String::from_utf8_lossy(&r2_polya)
            ),
        )
        .unwrap();

        let mut cfg = Config::default();
        cfg.in1 = Some(in1);
        cfg.in2 = Some(in2);
        cfg.out_interleaved = Some(out_inter);
        cfg.dedupe = false;
        cfg.adapters = RefSource::None;
        cfg.min_entropy = 0.0;
        cfg.qtrim = 0;
        cfg.threads = 2;

        let stats = run_pipeline(&cfg).unwrap();
        assert_eq!(stats.raw_pairs, 2);
        assert_eq!(stats.phix_artifact_pairs_removed, 0);
        assert_eq!(stats.unmerged_pairs, 2);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_truncated_gzip_trailer_returns_error() {
        use std::io::Read;

        let dir = env::temp_dir().join(format!("fastprep_rs_trunc_gz_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let valid_r1 = dir.join("valid_r1.fq.gz");
        let trunc_r1 = dir.join("trunc_r1.fq.gz");
        let valid_r2 = dir.join("valid_r2.fq.gz");
        let mut seed = 0xabcdef0123456789u64;
        let qual = vec![b'F'; 100];
        {
            let mut w1 = AutoWriter::create(&valid_r1, 4).unwrap();
            let mut w2 = AutoWriter::create(&valid_r2, 4).unwrap();
            for i in 0..50 {
                let s1 = prng_seq(&mut seed, 100);
                let s2 = prng_seq(&mut seed, 100);
                w1.write_all(format!("@r{i}/1\n").as_bytes()).unwrap();
                w1.write_all(&s1).unwrap();
                w1.write_all(b"\n+\n").unwrap();
                w1.write_all(&qual).unwrap();
                w1.write_all(b"\n").unwrap();

                w2.write_all(format!("@r{i}/2\n").as_bytes()).unwrap();
                w2.write_all(&s2).unwrap();
                w2.write_all(b"\n+\n").unwrap();
                w2.write_all(&qual).unwrap();
                w2.write_all(b"\n").unwrap();
            }
            w1.finish().unwrap();
            w2.finish().unwrap();
        }

        // Strip final 4 bytes of the gzip trailer (ISIZE).
        let bytes = fs::read(&valid_r1).unwrap();
        fs::write(&trunc_r1, &bytes[..bytes.len() - 4]).unwrap();

        let mut gr = gzip::GzReader::open(&trunc_r1).unwrap();
        let mut buf = Vec::new();
        let err = gr
            .read_to_end(&mut buf)
            .expect_err("trailer-truncated gzip must fail");
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        let mut cfg = Config::default();
        cfg.in1 = Some(trunc_r1);
        cfg.in2 = Some(valid_r2);
        cfg.dedupe = false;
        cfg.threads = 2;
        let res = run_pipeline(&cfg);
        assert!(res.is_err(), "pipeline must fail on trailer-truncated .fq.gz");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_usage_text_accurately_reflects_defaults() {
        let help = usage_text();
        let cfg = Config::default();
        assert!(
            !help.contains("match danaSeq/illumina_assembly"),
            "help text must not inaccurately claim defaults match danaSeq/illumina_assembly"
        );
        assert!(help.contains(&format!("[default: {}]", cfg.minlen)));
        assert!(help.contains(&format!("[default: {}]", cfg.optical_dist)));
        assert!(help.contains("[default: rl]"));
        assert!(help.contains("pre-merge"));
    }

    #[test]
    fn test_path_collision_rejection_preserves_inputs_and_side_outputs() {
        let dir = env::temp_dir().join(format!("fastprep_collision_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let f1 = dir.join("f1.fq");
        let f2 = dir.join("f2.fq");
        let f1_bytes = b"@r1/1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n";
        let f2_bytes = b"@r1/2\nTGCATGCATGCA\n+\nJJJJJJJJJJJJ\n";
        fs::write(&f1, f1_bytes).unwrap();
        fs::write(&f2, f2_bytes).unwrap();

        let base_cfg = || {
            let mut cfg = Config::default();
            cfg.in1 = Some(f1.clone());
            cfg.in2 = Some(f2.clone());
            cfg.threads = 1;
            cfg.dedupe = false;
            cfg.minlen = 1;
            cfg
        };

        // 1. Same-path collision (--out1 f1 --out2 f2).
        let mut c_same = base_cfg();
        c_same.out1 = Some(f1.clone());
        c_same.out2 = Some(f2.clone());
        let err = run_pipeline(&c_same).expect_err("same-path collision must fail");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&f1).unwrap(), f1_bytes);
        assert_eq!(fs::read(&f2).unwrap(), f2_bytes);

        // 2. Crossed-mate collision (--out1 f2 --out2 f1).
        let mut c_cross = base_cfg();
        c_cross.out1 = Some(f2.clone());
        c_cross.out2 = Some(f1.clone());
        let err = run_pipeline(&c_cross).expect_err("crossed-mate collision must fail");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&f1).unwrap(), f1_bytes);
        assert_eq!(fs::read(&f2).unwrap(), f2_bytes);

        // 3. Duplicate output paths (--out1 dup --out2 dup).
        let dup = dir.join("dup.fq");
        let mut c_dup = base_cfg();
        c_dup.out1 = Some(dup.clone());
        c_dup.out2 = Some(dup.clone());
        let err = run_pipeline(&c_dup).expect_err("duplicate output paths must fail");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(!dup.exists(), "duplicate output file must not be created");

        // 4. Side output QC JSON colliding with an input or another output.
        let fresh_o1 = dir.join("fresh_o1.fq");
        let fresh_o2 = dir.join("fresh_o2.fq");
        let mut c_qc_in = base_cfg();
        c_qc_in.out1 = Some(fresh_o1.clone());
        c_qc_in.out2 = Some(fresh_o2.clone());
        c_qc_in.qc_json = Some(f1.clone());
        let err = run_pipeline(&c_qc_in).expect_err("qc-json colliding with input must fail");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&f1).unwrap(), f1_bytes);
        assert!(!fresh_o1.exists(), "out1 must not be created on qc-json collision");
        assert!(!fresh_o2.exists(), "out2 must not be created on qc-json collision");

        let mut c_qc_out = base_cfg();
        c_qc_out.out1 = Some(fresh_o1.clone());
        c_qc_out.out2 = Some(fresh_o2.clone());
        c_qc_out.qc_json = Some(fresh_o1.clone());
        let err = run_pipeline(&c_qc_out).expect_err("qc-json colliding with out1 must fail");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(!fresh_o1.exists());
        assert!(!fresh_o2.exists());

        #[cfg(unix)]
        {
            // 5. Hard-link and symlink aliases to input files.
            let hard = dir.join("hard_f1.fq");
            let sym = dir.join("sym_f2.fq");
            fs::hard_link(&f1, &hard).unwrap();
            std::os::unix::fs::symlink(&f2, &sym).unwrap();

            let mut c_hard = base_cfg();
            c_hard.out1 = Some(hard);
            c_hard.out2 = Some(fresh_o2.clone());
            let err = run_pipeline(&c_hard).expect_err("hard-link collision must fail");
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
            assert_eq!(fs::read(&f1).unwrap(), f1_bytes);
            assert!(!fresh_o2.exists());

            let mut c_sym = base_cfg();
            c_sym.out1 = Some(fresh_o1.clone());
            c_sym.out2 = Some(sym);
            let err = run_pipeline(&c_sym).expect_err("symlink collision must fail");
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
            assert_eq!(fs::read(&f2).unwrap(), f2_bytes);
            assert!(!fresh_o1.exists());
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_quality_and_n_base_filters() {
        let mk = |seq: Vec<u8>, qual: Vec<u8>| fastq::FastqRecord {
            header: b"r".to_vec(),
            seq,
            qual,
        };
        // 40% unqualified (exactly at limit) passes; 41% fails.
        let mut q40 = vec![b'E'; 60];
        q40.extend_from_slice(&vec![b'#'; 40]);
        assert_eq!(
            check_quality_filter(&mk(vec![b'A'; 100], q40), 15, 40, 5),
            QualFilterOutcome::Pass
        );
        let mut q41 = vec![b'E'; 59];
        q41.extend_from_slice(&vec![b'#'; 41]);
        assert_eq!(
            check_quality_filter(&mk(vec![b'A'; 100], q41), 15, 40, 5),
            QualFilterOutcome::LowQuality
        );
        // 5 Ns passes; 6 Ns fails.
        let mut s5 = vec![b'A'; 95];
        s5.extend_from_slice(b"NNNNN");
        assert_eq!(
            check_quality_filter(&mk(s5, vec![b'E'; 100]), 15, 40, 5),
            QualFilterOutcome::Pass
        );
        let mut s6 = vec![b'A'; 94];
        s6.extend_from_slice(b"NNNNNN");
        assert_eq!(
            check_quality_filter(&mk(s6, vec![b'E'; 100]), 15, 40, 5),
            QualFilterOutcome::TooManyN
        );
    }
}
