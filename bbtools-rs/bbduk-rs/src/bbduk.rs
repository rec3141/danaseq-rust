//! Multi-threaded ordered `bbduk` trimming, masking, and filtering engine.

use std::collections::BTreeMap;
use std::io::{self, BufWriter, Write};
use std::sync::{mpsc, Mutex};
use std::thread;
use std::time::Instant;

use crate::cli::{wants_fasta_output, IoConfig, ParsedArgs};
use crate::io::{
    create_output_file, validate_output_paths, FastqRecord, PairReader, PairWriter, ReadUnit,
};
use crate::kmer::{KmerIndex, KtrimMode};
use crate::qc::{
    count_ns, find_readthrough_overlap, ftm_new_len, revcomp_into, EntropyConfig, EntropyScratch,
    OverlapParams, QtrimMode, QualLut,
};
use crate::refs::load_references;

const CHUNK_UNITS: usize = 2048;

#[derive(Debug, Clone)]
pub struct BbdukConfig {
    pub io: IoConfig,
    pub ref_spec: Option<String>,
    pub literal_spec: Option<String>,
    pub k: usize,
    pub mink: usize,
    pub hdist: usize,
    pub rcomp: bool,
    pub ktrim: KtrimMode,
    /// `None` = disabled, `Some(None)` = lowercase (`lc`), `Some(Some(b))` = replace with byte `b`.
    pub kmask: Option<Option<u8>>,
    pub mkh: usize,
    pub tbo: bool,
    pub tpe: bool,
    pub ftm: usize,
    pub qtrim: QtrimMode,
    pub trimq: f64,
    pub maq: f64,
    pub minlen: usize,
    pub maxlen: usize,
    pub maxns: i64,
    pub entropy: f64,
    pub entropy_window: usize,
    pub entropy_k: usize,
    pub stats_path: Option<String>,
    pub threads: usize,
}

impl BbdukConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let io = IoConfig::from_args(args)?;
        let k = args.get_usize(&["k"], 27)?;
        if !(1..=31).contains(&k) {
            return Err(format!("k={k} out of supported range 1..=31"));
        }
        let mink = args.get_usize(&["mink"], 0)?;
        let hdist = args.get_usize(&["hdist", "hammingdistance"], 0)?;
        if hdist > 2 {
            return Err(format!("hdist={hdist} out of supported range 0..=2"));
        }
        let rcomp = args.get_bool(&["rcomp"], true)?;

        let ktrim = match args.get(&["ktrim"]).map(str::to_ascii_lowercase).as_deref() {
            None | Some("f") | Some("false") => KtrimMode::None,
            Some("r") | Some("right") | Some("t") | Some("true") => KtrimMode::Right,
            Some("l") | Some("left") => KtrimMode::Left,
            Some(other) => return Err(format!("invalid ktrim value '{other}' (expected r|l|f)")),
        };

        let kmask = match args.get(&["kmask"]) {
            None => None,
            Some(v) if v.eq_ignore_ascii_case("f") || v.eq_ignore_ascii_case("false") => None,
            Some(v) if v.eq_ignore_ascii_case("lc") || v.eq_ignore_ascii_case("lowercase") => {
                Some(None)
            }
            Some(v) if v.eq_ignore_ascii_case("t") || v.eq_ignore_ascii_case("true") => {
                Some(Some(b'N'))
            }
            Some(v) => {
                let ch = v.as_bytes().first().copied().unwrap_or(b'N');
                Some(Some(ch))
            }
        };

        let qtrim = match args.get(&["qtrim"]).map(str::to_ascii_lowercase).as_deref() {
            None | Some("f") | Some("false") => QtrimMode::None,
            Some("r") | Some("right") => QtrimMode::Right,
            Some("l") | Some("left") => QtrimMode::Left,
            Some("rl") | Some("lr") | Some("both") | Some("t") | Some("true") => QtrimMode::Both,
            Some(other) => return Err(format!("invalid qtrim value '{other}' (expected r|l|rl|f)")),
        };

        Ok(Self {
            io,
            ref_spec: args.get(&["ref"]).map(str::to_string),
            literal_spec: args.get(&["literal"]).map(str::to_string),
            k,
            mink,
            hdist,
            rcomp,
            ktrim,
            kmask,
            mkh: args.get_usize(&["mkh", "minkmerhits"], 1)?.max(1),
            tbo: args.get_bool(&["tbo", "trimbyoverlap"], false)?,
            tpe: args.get_bool(&["tpe", "trimpairsevenly"], false)?,
            ftm: args.get_usize(&["ftm", "forcetrimmod"], 0)?,
            qtrim,
            trimq: args.get_f64(&["trimq"], 6.0)?,
            maq: args.get_f64(&["maq", "minavgquality"], -1.0)?,
            minlen: args.get_usize(&["minlen", "minlength", "ml"], 10)?,
            maxlen: args.get_usize(&["maxlen", "maxlength"], 0)?,
            maxns: args.get_i64(&["maxns"], -1)?,
            entropy: args.get_f64(&["entropy"], -1.0)?,
            entropy_window: args.get_usize(&["entropywindow", "ew"], 50)?,
            entropy_k: args.get_usize(&["entropyk", "ek"], 5)?,
            stats_path: args.get(&["stats"]).map(str::to_string),
            threads: args.threads()?,
        })
    }
}

#[derive(Debug, Default, Clone)]
pub struct BbdukStats {
    pub in_reads: u64,
    pub in_bases: u64,
    pub out_reads: u64,
    pub out_bases: u64,
    pub qtrimmed_reads: u64,
    pub qtrimmed_bases: u64,
    pub ftrimmed_reads: u64,
    pub ftrimmed_bases: u64,
    pub ktrimmed_reads: u64,
    pub ktrimmed_bases: u64,
    pub kfiltered_reads: u64,
    pub kfiltered_bases: u64,
    pub low_entropy_reads: u64,
    pub low_entropy_bases: u64,
    pub length_or_qual_discard_reads: u64,
    pub ref_hits: Vec<u64>,
}

impl BbdukStats {
    fn new(num_refs: usize) -> Self {
        Self {
            ref_hits: vec![0u64; num_refs],
            ..Self::default()
        }
    }

    fn merge_from(&mut self, other: &BbdukStats) {
        self.in_reads += other.in_reads;
        self.in_bases += other.in_bases;
        self.out_reads += other.out_reads;
        self.out_bases += other.out_bases;
        self.qtrimmed_reads += other.qtrimmed_reads;
        self.qtrimmed_bases += other.qtrimmed_bases;
        self.ftrimmed_reads += other.ftrimmed_reads;
        self.ftrimmed_bases += other.ftrimmed_bases;
        self.ktrimmed_reads += other.ktrimmed_reads;
        self.ktrimmed_bases += other.ktrimmed_bases;
        self.kfiltered_reads += other.kfiltered_reads;
        self.kfiltered_bases += other.kfiltered_bases;
        self.low_entropy_reads += other.low_entropy_reads;
        self.low_entropy_bases += other.low_entropy_bases;
        self.length_or_qual_discard_reads += other.length_or_qual_discard_reads;
        for (a, b) in self.ref_hits.iter_mut().zip(other.ref_hits.iter()) {
            *a += *b;
        }
    }
}

struct ProcessedChunk {
    pass_buf1: Vec<u8>,
    pass_buf2: Vec<u8>,
    match_buf1: Vec<u8>,
    match_buf2: Vec<u8>,
    stats: BbdukStats,
}

struct SharedCtx {
    cfg: BbdukConfig,
    index: Option<KmerIndex>,
    qual_lut: QualLut,
    ent_cfg: EntropyConfig,
    overlap_params: OverlapParams,
    split_pass: bool,
    split_match: bool,
    write_pass: bool,
    write_pass1: bool,
    write_match: bool,
    write_match1: bool,
    pass_fasta1: bool,
    pass_fasta2: bool,
    match_fasta1: bool,
    match_fasta2: bool,
}

pub fn run_bbduk(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }
    let t0 = Instant::now();
    let cfg = BbdukConfig::from_args(args)?;

    let mut input_paths: Vec<&str> = Vec::new();
    if let Some(ref p) = cfg.io.in1 {
        input_paths.push(p.as_str());
    }
    if let Some(ref p) = cfg.io.in2 {
        input_paths.push(p.as_str());
    }
    if let Some(ref spec) = cfg.ref_spec {
        for tok in spec.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            let lower = tok.to_ascii_lowercase();
            if !matches!(lower.as_str(), "adapters" | "phix" | "artifacts") {
                input_paths.push(tok);
            }
        }
    }
    let mut output_paths: Vec<&str> = Vec::new();
    for opt in [
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.io.outm1.as_deref(),
        cfg.io.outm2.as_deref(),
        cfg.stats_path.as_deref(),
    ]
    .into_iter()
    .flatten()
    {
        output_paths.push(opt);
    }
    validate_output_paths(&input_paths, &output_paths, cfg.io.overwrite)
        .map_err(|e| e.to_string())?;

    // Load references and build k-mer index when `ref=` or `literal=` is specified.
    let index = if cfg.ref_spec.is_some() || cfg.literal_spec.is_some() {
        let refs = load_references(cfg.ref_spec.as_deref(), cfg.literal_spec.as_deref())
            .map_err(|e| e.to_string())?;
        if refs.is_empty() {
            None
        } else {
            Some(KmerIndex::build(
                &refs,
                cfg.k,
                cfg.mink,
                cfg.hdist,
                cfg.rcomp,
                cfg.ktrim,
            ))
        }
    } else {
        None
    };

    let num_refs = index.as_ref().map_or(0, |ix| ix.ref_names.len());
    let force_paired = cfg.tbo || cfg.tpe;
    let mut reader = PairReader::open(&cfg.io, force_paired).map_err(|e| e.to_string())?;
    let mut pass_writer = PairWriter::open(
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.io.zip_level,
        cfg.io.overwrite,
    )
    .map_err(|e| e.to_string())?;
    let mut match_writer = PairWriter::open(
        cfg.io.outm1.as_deref(),
        cfg.io.outm2.as_deref(),
        cfg.io.zip_level,
        cfg.io.overwrite,
    )
    .map_err(|e| e.to_string())?;

    let mut overlap_params = OverlapParams::tbo_default();
    overlap_params.qin = 33;

    let ctx = SharedCtx {
        split_pass: cfg.io.out2.is_some(),
        split_match: cfg.io.outm2.is_some(),
        write_pass: pass_writer.is_active(),
        write_pass1: cfg.io.out1.is_some(),
        write_match: match_writer.is_active(),
        write_match1: cfg.io.outm1.is_some(),
        pass_fasta1: cfg.io.out1.as_deref().map_or(false, wants_fasta_output),
        pass_fasta2: cfg.io.out2.as_deref().map_or(false, wants_fasta_output),
        match_fasta1: cfg.io.outm1.as_deref().map_or(false, wants_fasta_output),
        match_fasta2: cfg.io.outm2.as_deref().map_or(false, wants_fasta_output),
        qual_lut: QualLut::new(33),
        ent_cfg: EntropyConfig::new(cfg.entropy_k, cfg.entropy_window),
        overlap_params,
        cfg,
        index,
    };

    let mut total_stats = BbdukStats::new(num_refs);

    if ctx.cfg.threads <= 1 {
        let mut ent_scratch = EntropyScratch::new(&ctx.ent_cfg);
        let mut rc_seq = Vec::with_capacity(512);
        let mut rc_qual = Vec::with_capacity(512);
        loop {
            let chunk = reader.next_chunk(CHUNK_UNITS).map_err(|e| e.to_string())?;
            if chunk.is_empty() {
                break;
            }
            let out = process_chunk(chunk, &ctx, &mut ent_scratch, &mut rc_seq, &mut rc_qual);
            pass_writer
                .write_raw_buffers(&out.pass_buf1, &out.pass_buf2)
                .map_err(|e| e.to_string())?;
            match_writer
                .write_raw_buffers(&out.match_buf1, &out.match_buf2)
                .map_err(|e| e.to_string())?;
            total_stats.merge_from(&out.stats);
        }
    } else {
        let n_workers = ctx.cfg.threads;
        let (work_tx, work_rx) = mpsc::sync_channel::<(usize, Vec<ReadUnit>)>(n_workers * 2);
        let (done_tx, done_rx) = mpsc::sync_channel::<(usize, ProcessedChunk)>(n_workers * 2);
        let work_rx = Mutex::new(work_rx);
        let ctx_ref = &ctx;

        let mut reader_err: Option<String> = None;
        let mut writer_err: Option<String> = None;

        thread::scope(|s| {
            // Reader thread streams chunks into the bounded work queue.
            let reader_handle = s.spawn(move || -> Result<(), String> {
                let mut cid = 0usize;
                loop {
                    let chunk = reader.next_chunk(CHUNK_UNITS).map_err(|e| e.to_string())?;
                    if chunk.is_empty() {
                        break;
                    }
                    if work_tx.send((cid, chunk)).is_err() {
                        break;
                    }
                    cid += 1;
                }
                Ok(())
            });

            // Worker threads process chunks concurrently with zero shared writes.
            for _ in 0..n_workers {
                let rx_ref = &work_rx;
                let tx = done_tx.clone();
                s.spawn(move || {
                    let mut ent_scratch = EntropyScratch::new(&ctx_ref.ent_cfg);
                    let mut rc_seq = Vec::with_capacity(512);
                    let mut rc_qual = Vec::with_capacity(512);
                    loop {
                        let item = {
                            let guard = rx_ref.lock().unwrap();
                            guard.recv()
                        };
                        match item {
                            Ok((cid, chunk)) => {
                                let res = process_chunk(
                                    chunk,
                                    ctx_ref,
                                    &mut ent_scratch,
                                    &mut rc_seq,
                                    &mut rc_qual,
                                );
                                if tx.send((cid, res)).is_err() {
                                    break;
                                }
                            }
                            Err(_) => break,
                        }
                    }
                });
            }
            drop(done_tx);

            // Main thread reorders completed chunks and writes outputs deterministically.
            let mut next_cid = 0usize;
            let mut pending: BTreeMap<usize, ProcessedChunk> = BTreeMap::new();
            for (cid, out) in done_rx {
                pending.insert(cid, out);
                while let Some(ready) = pending.remove(&next_cid) {
                    if writer_err.is_none() {
                        if let Err(e) =
                            pass_writer.write_raw_buffers(&ready.pass_buf1, &ready.pass_buf2)
                        {
                            writer_err = Some(e.to_string());
                        } else if let Err(e) =
                            match_writer.write_raw_buffers(&ready.match_buf1, &ready.match_buf2)
                        {
                            writer_err = Some(e.to_string());
                        }
                    }
                    total_stats.merge_from(&ready.stats);
                    next_cid += 1;
                }
            }

            if let Ok(Err(e)) = reader_handle.join() {
                reader_err = Some(e);
            }
        });

        if let Some(e) = reader_err {
            return Err(e);
        }
        if let Some(e) = writer_err {
            return Err(e);
        }
    }

    pass_writer.finish().map_err(|e| e.to_string())?;
    match_writer.finish().map_err(|e| e.to_string())?;
    drop(pass_writer);
    drop(match_writer);

    if let Some(ref stats_path) = ctx.cfg.stats_path {
        write_stats_tsv(
            stats_path,
            ctx.cfg.io.in1.as_deref().unwrap_or("stdin"),
            &total_stats,
            ctx.index.as_ref().map(|ix| ix.ref_names.as_slice()).unwrap_or(&[]),
            ctx.cfg.io.overwrite,
        )
        .map_err(|e| e.to_string())?;
    }

    print_bbduk_summary(&total_stats, t0.elapsed().as_secs_f64());
    Ok(())
}

fn process_chunk(
    chunk: Vec<ReadUnit>,
    ctx: &SharedCtx,
    ent_scratch: &mut EntropyScratch,
    rc_seq: &mut Vec<u8>,
    rc_qual: &mut Vec<u8>,
) -> ProcessedChunk {
    let num_refs = ctx.index.as_ref().map_or(0, |ix| ix.ref_names.len());
    let mut stats = BbdukStats::new(num_refs);
    let est = chunk.len() * 350;
    let mut pass_buf1 = if ctx.write_pass1 {
        Vec::with_capacity(est)
    } else {
        Vec::new()
    };
    let mut pass_buf2 = if ctx.write_pass && ctx.split_pass {
        Vec::with_capacity(est)
    } else {
        Vec::new()
    };
    let mut match_buf1 = if ctx.write_match1 {
        Vec::with_capacity(est / 4)
    } else {
        Vec::new()
    };
    let mut match_buf2 = if ctx.write_match && ctx.split_match {
        Vec::with_capacity(est / 4)
    } else {
        Vec::new()
    };

    let cfg = &ctx.cfg;

    for mut unit in chunk {
        let orig_b1 = unit.r1.seq.len() as u64;
        let orig_b2 = unit.r2.as_ref().map_or(0, |r| r.seq.len() as u64);
        stats.in_reads += if unit.r2.is_some() { 2 } else { 1 };
        stats.in_bases += orig_b1 + orig_b2;

        // 1. Force trim modulo (ftm)
        if cfg.ftm > 0 {
            apply_ftm(&mut unit.r1, cfg.ftm, &mut stats);
            if let Some(ref mut r2) = unit.r2 {
                apply_ftm(r2, cfg.ftm, &mut stats);
            }
        }

        // 2. Trim by overlap (tbo) on paired reads
        let mut pair_ktrimmed = false;
        if cfg.tbo {
            if let Some(ref mut r2) = unit.r2 {
                revcomp_into(&r2.seq, &r2.qual, rc_seq, rc_qual);
                if let Some(hit) = find_readthrough_overlap(
                    &unit.r1.seq,
                    &unit.r1.qual,
                    rc_seq,
                    rc_qual,
                    &ctx.overlap_params,
                ) {
                    if hit.insert_len < unit.r1.seq.len() || hit.insert_len < r2.seq.len() {
                        let d1 = unit.r1.seq.len().saturating_sub(hit.insert_len);
                        let d2 = r2.seq.len().saturating_sub(hit.insert_len);
                        if d1 > 0 {
                            unit.r1.truncate_right(hit.insert_len);
                            stats.ktrimmed_reads += 1;
                            stats.ktrimmed_bases += d1 as u64;
                            pair_ktrimmed = true;
                        }
                        if d2 > 0 {
                            r2.truncate_right(hit.insert_len);
                            stats.ktrimmed_reads += 1;
                            stats.ktrimmed_bases += d2 as u64;
                            pair_ktrimmed = true;
                        }
                    }
                }
            }
        }

        // 3. Reference k-mer trimming, masking, or filtering
        let mut kmer_filtered = false;
        if let Some(ref ix) = ctx.index {
            match cfg.ktrim {
                KtrimMode::Right => {
                    if let Some((pos, rid)) = ix.find_right_trim(&unit.r1.seq) {
                        let removed = unit.r1.seq.len() - pos;
                        unit.r1.truncate_right(pos);
                        stats.ktrimmed_reads += 1;
                        stats.ktrimmed_bases += removed as u64;
                        stats.ref_hits[rid as usize] += 1;
                        pair_ktrimmed = true;
                    }
                    if let Some(ref mut r2) = unit.r2 {
                        if let Some((pos, rid)) = ix.find_right_trim(&r2.seq) {
                            let removed = r2.seq.len() - pos;
                            r2.truncate_right(pos);
                            stats.ktrimmed_reads += 1;
                            stats.ktrimmed_bases += removed as u64;
                            stats.ref_hits[rid as usize] += 1;
                            pair_ktrimmed = true;
                        }
                    }
                }
                KtrimMode::Left => {
                    if let Some((start, rid)) = ix.find_left_trim(&unit.r1.seq) {
                        let len = unit.r1.seq.len();
                        unit.r1.trim_slice(start, len);
                        stats.ktrimmed_reads += 1;
                        stats.ktrimmed_bases += start as u64;
                        stats.ref_hits[rid as usize] += 1;
                        pair_ktrimmed = true;
                    }
                    if let Some(ref mut r2) = unit.r2 {
                        if let Some((start, rid)) = ix.find_left_trim(&r2.seq) {
                            let len = r2.seq.len();
                            r2.trim_slice(start, len);
                            stats.ktrimmed_reads += 1;
                            stats.ktrimmed_bases += start as u64;
                            stats.ref_hits[rid as usize] += 1;
                            pair_ktrimmed = true;
                        }
                    }
                }
                KtrimMode::None => {
                    if let Some(mask_char) = cfg.kmask {
                        if let Some((_, rid)) = ix.mask_kmers(&mut unit.r1.seq, mask_char) {
                            stats.ref_hits[rid as usize] += 1;
                        }
                        if let Some(ref mut r2) = unit.r2 {
                            if let Some((_, rid)) = ix.mask_kmers(&mut r2.seq, mask_char) {
                                stats.ref_hits[rid as usize] += 1;
                            }
                        }
                    } else {
                        let m1 = ix.match_filter(&unit.r1.seq, cfg.mkh);
                        let m2 = unit
                            .r2
                            .as_ref()
                            .and_then(|r2| ix.match_filter(&r2.seq, cfg.mkh));
                        if m1.is_some() || m2.is_some() {
                            kmer_filtered = true;
                            let n_reads = if unit.r2.is_some() { 2 } else { 1 };
                            let n_bases = unit.r1.seq.len() as u64
                                + unit.r2.as_ref().map_or(0, |r| r.seq.len() as u64);
                            stats.kfiltered_reads += n_reads;
                            stats.kfiltered_bases += n_bases;
                            if let Some((_, rid1)) = m1 {
                                stats.ref_hits[rid1 as usize] += 1;
                                if m2.is_none() && unit.r2.is_some() {
                                    // Attribute mate pair match in stats matching BBTools convention.
                                    stats.ref_hits[rid1 as usize] += 1;
                                }
                            }
                            if let Some((_, rid2)) = m2 {
                                stats.ref_hits[rid2 as usize] += 1;
                                if m1.is_none() {
                                    stats.ref_hits[rid2 as usize] += 1;
                                }
                            }
                        }
                    }
                }
            }
        }

        if kmer_filtered {
            if ctx.write_match {
                append_unit(
                    &unit.r1,
                    unit.r2.as_ref(),
                    ctx.write_match1,
                    ctx.split_match,
                    ctx.match_fasta1,
                    ctx.match_fasta2,
                    &mut match_buf1,
                    &mut match_buf2,
                );
            }
            continue;
        }

        // 4. Trim pairs evenly (tpe) only when at least one mate was adapter/overlap-trimmed.
        if cfg.tpe && pair_ktrimmed {
            if let Some(ref mut r2) = unit.r2 {
                let l1 = unit.r1.seq.len();
                let l2 = r2.seq.len();
                if l1 != l2 {
                    let target = l1.min(l2);
                    if cfg.ktrim == KtrimMode::Left {
                        if l1 > target {
                            unit.r1.trim_slice(l1 - target, l1);
                            stats.ktrimmed_bases += (l1 - target) as u64;
                        } else {
                            r2.trim_slice(l2 - target, l2);
                            stats.ktrimmed_bases += (l2 - target) as u64;
                        }
                    } else if l1 > target {
                        unit.r1.truncate_right(target);
                        stats.ktrimmed_bases += (l1 - target) as u64;
                    } else {
                        r2.truncate_right(target);
                        stats.ktrimmed_bases += (l2 - target) as u64;
                    }
                }
            }
        }

        // 5. Quality trimming (Mott)
        if cfg.qtrim != QtrimMode::None {
            apply_qtrim(&mut unit.r1, &ctx.qual_lut, cfg.qtrim, cfg.trimq, &mut stats);
            if let Some(ref mut r2) = unit.r2 {
                apply_qtrim(r2, &ctx.qual_lut, cfg.qtrim, cfg.trimq, &mut stats);
            }
        }

        // 6. Length, N-count, MAQ, and entropy filters (pair-synchronized)
        let f1 = check_read_filters(&unit.r1, ctx, ent_scratch);
        let f2 = unit
            .r2
            .as_ref()
            .map_or(FilterOutcome::Pass, |r2| check_read_filters(r2, ctx, ent_scratch));

        if f1 != FilterOutcome::Pass || f2 != FilterOutcome::Pass {
            let n_reads = if unit.r2.is_some() { 2 } else { 1 };
            let n_bases = unit.r1.seq.len() as u64
                + unit.r2.as_ref().map_or(0, |r| r.seq.len() as u64);
            if f1 == FilterOutcome::LowEntropy || f2 == FilterOutcome::LowEntropy {
                stats.low_entropy_reads += n_reads;
                stats.low_entropy_bases += n_bases;
            } else {
                stats.length_or_qual_discard_reads += n_reads;
            }
            continue;
        }

        // 7. Emit surviving read / pair
        let out_b = unit.r1.seq.len() as u64
            + unit.r2.as_ref().map_or(0, |r| r.seq.len() as u64);
        stats.out_reads += if unit.r2.is_some() { 2 } else { 1 };
        stats.out_bases += out_b;
        if ctx.write_pass {
            append_unit(
                &unit.r1,
                unit.r2.as_ref(),
                ctx.write_pass1,
                ctx.split_pass,
                ctx.pass_fasta1,
                ctx.pass_fasta2,
                &mut pass_buf1,
                &mut pass_buf2,
            );
        }
    }

    ProcessedChunk {
        pass_buf1,
        pass_buf2,
        match_buf1,
        match_buf2,
        stats,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FilterOutcome {
    Pass,
    LengthOrQual,
    LowEntropy,
}

fn check_read_filters(
    rec: &FastqRecord,
    ctx: &SharedCtx,
    ent_scratch: &mut EntropyScratch,
) -> FilterOutcome {
    let cfg = &ctx.cfg;
    let len = rec.seq.len();
    if len < cfg.minlen {
        return FilterOutcome::LengthOrQual;
    }
    if cfg.maxlen > 0 && len > cfg.maxlen {
        return FilterOutcome::LengthOrQual;
    }
    if cfg.maxns >= 0 && count_ns(&rec.seq) as i64 > cfg.maxns {
        return FilterOutcome::LengthOrQual;
    }
    if cfg.maq > 0.0 && ctx.qual_lut.average_quality(&rec.qual) < cfg.maq {
        return FilterOutcome::LengthOrQual;
    }
    if cfg.entropy > 0.0 {
        let e = ent_scratch.average_entropy(&rec.seq, &ctx.ent_cfg);
        if e < cfg.entropy {
            return FilterOutcome::LowEntropy;
        }
    }
    FilterOutcome::Pass
}

fn apply_ftm(rec: &mut FastqRecord, ftm: usize, stats: &mut BbdukStats) {
    let old_len = rec.seq.len();
    let new_len = ftm_new_len(old_len, ftm);
    if new_len < old_len {
        rec.truncate_right(new_len);
        stats.ftrimmed_reads += 1;
        stats.ftrimmed_bases += (old_len - new_len) as u64;
    }
}

fn apply_qtrim(
    rec: &mut FastqRecord,
    lut: &QualLut,
    mode: QtrimMode,
    trimq: f64,
    stats: &mut BbdukStats,
) {
    let old_len = rec.seq.len();
    let (start, end) = lut.mott_trim_bounds(&rec.qual, mode, trimq);
    let new_len = end.saturating_sub(start);
    if new_len < old_len {
        rec.trim_slice(start, end);
        stats.qtrimmed_reads += 1;
        stats.qtrimmed_bases += (old_len - new_len) as u64;
    }
}

fn append_unit(
    r1: &FastqRecord,
    r2: Option<&FastqRecord>,
    write1: bool,
    split: bool,
    fasta1: bool,
    fasta2: bool,
    buf1: &mut Vec<u8>,
    buf2: &mut Vec<u8>,
) {
    if write1 {
        r1.append_formatted(buf1, fasta1);
    }
    if let Some(rec2) = r2 {
        if split {
            rec2.append_formatted(buf2, fasta2);
        } else if write1 {
            rec2.append_formatted(buf1, fasta1);
        }
    }
}

fn write_stats_tsv(
    path: &str,
    in_name: &str,
    stats: &BbdukStats,
    ref_names: &[String],
    overwrite: bool,
) -> io::Result<()> {
    let f = create_output_file(path, overwrite)?;
    let mut w = BufWriter::new(f);
    let total = stats.in_reads.max(1) as f64;
    let total_matched: u64 = stats.ref_hits.iter().sum();
    writeln!(w, "#File\t{in_name}")?;
    writeln!(w, "#Total\t{}", stats.in_reads)?;
    writeln!(
        w,
        "#Matched\t{}\t{:.5}%",
        total_matched,
        100.0 * (total_matched as f64) / total
    )?;
    writeln!(w, "#Name\tReads\tReadsPct")?;

    let mut rows: Vec<(usize, u64)> = stats
        .ref_hits
        .iter()
        .enumerate()
        .filter(|(_, &cnt)| cnt > 0)
        .map(|(i, &cnt)| (i, cnt))
        .collect();
    rows.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    for (idx, cnt) in rows {
        let name = ref_names.get(idx).map(String::as_str).unwrap_or("unknown");
        writeln!(w, "{name}\t{cnt}\t{:.5}%", 100.0 * (cnt as f64) / total)?;
    }
    w.flush()
}

fn pct(part: u64, whole: u64) -> f64 {
    if whole == 0 {
        0.0
    } else {
        100.0 * (part as f64) / (whole as f64)
    }
}

fn print_bbduk_summary(s: &BbdukStats, secs: f64) {
    eprintln!(
        "Input:                  \t{} reads \t\t{} bases.",
        s.in_reads, s.in_bases
    );
    if s.qtrimmed_reads > 0 {
        eprintln!(
            "QTrimmed:               \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
            s.qtrimmed_reads,
            pct(s.qtrimmed_reads, s.in_reads),
            s.qtrimmed_bases,
            pct(s.qtrimmed_bases, s.in_bases)
        );
    }
    if s.ftrimmed_reads > 0 {
        eprintln!(
            "FTrimmed:               \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
            s.ftrimmed_reads,
            pct(s.ftrimmed_reads, s.in_reads),
            s.ftrimmed_bases,
            pct(s.ftrimmed_bases, s.in_bases)
        );
    }
    if s.ktrimmed_reads > 0 {
        eprintln!(
            "KTrimmed:               \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
            s.ktrimmed_reads,
            pct(s.ktrimmed_reads, s.in_reads),
            s.ktrimmed_bases,
            pct(s.ktrimmed_bases, s.in_bases)
        );
    }
    if s.kfiltered_reads > 0 {
        eprintln!(
            "Contaminants:           \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
            s.kfiltered_reads,
            pct(s.kfiltered_reads, s.in_reads),
            s.kfiltered_bases,
            pct(s.kfiltered_bases, s.in_bases)
        );
    }
    if s.low_entropy_reads > 0 {
        eprintln!(
            "Low entropy discards:   \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
            s.low_entropy_reads,
            pct(s.low_entropy_reads, s.in_reads),
            s.low_entropy_bases,
            pct(s.low_entropy_bases, s.in_bases)
        );
    }
    eprintln!(
        "Result:                 \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
        s.out_reads,
        pct(s.out_reads, s.in_reads),
        s.out_bases,
        pct(s.out_bases, s.in_bases)
    );
    eprintln!("Time:                   \t{:.3} seconds.", secs);
}

fn print_help() {
    eprintln!(
        "bbduk-rs bbduk - Pure-Rust drop-in replacement for BBTools bbduk.sh\n\
         Usage: bbduk-rs [bbduk] in=<fq|fa> [in2=<fq|fa>] out=<fq|fa> [out2=<fq|fa>] [outm=<fq|fa>] [outu=<fq|fa>]\n\
         Flags: ref=<fa|adapters,artifacts,phix,lambda> literal=<seq> k=27 mink=0 hdist=0..2\n\
                ktrim=r|l|f kmask=<char|lc> rcomp=t|f tbo tpe ftm=0\n\
                qtrim=r|l|rl|f trimq=6 maq=-1 minlen=10 maxlen=0 maxns=-1\n\
                entropy=-1 entropywindow=50 entropyk=5 qin=auto|33|64 stats=<tsv> interleaved=t|f t=N"
    );
}
