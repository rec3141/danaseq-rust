//! `seal`: Ultra-fast alignment-free k-mer competitive reference classifier and sequence binner.
//!
//! Indexes canonical 2-bit `k`-mers (`k = 1..31`) into a compact open-addressed 64-bit hash
//! table mapping `u64` k-mer -> `(class_id | AMBIG_BIT)` with flat multi-class posting lists,
//! supporting exact matching, optional query-side Hamming-1 (`hdist=1`), `ambig=first|all|toss|random`,
//! per-class split FASTQ outputs (`pattern=`), `stats=`, `rpkm=`, and `refstats=`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use crate::cli::{expand_ref_paths, ref_name_from_path, ParsedArgs};
use crate::io::{load_fasta_records, normalize_output_key, PairInput, PairWriter, ReadUnit};
use crate::seq::{for_each_kmer, middle_mask, splitmix64, BASE_TO_2BIT};

const AMBIG_BIT: u32 = 1u32 << 31;
const MAX_MULTI_CLASSES: usize = 64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SealAmbig {
    First,
    All,
    Toss,
    Random,
}

impl SealAmbig {
    fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "first" | "best" => Ok(Self::First),
            "all" => Ok(Self::All),
            "toss" => Ok(Self::Toss),
            "random" => Ok(Self::Random),
            other => Err(format!("invalid ambig mode '{other}'")),
        }
    }
}

struct ClassInfo {
    name: String,
    length: u64,
    file_id: u32,
}

struct FileInfo {
    name: String,
    length: u64,
    scaffolds: u64,
}

/// Compact open-addressed 64-bit k-mer table mapping canonical `u64` k-mers to class IDs.
struct SealKmerTable {
    k: usize,
    rcomp: bool,
    mid_mask: u64,
    mask: usize,
    keys: Vec<u64>,
    /// `0` = empty, bit 31 = 0 -> `(class_id + 1)`, bit 31 = 1 -> index into `multi_ranges`.
    vals: Vec<u32>,
    multi_ranges: Vec<(u32, u16)>,
    multi_data: Vec<u32>,
    classes: Vec<ClassInfo>,
    files: Vec<FileInfo>,
}

impl SealKmerTable {
    fn build(
        ref_files: &[String],
        literals: &[String],
        k: usize,
        rcomp: bool,
        mid_mask: u64,
        refnames: bool,
    ) -> Result<Self, String> {
        let mut files: Vec<FileInfo> = Vec::new();
        let mut classes: Vec<ClassInfo> = Vec::new();
        let mut seqs_to_index: Vec<(u32, Vec<u8>)> = Vec::new();
        let mut total_bp = 0u64;

        for path in ref_files {
            let file_id = files.len() as u32;
            let file_stem = ref_name_from_path(path);
            let recs = load_fasta_records(path)
                .map_err(|e| format!("failed to read reference '{path}': {e}"))?;
            let mut file_len = 0u64;
            let mut file_scafs = 0u64;

            let file_class_id = if refnames {
                let cid = classes.len() as u32;
                classes.push(ClassInfo {
                    name: file_stem.clone(),
                    length: 0,
                    file_id,
                });
                Some(cid)
            } else {
                None
            };

            for (header, seq) in recs {
                let slen = seq.len() as u64;
                file_len += slen;
                file_scafs += 1;
                total_bp += slen;
                let cid = if let Some(fcid) = file_class_id {
                    classes[fcid as usize].length += slen;
                    fcid
                } else {
                    let cid = classes.len() as u32;
                    let sname = header
                        .split_whitespace()
                        .next()
                        .unwrap_or(&header)
                        .to_string();
                    classes.push(ClassInfo {
                        name: sname,
                        length: slen,
                        file_id,
                    });
                    cid
                };
                if seq.len() >= k {
                    seqs_to_index.push((cid, seq));
                }
            }

            files.push(FileInfo {
                name: file_stem,
                length: file_len,
                scaffolds: file_scafs,
            });
        }

        if !literals.is_empty() {
            let file_id = files.len() as u32;
            let mut lit_len = 0u64;
            for (i, lit) in literals.iter().enumerate() {
                let bytes = lit.as_bytes().to_vec();
                let slen = bytes.len() as u64;
                lit_len += slen;
                total_bp += slen;
                let cid = classes.len() as u32;
                classes.push(ClassInfo {
                    name: format!("literal_{i}"),
                    length: slen,
                    file_id,
                });
                if bytes.len() >= k {
                    seqs_to_index.push((cid, bytes));
                }
            }
            files.push(FileInfo {
                name: "literal".to_string(),
                length: lit_len,
                scaffolds: literals.len() as u64,
            });
        }

        if classes.is_empty() {
            return Err("seal found no reference sequences to index".to_string());
        }

        let est_kmers = (total_bp as usize).max(512);
        let init_cap = ((est_kmers * 3) / 2).next_power_of_two().max(1024);
        let mut keys = vec![0u64; init_cap];
        let mut vals = vec![0u32; init_cap];
        let mut mask = init_cap - 1;
        let mut occupied = 0usize;
        let mut multi_lists: Vec<Vec<u32>> = Vec::new();

        for (cid, seq) in &seqs_to_index {
            let cid = *cid;
            let encoded_single = cid + 1;
            for_each_kmer(seq, k, rcomp, mid_mask, |_pos, kmer| {
                if occupied * 10 >= vals.len() * 7 {
                    grow_kmer_table(&mut keys, &mut vals, &mut mask);
                }
                let mut idx = ((kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & mask;
                loop {
                    let v = vals[idx];
                    if v == 0 {
                        keys[idx] = kmer;
                        vals[idx] = encoded_single;
                        occupied += 1;
                        break;
                    } else if keys[idx] == kmer {
                        if v == encoded_single {
                            break;
                        }
                        if (v & AMBIG_BIT) == 0 {
                            let prev_cid = v - 1;
                            let list_idx = multi_lists.len() as u32;
                            multi_lists.push(vec![prev_cid, cid]);
                            vals[idx] = AMBIG_BIT | list_idx;
                        } else {
                            let list_idx = (v & !AMBIG_BIT) as usize;
                            let lst = &mut multi_lists[list_idx];
                            if lst.len() < MAX_MULTI_CLASSES && !lst.contains(&cid) {
                                lst.push(cid);
                            }
                        }
                        break;
                    }
                    idx = (idx + 1) & mask;
                }
            });
        }

        // Flatten multi-class posting lists into a contiguous array for cache-friendly lookup.
        let total_multi: usize = multi_lists.iter().map(Vec::len).sum();
        let mut multi_ranges = Vec::with_capacity(multi_lists.len());
        let mut multi_data = Vec::with_capacity(total_multi);
        for mut lst in multi_lists {
            lst.sort_unstable();
            let start = multi_data.len() as u32;
            let len = lst.len() as u16;
            multi_data.extend_from_slice(&lst);
            multi_ranges.push((start, len));
        }

        Ok(Self {
            k,
            rcomp,
            mid_mask,
            mask,
            keys,
            vals,
            multi_ranges,
            multi_data,
            classes,
            files,
        })
    }

    #[inline(always)]
    fn lookup(&self, kmer: u64) -> u32 {
        let mut idx = ((kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & self.mask;
        loop {
            let v = self.vals[idx];
            if v == 0 {
                return 0;
            }
            if self.keys[idx] == kmer {
                return v;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    fn record_hit(&self, val: u32, counts: &mut Vec<(u32, u32)>) {
        if (val & AMBIG_BIT) == 0 {
            add_class_count(counts, val - 1);
        } else {
            let (start, len) = self.multi_ranges[(val & !AMBIG_BIT) as usize];
            let slice = &self.multi_data[start as usize..start as usize + len as usize];
            for &cid in slice {
                add_class_count(counts, cid);
            }
        }
    }
}

#[inline]
fn add_class_count(counts: &mut Vec<(u32, u32)>, cid: u32) {
    for entry in counts.iter_mut() {
        if entry.0 == cid {
            entry.1 += 1;
            return;
        }
    }
    counts.push((cid, 1));
}

fn grow_kmer_table(keys: &mut Vec<u64>, vals: &mut Vec<u32>, mask: &mut usize) {
    let new_cap = vals.len() * 2;
    let new_mask = new_cap - 1;
    let mut new_keys = vec![0u64; new_cap];
    let mut new_vals = vec![0u32; new_cap];
    for (&k, &v) in keys.iter().zip(vals.iter()) {
        if v != 0 {
            let mut idx = ((k.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize) & new_mask;
            while new_vals[idx] != 0 {
                idx = (idx + 1) & new_mask;
            }
            new_keys[idx] = k;
            new_vals[idx] = v;
        }
    }
    *keys = new_keys;
    *vals = new_vals;
    *mask = new_mask;
}

#[derive(Clone, Copy)]
struct SealParams {
    hdist: usize,
    minkmerhits: u32,
    minkmerfraction: f64,
    clearzone: u32,
    ambig: SealAmbig,
}

/// Scan a read sequence against `table`, adding matching class counts into `counts`.
/// Returns total valid k-mers scanned in the sequence.
fn scan_seq_kmers(
    table: &SealKmerTable,
    seq: &[u8],
    hdist: usize,
    counts: &mut Vec<(u32, u32)>,
) -> u32 {
    let k = table.k;
    if seq.len() < k {
        return 0;
    }
    let kmask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mid_mask = table.mid_mask;
    let rcomp = table.rcomp;

    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    let mut total_kmers = 0u32;

    for &b in seq {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            fwd = 0;
            rev = 0;
            valid = 0;
            continue;
        }
        let c = code as u64;
        fwd = ((fwd << 2) | c) & kmask;
        rev = (rev >> 2) | ((3 - c) << shift);
        valid += 1;
        if valid < k {
            continue;
        }
        total_kmers += 1;

        let exact_key = if rcomp {
            (fwd & mid_mask).min(rev & mid_mask)
        } else {
            fwd & mid_mask
        };
        let v = table.lookup(exact_key);
        if v != 0 {
            table.record_hit(v, counts);
            continue;
        }

        if hdist >= 1 {
            // Query-side Hamming-1 expansion: mutating `fwd` at base `p` by `^ d`
            // mirrors to mutating `rev` at base `k - 1 - p` by the same `^ d`.
            for p in 0..k {
                let fwd_shift = 2 * p;
                let rev_shift = 2 * (k - 1 - p);
                for d in 1u64..=3 {
                    let mf = (fwd ^ (d << fwd_shift)) & mid_mask;
                    let key = if rcomp {
                        let mr = (rev ^ (d << rev_shift)) & mid_mask;
                        mf.min(mr)
                    } else {
                        mf
                    };
                    let hv = table.lookup(key);
                    if hv != 0 {
                        table.record_hit(hv, counts);
                    }
                }
            }
        }
    }

    total_kmers
}

enum SealDecision {
    Unmatched,
    MatchedSingle { class_id: u32, was_ambig: bool },
    MatchedAll { class_ids: Vec<u32> },
}

fn classify_seal_unit(
    table: &SealKmerTable,
    unit: &ReadUnit,
    params: SealParams,
    counts: &mut Vec<(u32, u32)>,
) -> SealDecision {
    counts.clear();
    let mut total_kmers = scan_seq_kmers(table, &unit.r1.seq, params.hdist, counts);
    if let Some(ref r2) = unit.r2 {
        total_kmers += scan_seq_kmers(table, &r2.seq, params.hdist, counts);
    }

    if counts.is_empty() {
        return SealDecision::Unmatched;
    }

    let min_frac_hits = if params.minkmerfraction > 0.0 && total_kmers > 0 {
        ((total_kmers as f64) * params.minkmerfraction).ceil() as u32
    } else {
        0
    };
    let threshold = params.minkmerhits.max(min_frac_hits).max(1);

    let mut best_hits = 0u32;
    for &(_, c) in counts.iter() {
        if c > best_hits {
            best_hits = c;
        }
    }
    if best_hits < threshold {
        return SealDecision::Unmatched;
    }

    let cutoff = best_hits.saturating_sub(params.clearzone);
    let mut winners: Vec<u32> = counts
        .iter()
        .filter(|&&(_, c)| c >= cutoff)
        .map(|&(cid, _)| cid)
        .collect();
    winners.sort_unstable();

    if winners.len() == 1 {
        return SealDecision::MatchedSingle {
            class_id: winners[0],
            was_ambig: false,
        };
    }

    match params.ambig {
        SealAmbig::First => SealDecision::MatchedSingle {
            class_id: winners[0],
            was_ambig: true,
        },
        SealAmbig::Random => {
            let pick = (splitmix64(unit.idx ^ 0x9E37_79B9_7F4A_7C15) as usize) % winners.len();
            SealDecision::MatchedSingle {
                class_id: winners[pick],
                was_ambig: true,
            }
        }
        SealAmbig::Toss => SealDecision::Unmatched,
        SealAmbig::All => SealDecision::MatchedAll { class_ids: winners },
    }
}

#[derive(Default, Clone)]
struct SealCount {
    reads: u64,
    bases: u64,
    frags: u64,
    ambig_reads: u64,
}

pub fn run_seal(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }

    let t0 = Instant::now();
    let threads = args.threads()?;
    let zip_level = args.zip_level()?;
    let max_reads = args.max_reads()?;
    let interleaved = args.get_opt_bool(&["interleaved", "int"])?;

    let k = args.get_usize(&["k"], 31)?;
    if !(1..=31).contains(&k) {
        return Err(format!("seal requires 1 <= k <= 31 (got {k})"));
    }
    let rcomp = args.get_bool(&["rcomp"], true)?;
    let mask_len = match args.get(&["mm", "maskmiddle"]) {
        None => 0usize,
        Some(v) => {
            if let Ok(n) = v.parse::<usize>() {
                n
            } else if let Some(b) = crate::cli::parse_bool(v) {
                if b {
                    if k % 2 == 1 { 1 } else { 2 }
                } else {
                    0
                }
            } else {
                return Err(format!("invalid maskmiddle value '{v}'"));
            }
        }
    };
    let mid_mask = middle_mask(k, mask_len);

    let hdist = args.get_usize(&["hdist", "hammingdistance", "qhdist"], 0)?;
    if hdist > 1 {
        return Err(format!("seal supports hdist=0 or hdist=1 (got {hdist})"));
    }
    let minkmerhits = args.get_usize(&["minkmerhits", "mkh"], 1)?.max(1) as u32;
    let minkmerfraction = args.get_f64(&["minkmerfraction", "mkf"], 0.0)?;
    let clearzone = args.get_usize(&["clearzone", "cz"], 0)? as u32;
    let ambig = match args.get(&["ambig", "ambiguous"]) {
        Some(s) => SealAmbig::parse(s)?,
        None => SealAmbig::Random,
    };
    let refnames = args.get_bool(&["refnames"], false)?;
    let nzo = args.get_bool(&["nzo"], true)?;

    // Gather reference files from `ref=...`, `ref_<name>=...`, and positional paths.
    let mut ref_files: Vec<String> = Vec::new();
    for (_name, spec) in &args.named_refs {
        ref_files.extend(expand_ref_paths(spec)?);
    }
    if let Some(ref_val) = args.get(&["ref"]) {
        ref_files.extend(expand_ref_paths(ref_val)?);
    }
    for pos in &args.positionals {
        if Path::new(pos).exists() {
            ref_files.extend(expand_ref_paths(pos)?);
        }
    }
    let literals: Vec<String> = match args.get(&["literal"]) {
        Some(s) => s
            .split(',')
            .map(|x| x.trim().to_string())
            .filter(|x| !x.is_empty())
            .collect(),
        None => Vec::new(),
    };
    if ref_files.is_empty() && literals.is_empty() {
        return Err("seal requires ref=<file,file> or literal=<seq>".to_string());
    }

    let in1 = args
        .get_path(&["in", "in1"])
        .ok_or_else(|| "seal requires in=<reads.fq>".to_string())?;
    let in2 = args.get_path(&["in2"]);
    let out1 = args.get_path(&["out", "out1", "outm", "outm1"]);
    let out2 = args.get_path(&["out2", "outm2"]);
    let outu1 = args.get_path(&["outu", "outu1"]);
    let outu2 = args.get_path(&["outu2"]);
    let pattern = args.get_path(&["pattern"]);
    let stats_path = args.get_path(&["stats"]);
    let rpkm_path = args.get_path(&["rpkm"]);
    let refstats_path = args.get_path(&["refstats"]);

    let table = Arc::new(SealKmerTable::build(
        &ref_files,
        &literals,
        k,
        rcomp,
        mid_mask,
        refnames,
    )?);
    let idx_secs = t0.elapsed().as_secs_f64();

    // Validate all output destinations up front so no two writers ever open the same file.
    let mut claimed_outputs: HashMap<String, String> = HashMap::new();
    let mut claim_output = |path: &str, label: String| -> Result<(), String> {
        let key = normalize_output_key(path);
        if let Some(prev) = claimed_outputs.insert(key, label.clone()) {
            return Err(format!(
                "seal output collision: '{path}' is assigned to both {prev} and {label}"
            ));
        }
        Ok(())
    };
    if let Some(ref p) = out1 {
        claim_output(p, "out".to_string())?;
    }
    if let Some(ref p) = out2 {
        claim_output(p, "out2".to_string())?;
    }
    if let Some(ref p) = outu1 {
        claim_output(p, "outu".to_string())?;
    }
    if let Some(ref p) = outu2 {
        claim_output(p, "outu2".to_string())?;
    }
    if let Some(ref p) = stats_path {
        claim_output(p, "stats".to_string())?;
    }
    if let Some(ref p) = rpkm_path {
        claim_output(p, "rpkm".to_string())?;
    }
    if let Some(ref p) = refstats_path {
        claim_output(p, "refstats".to_string())?;
    }
    if let Some(ref pat) = pattern {
        for c in &table.classes {
            let cname = sanitize_filename(&c.name);
            let (p1, p2) = PairWriter::resolve_pattern_paths(pat, &cname);
            claim_output(&p1, format!("pattern class '{}'", c.name))?;
            if let Some(ref p2s) = p2 {
                claim_output(p2s, format!("pattern class '{}' (R2)", c.name))?;
            }
        }
    }

    let mut outm_writer = match out1 {
        Some(ref p1) => Some(
            PairWriter::open(p1, out2.as_deref(), zip_level)
                .map_err(|e| format!("failed to open out '{p1}': {e}"))?,
        ),
        None => None,
    };
    let mut outu_writer = match outu1 {
        Some(ref p1) => Some(
            PairWriter::open(p1, outu2.as_deref(), zip_level)
                .map_err(|e| format!("failed to open outu '{p1}': {e}"))?,
        ),
        None => None,
    };
    // Lazily open per-class split writers for `pattern=` to avoid excessive open file descriptors.
    let mut pattern_writers: HashMap<u32, PairWriter> = HashMap::new();

    let mut input = PairInput::open(&in1, in2.as_deref(), interleaved, max_reads)
        .map_err(|e| format!("failed to open input '{in1}': {e}"))?;

    let mut class_counts = vec![SealCount::default(); table.classes.len()];
    let mut file_counts = vec![SealCount::default(); table.files.len()];
    let mut total_reads = 0u64;
    let mut total_bases = 0u64;
    let mut matched_reads = 0u64;
    let mut matched_bases = 0u64;
    let mut matched_frags = 0u64;

    let params = SealParams {
        hdist,
        minkmerhits,
        minkmerfraction,
        clearzone,
        ambig,
    };

    const BATCH_SIZE: usize = 8192;
    let mut single_counts: Vec<(u32, u32)> = Vec::with_capacity(16);

    loop {
        let batch = input
            .next_batch(BATCH_SIZE)
            .map_err(|e| format!("read error: {e}"))?;
        if batch.is_empty() {
            break;
        }

        let decisions: Vec<SealDecision> = if threads <= 1 || batch.len() < 256 {
            batch
                .iter()
                .map(|u| classify_seal_unit(&table, u, params, &mut single_counts))
                .collect()
        } else {
            let chunk_size = (batch.len() + threads - 1) / threads;
            thread::scope(|s| {
                let mut handles = Vec::with_capacity(threads);
                for chunk in batch.chunks(chunk_size) {
                    let tbl = Arc::clone(&table);
                    handles.push(s.spawn(move || {
                        let mut counts = Vec::with_capacity(16);
                        let mut out = Vec::with_capacity(chunk.len());
                        for u in chunk {
                            out.push(classify_seal_unit(&tbl, u, params, &mut counts));
                        }
                        out
                    }));
                }
                let mut merged = Vec::with_capacity(batch.len());
                for h in handles {
                    merged.extend(h.join().expect("worker panicked"));
                }
                merged
            })
        };

        for (unit, decision) in batch.iter().zip(decisions.into_iter()) {
            let n_reads = if unit.r2.is_some() { 2u64 } else { 1u64 };
            let n_bases = unit.r1.seq.len() as u64
                + unit.r2.as_ref().map_or(0u64, |r| r.seq.len() as u64);
            total_reads += n_reads;
            total_bases += n_bases;

            match decision {
                SealDecision::Unmatched => {
                    if let Some(ref mut w) = outu_writer {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                }
                SealDecision::MatchedSingle {
                    class_id,
                    was_ambig,
                } => {
                    matched_reads += n_reads;
                    matched_bases += n_bases;
                    matched_frags += 1;

                    let cc = &mut class_counts[class_id as usize];
                    cc.reads += n_reads;
                    cc.bases += n_bases;
                    cc.frags += 1;
                    if was_ambig {
                        cc.ambig_reads += n_reads;
                    }

                    let fid = table.classes[class_id as usize].file_id as usize;
                    let fc = &mut file_counts[fid];
                    fc.reads += n_reads;
                    fc.bases += n_bases;
                    fc.frags += 1;
                    if was_ambig {
                        fc.ambig_reads += n_reads;
                    }

                    if let Some(ref mut w) = outm_writer {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                    if let Some(ref pat) = pattern {
                        let cname = sanitize_filename(&table.classes[class_id as usize].name);
                        let w = match pattern_writers.entry(class_id) {
                            std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                            std::collections::hash_map::Entry::Vacant(e) => {
                                let pw = PairWriter::open_from_pattern(pat, &cname, zip_level)
                                    .map_err(|err| format!("failed to open pattern output for '{cname}': {err}"))?;
                                e.insert(pw)
                            }
                        };
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                }
                SealDecision::MatchedAll { class_ids } => {
                    matched_reads += n_reads;
                    matched_bases += n_bases;
                    matched_frags += 1;

                    if let Some(ref mut w) = outm_writer {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                    let mut touched_files: Vec<usize> = Vec::with_capacity(class_ids.len());
                    for class_id in class_ids {
                        let cc = &mut class_counts[class_id as usize];
                        cc.reads += n_reads;
                        cc.bases += n_bases;
                        cc.frags += 1;
                        cc.ambig_reads += n_reads;

                        let fid = table.classes[class_id as usize].file_id as usize;
                        if !touched_files.contains(&fid) {
                            touched_files.push(fid);
                            let fc = &mut file_counts[fid];
                            fc.reads += n_reads;
                            fc.bases += n_bases;
                            fc.frags += 1;
                            fc.ambig_reads += n_reads;
                        }

                        if let Some(ref pat) = pattern {
                            let cname = sanitize_filename(&table.classes[class_id as usize].name);
                            let w = match pattern_writers.entry(class_id) {
                                std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                                std::collections::hash_map::Entry::Vacant(e) => {
                                    let pw = PairWriter::open_from_pattern(pat, &cname, zip_level)
                                        .map_err(|err| format!("failed to open pattern output for '{cname}': {err}"))?;
                                    e.insert(pw)
                                }
                            };
                            w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                        }
                    }
                }
            }
        }
    }

    if let Some(ref mut w) = outm_writer {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }
    if let Some(ref mut w) = outu_writer {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }
    for w in pattern_writers.values_mut() {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }

    if let Some(ref path) = stats_path {
        write_seal_stats(
            path,
            &in1,
            in2.as_deref(),
            total_reads,
            total_bases,
            matched_reads,
            matched_bases,
            &table.classes,
            &class_counts,
            nzo,
        )?;
    }

    if let Some(ref path) = rpkm_path {
        write_seal_rpkm(
            path,
            &in1,
            in2.as_deref(),
            total_reads,
            matched_reads,
            matched_frags,
            &table.classes,
            &class_counts,
            nzo,
        )?;
    }

    if let Some(ref path) = refstats_path {
        write_seal_refstats(
            path,
            &in1,
            in2.as_deref(),
            total_reads,
            matched_reads,
            matched_frags,
            &table.files,
            &file_counts,
            nzo,
        )?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let pct = if total_reads > 0 {
        100.0 * matched_reads as f64 / total_reads as f64
    } else {
        0.0
    };
    eprintln!(
        "[seal-rs] classes={} files={} k={} hdist={} threads={} index={:.3}s total={:.3}s reads={} matched={} ({:.2}%)",
        table.classes.len(),
        table.files.len(),
        table.k,
        hdist,
        threads,
        idx_secs,
        elapsed,
        total_reads,
        matched_reads,
        pct
    );

    Ok(())
}

fn sanitize_filename(name: &str) -> String {
    name.chars()
        .map(|c| match c {
            '/' | '\\' | ':' | ' ' | '\t' => '_',
            other => other,
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn write_seal_stats(
    path: &str,
    in1: &str,
    in2: Option<&str>,
    total_reads: u64,
    total_bases: u64,
    matched_reads: u64,
    matched_bases: u64,
    classes: &[ClassInfo],
    counts: &[SealCount],
    nzo: bool,
) -> Result<(), String> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create dir for '{path}': {e}"))?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed to create '{path}': {e}"))?;
    let mut w = BufWriter::new(f);

    if let Some(p2) = in2 {
        writeln!(w, "#File\t{in1}\t{p2}").map_err(|e| format!("write error: {e}"))?;
    } else {
        writeln!(w, "#File\t{in1}").map_err(|e| format!("write error: {e}"))?;
    }
    writeln!(w, "#Total\t{total_reads}\t{total_bases}").map_err(|e| format!("write error: {e}"))?;
    let matched_pct = 100.0 * matched_reads as f64 / total_reads.max(1) as f64;
    writeln!(
        w,
        "#Matched\t{matched_reads}\t{matched_pct:.5}%\t{matched_bases}"
    )
    .map_err(|e| format!("write error: {e}"))?;
    writeln!(w, "#Name\tReads\tReadsPct\tBases\tBasesPct\tAmbigReads")
        .map_err(|e| format!("write error: {e}"))?;

    let mut order: Vec<usize> = (0..classes.len()).collect();
    order.sort_by(|&a, &b| {
        counts[b]
            .reads
            .cmp(&counts[a].reads)
            .then_with(|| counts[b].bases.cmp(&counts[a].bases))
            .then_with(|| classes[a].name.cmp(&classes[b].name))
    });

    let r_denom = total_reads.max(1) as f64;
    let b_denom = total_bases.max(1) as f64;
    for idx in order {
        let c = &counts[idx];
        if nzo && c.reads == 0 {
            continue;
        }
        let rpct = 100.0 * c.reads as f64 / r_denom;
        let bpct = 100.0 * c.bases as f64 / b_denom;
        writeln!(
            w,
            "{}\t{}\t{rpct:.5}%\t{}\t{bpct:.5}%\t{}",
            classes[idx].name, c.reads, c.bases, c.ambig_reads
        )
        .map_err(|e| format!("write error: {e}"))?;
    }
    w.flush().map_err(|e| format!("flush error: {e}"))
}

#[allow(clippy::too_many_arguments)]
fn write_seal_rpkm(
    path: &str,
    in1: &str,
    in2: Option<&str>,
    total_reads: u64,
    matched_reads: u64,
    matched_frags: u64,
    classes: &[ClassInfo],
    counts: &[SealCount],
    nzo: bool,
) -> Result<(), String> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create dir for '{path}': {e}"))?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed to create '{path}': {e}"))?;
    let mut w = BufWriter::new(f);

    if let Some(p2) = in2 {
        writeln!(w, "#File\t{in1}\t{p2}").map_err(|e| format!("write error: {e}"))?;
    } else {
        writeln!(w, "#File\t{in1}").map_err(|e| format!("write error: {e}"))?;
    }
    writeln!(w, "#Reads\t{total_reads}").map_err(|e| format!("write error: {e}"))?;
    writeln!(w, "#Mapped\t{matched_reads}").map_err(|e| format!("write error: {e}"))?;
    writeln!(w, "#RefSequences\t{}", classes.len()).map_err(|e| format!("write error: {e}"))?;
    writeln!(w, "#Name\tLength\tBases\tCoverage\tReads\tRPKM\tFrags\tFPKM\tAmbigReads")
        .map_err(|e| format!("write error: {e}"))?;

    let read_mult = if matched_reads > 0 {
        1_000_000_000.0 / matched_reads as f64
    } else {
        0.0
    };
    let frag_mult = if matched_frags > 0 {
        1_000_000_000.0 / matched_frags as f64
    } else {
        0.0
    };

    for (info, c) in classes.iter().zip(counts.iter()) {
        if nzo && c.reads == 0 {
            continue;
        }
        let len = info.length.max(1) as f64;
        let cov = c.bases as f64 / len;
        let rpkm = (c.reads as f64 * read_mult) / len;
        let fpkm = (c.frags as f64 * frag_mult) / len;
        writeln!(
            w,
            "{}\t{}\t{}\t{cov:.4}\t{}\t{rpkm:.4}\t{}\t{fpkm:.4}\t{}",
            info.name, info.length, c.bases, c.reads, c.frags, c.ambig_reads
        )
        .map_err(|e| format!("write error: {e}"))?;
    }
    w.flush().map_err(|e| format!("flush error: {e}"))
}

#[allow(clippy::too_many_arguments)]
fn write_seal_refstats(
    path: &str,
    in1: &str,
    in2: Option<&str>,
    total_reads: u64,
    matched_reads: u64,
    matched_frags: u64,
    files: &[FileInfo],
    counts: &[SealCount],
    nzo: bool,
) -> Result<(), String> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create dir for '{path}': {e}"))?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed to create '{path}': {e}"))?;
    let mut w = BufWriter::new(f);

    if let Some(p2) = in2 {
        writeln!(w, "#File\t{in1}\t{p2}").map_err(|e| format!("write error: {e}"))?;
    } else {
        writeln!(w, "#File\t{in1}").map_err(|e| format!("write error: {e}"))?;
    }
    writeln!(w, "#Reads\t{total_reads}").map_err(|e| format!("write error: {e}"))?;
    writeln!(w, "#Mapped\t{matched_reads}").map_err(|e| format!("write error: {e}"))?;
    writeln!(w, "#References\t{}", files.len()).map_err(|e| format!("write error: {e}"))?;
    writeln!(
        w,
        "#Name\tLength\tScaffolds\tBases\tCoverage\tReads\tRPKM\tFrags\tFPKM\tAmbigReads"
    )
    .map_err(|e| format!("write error: {e}"))?;

    let read_mult = if matched_reads > 0 {
        1_000_000_000.0 / matched_reads as f64
    } else {
        0.0
    };
    let frag_mult = if matched_frags > 0 {
        1_000_000_000.0 / matched_frags as f64
    } else {
        0.0
    };

    for (info, c) in files.iter().zip(counts.iter()) {
        if nzo && c.reads == 0 {
            continue;
        }
        let len = info.length.max(1) as f64;
        let cov = c.bases as f64 / len;
        let rpkm = (c.reads as f64 * read_mult) / len;
        let fpkm = (c.frags as f64 * frag_mult) / len;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{cov:.4}\t{}\t{rpkm:.4}\t{}\t{fpkm:.4}\t{}",
            info.name, info.length, info.scaffolds, c.bases, c.reads, c.frags, c.ambig_reads
        )
        .map_err(|e| format!("write error: {e}"))?;
    }
    w.flush().map_err(|e| format!("flush error: {e}"))
}

fn print_help() {
    eprintln!(
        "seal (bbsplit-rs) - Alignment-free k-mer competitive reference classifier\n\
         \n\
         Usage:\n\
           seal ref=a.fa,b.fa in=r1.fq [in2=r2.fq] stats=stats.txt rpkm=rpkm.txt\n\
           seal ref=a.fa,b.fa in=r1.fq pattern=out_%.fq.gz outu=unmatched.fq.gz\n\
         \n\
         Options:\n\
           ref=<a.fa,b.fa|dir>   Reference FASTAs or directories\n\
           in=<fq> [in2=<fq>]    Input reads (SE, twin PE, or interleaved=t)\n\
           pattern=<out_%.fq>    Per-class split output (% = class name, # = mate 1/2)\n\
           out=<fq> [out2=<fq>]  All matched reads\n\
           outu=<fq> [outu2=<fq>] Unmatched reads\n\
           stats=<txt>           Per-class read and base count statistics\n\
           rpkm=<txt>            Per-class RPKM and FPKM quantification table\n\
           refstats=<txt>        Per-reference-file quantification table\n\
           k=31                  K-mer length (1..31)\n\
           hdist=0               Hamming distance (0 or 1)\n\
           minkmerhits=1         Minimum k-mer hits to match\n\
           minkmerfraction=0.0   Minimum fraction of read k-mers matching\n\
           ambig=random          Tie-breaking: first|all|toss|random\n\
           refnames=f            Group by reference file name instead of scaffold name\n\
           t=<N>                 Worker threads"
    );
}
