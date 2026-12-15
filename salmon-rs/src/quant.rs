//! Parallel alignment-free quasi-mapping, paired-end concordant orientation & FLD learning,
//! equivalence-class aggregation, and Salmon-compatible output emission.

use crate::em::{
    fld_mean_sd, gc_to_bin, run_em, EmConfig, EmResult, GC_BINS, MAX_FRAG_LEN,
};
use crate::index::{unpack_posting, PostingHit, SqiIndex};
use crate::io::{
    fx_hashmap_with_capacity, json_escape, load_contig_to_bin, load_gff_gene_to_contig_checked,
    open_writer, read_paired_batch, FastqReader, FxHashMap, GffContigLookup,
};
use crate::kmer::{extract_minimizers, Minimizer, MinimizerScratch};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Mutex};
use std::thread;

const BATCH_SIZE: usize = 4096;
const AUTODETECT_PAIRS: usize = 16384;
const MAX_OFFSET_DRIFT: i32 = 10;
const MIN_FRAG_LEN: i32 = 20;

/// Supported sequencing library strandness & orientation types.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LibType {
    Auto,
    IU,
    ISF,
    ISR,
    U,
    SF,
    SR,
}

impl LibType {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_uppercase().as_str() {
            "A" | "AUTO" => Ok(Self::Auto),
            "IU" => Ok(Self::IU),
            "ISF" => Ok(Self::ISF),
            "ISR" => Ok(Self::ISR),
            "U" => Ok(Self::U),
            "SF" => Ok(Self::SF),
            "SR" => Ok(Self::SR),
            other => Err(format!(
                "Unsupported --libtype '{other}' (expected A, IU, ISF, ISR, U, SF, or SR)"
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "A",
            Self::IU => "IU",
            Self::ISF => "ISF",
            Self::ISR => "ISR",
            Self::U => "U",
            Self::SF => "SF",
            Self::SR => "SR",
        }
    }
}

/// Input read mode (paired-end or single-end).
#[derive(Clone, Debug)]
pub enum ReadInput {
    Paired { r1: PathBuf, r2: PathBuf },
    Single { reads: PathBuf },
}

/// Configuration for `salmon-rs quant`.
#[derive(Clone, Debug)]
pub struct QuantConfig {
    pub index_path: PathBuf,
    pub input: ReadInput,
    pub out_dir: PathBuf,
    pub libtype: LibType,
    pub threads: usize,
    pub max_frag_len: usize,
    pub allow_orphans: bool,
    pub em: EmConfig,
    pub bins_path: Option<PathBuf>,
    pub gff_path: Option<PathBuf>,
}

/// Complete summary of a quantification run.
#[derive(Clone, Debug)]
pub struct QuantSummary {
    pub libtype_requested: LibType,
    pub libtype_detected: LibType,
    pub num_targets: usize,
    pub num_processed: u64,
    pub num_mapped: u64,
    pub num_concordant: u64,
    pub num_orphan_rescued: u64,
    pub num_eq_classes: usize,
    pub frag_len_mean: f64,
    pub frag_len_sd: f64,
    pub em_iters: usize,
    pub em_converged: bool,
    pub em_final_delta: f64,
    pub sum_num_reads: f64,
    pub sum_tpm: f64,
    pub mag_rows: usize,
}

#[derive(Clone, Copy, Debug)]
struct RawHit {
    tx_id: u32,
    is_rev: bool,
    offset: i32,
    r_pos: u32,
    t_pos: u32,
}

#[derive(Clone, Copy, Debug)]
struct ReadChain {
    tx_id: u32,
    is_rev: bool,
    offset: i32,
    hits: u32,
    span: u32,
}

/// Reusable per-thread buffers to eliminate inner-loop heap allocations.
struct MapperScratch {
    min_scratch: MinimizerScratch,
    mins1: Vec<Minimizer>,
    mins2: Vec<Minimizer>,
    raw_hits: Vec<RawHit>,
    chains1: Vec<ReadChain>,
    chains2: Vec<ReadChain>,
    pair_candidates: Vec<(u32, u32, i32)>, // (tx_id, score, frag_len)
    eq_buf: Vec<u32>,
}

impl MapperScratch {
    fn new() -> Self {
        Self {
            min_scratch: MinimizerScratch::new(),
            mins1: Vec::with_capacity(128),
            mins2: Vec::with_capacity(128),
            raw_hits: Vec::with_capacity(512),
            chains1: Vec::with_capacity(64),
            chains2: Vec::with_capacity(64),
            pair_candidates: Vec::with_capacity(32),
            eq_buf: Vec::with_capacity(16),
        }
    }
}

/// Thread-local quantification accumulator merged deterministically after mapping.
struct WorkerAccum {
    eq_counts: FxHashMap<Vec<u32>, u64>,
    fld_hist: Vec<u64>,
    obs_gc: [u64; GC_BINS],
    num_processed: u64,
    num_mapped: u64,
    num_concordant: u64,
    num_orphan_rescued: u64,
}

impl WorkerAccum {
    fn new(max_frag_len: usize) -> Self {
        Self {
            eq_counts: fx_hashmap_with_capacity(8192),
            fld_hist: vec![0u64; max_frag_len + 1],
            obs_gc: [0u64; GC_BINS],
            num_processed: 0,
            num_mapped: 0,
            num_concordant: 0,
            num_orphan_rescued: 0,
        }
    }

    #[inline]
    fn record_eq(&mut self, txs: &[u32]) {
        if let Some(cnt) = self.eq_counts.get_mut(txs) {
            *cnt += 1;
        } else {
            self.eq_counts.insert(txs.to_vec(), 1);
        }
    }

    fn merge(&mut self, other: Self) {
        self.num_processed += other.num_processed;
        self.num_mapped += other.num_mapped;
        self.num_concordant += other.num_concordant;
        self.num_orphan_rescued += other.num_orphan_rescued;
        for (dst, src) in self.fld_hist.iter_mut().zip(other.fld_hist.iter()) {
            *dst += *src;
        }
        for b in 0..GC_BINS {
            self.obs_gc[b] += other.obs_gc[b];
        }
        for (k, v) in other.eq_counts {
            *self.eq_counts.entry(k).or_insert(0) += v;
        }
    }
}

/// Chains collinear minimizer hits for a single read and outputs chains sorted by `(tx_id, is_rev)`.
fn map_single_read(
    index: &SqiIndex,
    seq: &[u8],
    min_scratch: &mut MinimizerScratch,
    mins: &mut Vec<Minimizer>,
    raw_hits: &mut Vec<RawHit>,
    chains_out: &mut Vec<ReadChain>,
) -> usize {
    chains_out.clear();
    let k = index.k;
    let r_len = seq.len();
    if r_len < k {
        return 0;
    }

    extract_minimizers(seq, k, index.w, min_scratch, mins);
    let n_mins = mins.len();
    if n_mins == 0 {
        return 0;
    }

    raw_hits.clear();
    let k_i32 = k as i32;
    let r_len_i32 = r_len as i32;

    for m in mins.iter() {
        let Some(hit) = index.lookup(m.hash) else {
            continue;
        };
        let push_posting = |p: u64, hits_vec: &mut Vec<RawHit>| {
            let (tx_id, t_pos, t_is_rc) = unpack_posting(p);
            if !m.is_pal {
                let is_rev = m.is_rc != t_is_rc;
                let offset = if !is_rev {
                    t_pos as i32 - m.pos as i32
                } else {
                    t_pos as i32 + m.pos as i32 + k_i32 - r_len_i32
                };
                hits_vec.push(RawHit {
                    tx_id,
                    is_rev,
                    offset,
                    r_pos: m.pos,
                    t_pos,
                });
            } else {
                let off_f = t_pos as i32 - m.pos as i32;
                let off_r = t_pos as i32 + m.pos as i32 + k_i32 - r_len_i32;
                hits_vec.push(RawHit {
                    tx_id,
                    is_rev: false,
                    offset: off_f,
                    r_pos: m.pos,
                    t_pos,
                });
                hits_vec.push(RawHit {
                    tx_id,
                    is_rev: true,
                    offset: off_r,
                    r_pos: m.pos,
                    t_pos,
                });
            }
        };

        match hit {
            PostingHit::Single(p) => push_posting(p, raw_hits),
            PostingHit::Slice(slice) => {
                for &p in slice {
                    push_posting(p, raw_hits);
                }
            }
        }
    }

    if raw_hits.is_empty() {
        return n_mins;
    }

    raw_hits.sort_unstable_by_key(|h| (h.tx_id, h.is_rev, h.offset, h.r_pos));

    let min_hits: u32 = if k >= 25 || n_mins <= 1 { 1 } else { 2 };
    let max_hits_cap = n_mins as u32;

    let mut i = 0usize;
    let total = raw_hits.len();
    while i < total {
        let tx_id = raw_hits[i].tx_id;
        let is_rev = raw_hits[i].is_rev;

        // Scan all hits belonging to `(tx_id, is_rev)` and keep the strongest collinear cluster.
        let mut group_end = i + 1;
        while group_end < total
            && raw_hits[group_end].tx_id == tx_id
            && raw_hits[group_end].is_rev == is_rev
        {
            group_end += 1;
        }

        let mut best_chain: Option<ReadChain> = None;
        let tx_len = index.tx_lengths[tx_id as usize] as i32;
        let mut c_start = i;
        while c_start < group_end {
            let anchor_off = raw_hits[c_start].offset;
            let mut c_end = c_start + 1;
            while c_end < group_end && raw_hits[c_end].offset - anchor_off <= MAX_OFFSET_DRIFT {
                c_end += 1;
            }

            let mut min_r = raw_hits[c_start].r_pos;
            let mut max_r = min_r;
            let mut min_t = raw_hits[c_start].t_pos;
            let mut max_t = min_t;
            let mut count = 1u32;
            let mut prev_r = min_r;
            for h in &raw_hits[c_start + 1..c_end] {
                if h.r_pos != prev_r {
                    count += 1;
                    prev_r = h.r_pos;
                }
                if h.r_pos < min_r {
                    min_r = h.r_pos;
                }
                if h.r_pos > max_r {
                    max_r = h.r_pos;
                }
                if h.t_pos < min_t {
                    min_t = h.t_pos;
                }
                if h.t_pos > max_t {
                    max_t = h.t_pos;
                }
            }

            let capped = count.min(max_hits_cap);
            if capped >= min_hits {
                let r_span = (max_r - min_r) + (k as u32);
                let t_span = (max_t - min_t) + (k as u32);
                let span = r_span.min(t_span);
                let mid = c_start + (c_end - c_start) / 2;
                let offset = raw_hits[mid].offset;
                let ov_start = offset.max(0);
                let ov_end = (offset + r_len_i32).min(tx_len);
                let expected_ov = (ov_end - ov_start).max(0) as u32;
                // Selective-alignment span filter: matched collinear span on both read and
                // transcript must cover >= 50% of the expected overlap.
                if expected_ov >= (k as u32) && span.saturating_mul(2) >= expected_ov {
                    let cand = ReadChain {
                        tx_id,
                        is_rev,
                        offset,
                        hits: capped,
                        span,
                    };
                    match best_chain {
                        None => best_chain = Some(cand),
                        Some(prev) => {
                            if cand.hits > prev.hits
                                || (cand.hits == prev.hits && cand.span > prev.span)
                            {
                                best_chain = Some(cand);
                            }
                        }
                    }
                }
            }

            // Advance past the current distinct offset (if the window covers the whole group, done).
            if c_end == group_end {
                break;
            }
            let mut next_start = c_start + 1;
            while next_start < group_end && raw_hits[next_start].offset == anchor_off {
                next_start += 1;
            }
            c_start = next_start;
        }

        if let Some(ch) = best_chain {
            chains_out.push(ch);
        }
        i = group_end;
    }

    n_mins
}

/// Checks whether a single-read chain satisfies the strand requirement of `libtype`.
#[inline]
fn single_strand_ok(is_rev: bool, libtype: LibType) -> bool {
    match libtype {
        LibType::SF => !is_rev,
        LibType::SR => is_rev,
        _ => true,
    }
}

/// Checks whether a `(c1, c2)` pair on the same transcript is inward-concordant under `libtype`.
/// Returns `Some(frag_len)` when concordant.
#[inline]
fn check_concordant_pair(
    c1: &ReadChain,
    len1: usize,
    c2: &ReadChain,
    len2: usize,
    libtype: LibType,
    max_frag_len: usize,
) -> Option<i32> {
    let orient_ok = match libtype {
        LibType::ISF => !c1.is_rev && c2.is_rev,
        LibType::ISR => c1.is_rev && !c2.is_rev,
        LibType::IU | LibType::U | LibType::Auto => c1.is_rev != c2.is_rev,
        LibType::SF => !c1.is_rev && c2.is_rev,
        LibType::SR => c1.is_rev && !c2.is_rev,
    };
    if !orient_ok {
        return None;
    }

    let (fwd_pos, rev_pos, rev_len) = if !c1.is_rev {
        (c1.offset, c2.offset, len2 as i32)
    } else {
        (c2.offset, c1.offset, len1 as i32)
    };

    if fwd_pos > rev_pos + 10 {
        return None;
    }
    let frag_len = (rev_pos + rev_len) - fwd_pos;
    if frag_len < MIN_FRAG_LEN || frag_len > max_frag_len as i32 {
        return None;
    }
    Some(frag_len)
}

/// Infers `ISF` / `ISR` / `IU` deterministically from a prefix of paired-end reads.
fn autodetect_paired_libtype(
    index: &SqiIndex,
    batches: &[Vec<(Vec<u8>, Vec<u8>)>],
    max_frag_len: usize,
) -> LibType {
    let mut scratch = MapperScratch::new();
    let mut n_isf = 0u64;
    let mut n_isr = 0u64;

    for batch in batches {
        for (s1, s2) in batch {
            map_single_read(
                index,
                s1,
                &mut scratch.min_scratch,
                &mut scratch.mins1,
                &mut scratch.raw_hits,
                &mut scratch.chains1,
            );
            if scratch.chains1.is_empty() {
                continue;
            }
            map_single_read(
                index,
                s2,
                &mut scratch.min_scratch,
                &mut scratch.mins2,
                &mut scratch.raw_hits,
                &mut scratch.chains2,
            );
            if scratch.chains2.is_empty() {
                continue;
            }

            // Merge-join on `tx_id` to find unambiguous concordant orientations.
            let mut i = 0usize;
            let mut j = 0usize;
            let mut best_score = 0u32;
            let mut best_isf = false;
            let mut best_isr = false;
            while i < scratch.chains1.len() && j < scratch.chains2.len() {
                let t1 = scratch.chains1[i].tx_id;
                let t2 = scratch.chains2[j].tx_id;
                if t1 < t2 {
                    i += 1;
                } else if t2 < t1 {
                    j += 1;
                } else {
                    let mut i_end = i + 1;
                    while i_end < scratch.chains1.len() && scratch.chains1[i_end].tx_id == t1 {
                        i_end += 1;
                    }
                    let mut j_end = j + 1;
                    while j_end < scratch.chains2.len() && scratch.chains2[j_end].tx_id == t2 {
                        j_end += 1;
                    }
                    for a in i..i_end {
                        for b in j..j_end {
                            let c1 = &scratch.chains1[a];
                            let c2 = &scratch.chains2[b];
                            if check_concordant_pair(
                                c1,
                                s1.len(),
                                c2,
                                s2.len(),
                                LibType::IU,
                                max_frag_len,
                            )
                            .is_some()
                            {
                                let sc = c1.hits + c2.hits;
                                if sc > best_score {
                                    best_score = sc;
                                    best_isf = !c1.is_rev && c2.is_rev;
                                    best_isr = c1.is_rev && !c2.is_rev;
                                } else if sc == best_score {
                                    if !c1.is_rev && c2.is_rev {
                                        best_isf = true;
                                    }
                                    if c1.is_rev && !c2.is_rev {
                                        best_isr = true;
                                    }
                                }
                            }
                        }
                    }
                    i = i_end;
                    j = j_end;
                }
            }
            if best_score > 0 && (best_isf ^ best_isr) {
                if best_isf {
                    n_isf += 1;
                } else {
                    n_isr += 1;
                }
            }
        }
    }

    let total = n_isf + n_isr;
    if total >= 50 {
        let isf_frac = n_isf as f64 / total as f64;
        let isr_frac = n_isr as f64 / total as f64;
        if isf_frac >= 0.85 {
            return LibType::ISF;
        }
        if isr_frac >= 0.85 {
            return LibType::ISR;
        }
    }
    LibType::IU
}

/// Maps a single-end batch into a worker accumulator.
fn process_single_batch(
    index: &SqiIndex,
    batch: &[Vec<u8>],
    libtype: LibType,
    scratch: &mut MapperScratch,
    accum: &mut WorkerAccum,
) {
    for seq in batch {
        accum.num_processed += 1;

        map_single_read(
            index,
            seq,
            &mut scratch.min_scratch,
            &mut scratch.mins1,
            &mut scratch.raw_hits,
            &mut scratch.chains1,
        );
        if scratch.chains1.is_empty() {
            continue;
        }

        let mut max_hits = 0u32;
        for ch in &scratch.chains1 {
            if single_strand_ok(ch.is_rev, libtype) && ch.hits > max_hits {
                max_hits = ch.hits;
            }
        }
        if max_hits == 0 {
            continue;
        }

        scratch.eq_buf.clear();
        for ch in &scratch.chains1 {
            if single_strand_ok(ch.is_rev, libtype) && ch.hits == max_hits {
                if scratch.eq_buf.last() != Some(&ch.tx_id) {
                    scratch.eq_buf.push(ch.tx_id);
                }
            }
        }
        if !scratch.eq_buf.is_empty() {
            accum.num_mapped += 1;
            accum.num_concordant += 1;
            if scratch.eq_buf.len() == 1 {
                let gcb = gc_to_bin(index.tx_gc[scratch.eq_buf[0] as usize]);
                accum.obs_gc[gcb] += 1;
            }
            accum.record_eq(&scratch.eq_buf);
        }
    }
}

/// Maps a paired-end batch into a worker accumulator.
fn process_paired_batch(
    index: &SqiIndex,
    batch: &[(Vec<u8>, Vec<u8>)],
    libtype: LibType,
    max_frag_len: usize,
    allow_orphans: bool,
    scratch: &mut MapperScratch,
    accum: &mut WorkerAccum,
) {
    for (s1, s2) in batch {
        accum.num_processed += 1;

        let n_m1 = map_single_read(
            index,
            s1,
            &mut scratch.min_scratch,
            &mut scratch.mins1,
            &mut scratch.raw_hits,
            &mut scratch.chains1,
        );
        let n_m2 = map_single_read(
            index,
            s2,
            &mut scratch.min_scratch,
            &mut scratch.mins2,
            &mut scratch.raw_hits,
            &mut scratch.chains2,
        );

        if scratch.chains1.is_empty() && scratch.chains2.is_empty() {
            continue;
        }

        // Merge-join R1 and R2 chains on `tx_id` to find concordant pairs.
        scratch.pair_candidates.clear();
        let mut shared_any_tx = false;
        let mut i = 0usize;
        let mut j = 0usize;
        while i < scratch.chains1.len() && j < scratch.chains2.len() {
            let t1 = scratch.chains1[i].tx_id;
            let t2 = scratch.chains2[j].tx_id;
            if t1 < t2 {
                i += 1;
            } else if t2 < t1 {
                j += 1;
            } else {
                shared_any_tx = true;
                let mut i_end = i + 1;
                while i_end < scratch.chains1.len() && scratch.chains1[i_end].tx_id == t1 {
                    i_end += 1;
                }
                let mut j_end = j + 1;
                while j_end < scratch.chains2.len() && scratch.chains2[j_end].tx_id == t2 {
                    j_end += 1;
                }

                let mut best_tx_score = 0u32;
                let mut best_tx_flen = 0i32;
                for a in i..i_end {
                    for b in j..j_end {
                        let c1 = &scratch.chains1[a];
                        let c2 = &scratch.chains2[b];
                        if let Some(flen) = check_concordant_pair(
                            c1,
                            s1.len(),
                            c2,
                            s2.len(),
                            libtype,
                            max_frag_len,
                        ) {
                            let sc = c1.hits + c2.hits;
                            if sc > best_tx_score {
                                best_tx_score = sc;
                                best_tx_flen = flen;
                            }
                        }
                    }
                }
                if best_tx_score > 0 {
                    scratch.pair_candidates.push((t1, best_tx_score, best_tx_flen));
                }
                i = i_end;
                j = j_end;
            }
        }

        if !scratch.pair_candidates.is_empty() {
            let mut max_score = 0u32;
            for &(_, sc, _) in &scratch.pair_candidates {
                if sc > max_score {
                    max_score = sc;
                }
            }
            scratch.eq_buf.clear();
            let mut unique_flen = 0i32;
            for &(tx_id, sc, flen) in &scratch.pair_candidates {
                if sc == max_score {
                    scratch.eq_buf.push(tx_id);
                    unique_flen = flen;
                }
            }
            accum.num_mapped += 1;
            accum.num_concordant += 1;
            if scratch.eq_buf.len() == 1 {
                if unique_flen >= 0 && (unique_flen as usize) < accum.fld_hist.len() {
                    accum.fld_hist[unique_flen as usize] += 1;
                }
                let gcb = gc_to_bin(index.tx_gc[scratch.eq_buf[0] as usize]);
                accum.obs_gc[gcb] += 1;
            }
            accum.record_eq(&scratch.eq_buf);
            continue;
        }

        // Pairs sharing a transcript in discordant orientation or distance are rejected.
        if shared_any_tx || !allow_orphans {
            continue;
        }

        // Rescue boundary-crossing / operon-spanning orphans where mates share no transcript.
        let r1_strand_ok = |is_rev: bool| match libtype {
            LibType::ISF | LibType::SF => !is_rev,
            LibType::ISR | LibType::SR => is_rev,
            _ => true,
        };
        let r2_strand_ok = |is_rev: bool| match libtype {
            LibType::ISF | LibType::SF => is_rev,
            LibType::ISR | LibType::SR => !is_rev,
            _ => true,
        };

        let min_orphan1: u32 = if n_m1 >= 4 { 2 } else { 1 };
        let min_orphan2: u32 = if n_m2 >= 4 { 2 } else { 1 };

        let mut best1 = 0u32;
        for ch in &scratch.chains1 {
            if r1_strand_ok(ch.is_rev) && ch.hits >= min_orphan1 && ch.hits > best1 {
                best1 = ch.hits;
            }
        }
        let mut best2 = 0u32;
        for ch in &scratch.chains2 {
            if r2_strand_ok(ch.is_rev) && ch.hits >= min_orphan2 && ch.hits > best2 {
                best2 = ch.hits;
            }
        }

        if best1 == 0 && best2 == 0 {
            continue;
        }

        scratch.eq_buf.clear();
        if best1 > best2 {
            for ch in &scratch.chains1 {
                if r1_strand_ok(ch.is_rev) && ch.hits == best1 {
                    if scratch.eq_buf.last() != Some(&ch.tx_id) {
                        scratch.eq_buf.push(ch.tx_id);
                    }
                }
            }
        } else if best2 > best1 {
            for ch in &scratch.chains2 {
                if r2_strand_ok(ch.is_rev) && ch.hits == best2 {
                    if scratch.eq_buf.last() != Some(&ch.tx_id) {
                        scratch.eq_buf.push(ch.tx_id);
                    }
                }
            }
        } else {
            for ch in &scratch.chains1 {
                if r1_strand_ok(ch.is_rev) && ch.hits == best1 {
                    scratch.eq_buf.push(ch.tx_id);
                }
            }
            for ch in &scratch.chains2 {
                if r2_strand_ok(ch.is_rev) && ch.hits == best2 {
                    scratch.eq_buf.push(ch.tx_id);
                }
            }
            scratch.eq_buf.sort_unstable();
            scratch.eq_buf.dedup();
        }

        if !scratch.eq_buf.is_empty() {
            accum.num_mapped += 1;
            accum.num_orphan_rescued += 1;
            if scratch.eq_buf.len() == 1 {
                let gcb = gc_to_bin(index.tx_gc[scratch.eq_buf[0] as usize]);
                accum.obs_gc[gcb] += 1;
            }
            accum.record_eq(&scratch.eq_buf);
        }
    }
}

/// Runs full quantification (`index` load -> parallel mapping -> EM/VBEM -> outputs).
pub fn run_quant(cfg: &QuantConfig) -> Result<QuantSummary, String> {
    let index = SqiIndex::load(&cfg.index_path)?;
    run_quant_with_index(&index, cfg)
}

/// Runs quantification against an already-loaded `.sqi` index.
pub fn run_quant_with_index(index: &SqiIndex, cfg: &QuantConfig) -> Result<QuantSummary, String> {
    if !cfg.em.fld_mean_prior.is_finite() || cfg.em.fld_mean_prior <= 0.0 {
        return Err(format!(
            "Invalid --fldMean value {}: must be a finite positive number",
            cfg.em.fld_mean_prior
        ));
    }
    if !cfg.em.fld_sd_prior.is_finite() || cfg.em.fld_sd_prior < 0.0 {
        return Err(format!(
            "Invalid --fldSD value {}: must be a finite non-negative number",
            cfg.em.fld_sd_prior
        ));
    }
    if !cfg.em.tol.is_finite() || cfg.em.tol < 0.0 {
        return Err(format!(
            "Invalid --em-tol value {}: must be a finite non-negative number",
            cfg.em.tol
        ));
    }
    if !cfg.em.vb_prior.is_finite() || cfg.em.vb_prior < 0.0 {
        return Err(format!(
            "Invalid --vb-prior value {}: must be a finite non-negative number",
            cfg.em.vb_prior
        ));
    }
    let threads = cfg.threads.max(1);
    let max_frag_len = cfg.max_frag_len.clamp(100, MAX_FRAG_LEN);

    let (accum, detected_libtype) = match &cfg.input {
        ReadInput::Single { reads } => {
            let effective_lib = match cfg.libtype {
                LibType::Auto | LibType::IU => LibType::U,
                other => other,
            };
            let acc = map_single_stream(index, reads, effective_lib, threads, max_frag_len)?;
            (acc, effective_lib)
        }
        ReadInput::Paired { r1, r2 } => {
            map_paired_stream(
                index,
                r1,
                r2,
                cfg.libtype,
                threads,
                max_frag_len,
                cfg.allow_orphans,
            )?
        }
    };

    // Sort equivalence classes deterministically so EM summation order is thread-count invariant.
    let mut eq_classes: Vec<(Vec<u32>, u64)> = accum.eq_counts.into_iter().collect();
    eq_classes.sort_unstable_by(|a, b| a.0.cmp(&b.0));

    let fallback_mean = cfg.em.fld_mean_prior.max(1.0);
    let fallback_sd = cfg.em.fld_sd_prior.max(0.0);

    let (frag_len_mean, frag_len_sd, _fld_n) =
        fld_mean_sd(&accum.fld_hist, fallback_mean, fallback_sd);

    let em_res = run_em(
        &index.tx_lengths,
        &index.tx_gc,
        &eq_classes,
        &accum.fld_hist,
        frag_len_mean,
        frag_len_sd,
        &accum.obs_gc,
        &cfg.em,
    );

    let sum_num_reads: f64 = em_res.num_reads.iter().sum();
    let sum_tpm: f64 = em_res.tpm.iter().sum();

    std::fs::create_dir_all(&cfg.out_dir)
        .map_err(|e| format!("Cannot create output dir {}: {e}", cfg.out_dir.display()))?;

    write_quant_sf(&cfg.out_dir.join("quant.sf"), index, &em_res)?;

    let mag_rows = match (&cfg.bins_path, &cfg.gff_path) {
        (Some(bins), Some(gff)) => {
            write_mag_tpm(&cfg.out_dir.join("mag_tpm.tsv"), index, &em_res, bins, gff)?
        }
        (Some(_), None) | (None, Some(_)) => {
            return Err("Both --bins and --gff are required together to write mag_tpm.tsv".into());
        }
        (None, None) => 0,
    };

    let summary = QuantSummary {
        libtype_requested: cfg.libtype,
        libtype_detected: detected_libtype,
        num_targets: index.num_transcripts(),
        num_processed: accum.num_processed,
        num_mapped: accum.num_mapped,
        num_concordant: accum.num_concordant,
        num_orphan_rescued: accum.num_orphan_rescued,
        num_eq_classes: eq_classes.len(),
        frag_len_mean,
        frag_len_sd,
        em_iters: em_res.iters,
        em_converged: em_res.converged,
        em_final_delta: em_res.final_delta,
        sum_num_reads,
        sum_tpm,
        mag_rows,
    };

    write_meta_info_json(&cfg.out_dir.join("meta_info.json"), index, cfg, &summary)?;
    Ok(summary)
}

fn map_single_stream(
    index: &SqiIndex,
    reads_path: &Path,
    libtype: LibType,
    threads: usize,
    max_frag_len: usize,
) -> Result<WorkerAccum, String> {
    let mut reader = FastqReader::open(reads_path)?;
    if threads <= 1 {
        let mut scratch = MapperScratch::new();
        let mut accum = WorkerAccum::new(max_frag_len);
        let mut batch = Vec::with_capacity(BATCH_SIZE);
        loop {
            let n = reader.read_batch(&mut batch, BATCH_SIZE)?;
            if n == 0 {
                break;
            }
            process_single_batch(index, &batch, libtype, &mut scratch, &mut accum);
        }
        return Ok(accum);
    }

    let (tx, rx) = mpsc::sync_channel::<Vec<Vec<u8>>>(threads * 2);
    let rx_shared = Mutex::new(rx);
    let mut read_err: Option<String> = None;

    let worker_accums = thread::scope(|scope| {
        let mut handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let rx_ref = &rx_shared;
            handles.push(scope.spawn(move || {
                let mut scratch = MapperScratch::new();
                let mut accum = WorkerAccum::new(max_frag_len);
                loop {
                    let batch = {
                        let guard = rx_ref.lock().unwrap();
                        guard.recv()
                    };
                    match batch {
                        Ok(b) => process_single_batch(index, &b, libtype, &mut scratch, &mut accum),
                        Err(_) => break,
                    }
                }
                accum
            }));
        }

        loop {
            let mut batch = Vec::with_capacity(BATCH_SIZE);
            match reader.read_batch(&mut batch, BATCH_SIZE) {
                Ok(0) => break,
                Ok(_) => {
                    if tx.send(batch).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            }
        }
        drop(tx);

        handles
            .into_iter()
            .map(|h| h.join().expect("quant worker panicked"))
            .collect::<Vec<_>>()
    });

    if let Some(e) = read_err {
        return Err(e);
    }

    let mut total = WorkerAccum::new(max_frag_len);
    for a in worker_accums {
        total.merge(a);
    }
    Ok(total)
}

fn map_paired_stream(
    index: &SqiIndex,
    r1_path: &Path,
    r2_path: &Path,
    requested_libtype: LibType,
    threads: usize,
    max_frag_len: usize,
    allow_orphans: bool,
) -> Result<(WorkerAccum, LibType), String> {
    let mut r1 = FastqReader::open(r1_path)?;
    let mut r2 = FastqReader::open(r2_path)?;

    // Buffer prefix batches when auto-detecting libtype so the FASTQ files are read only once.
    let mut prefetched: Vec<Vec<(Vec<u8>, Vec<u8>)>> = Vec::new();
    let effective_libtype = if requested_libtype == LibType::Auto {
        let mut collected = 0usize;
        while collected < AUTODETECT_PAIRS {
            let mut batch = Vec::with_capacity(BATCH_SIZE);
            let n = read_paired_batch(&mut r1, &mut r2, &mut batch, BATCH_SIZE)?;
            if n == 0 {
                break;
            }
            collected += n;
            prefetched.push(batch);
        }
        autodetect_paired_libtype(index, &prefetched, max_frag_len)
    } else if requested_libtype == LibType::U {
        LibType::IU
    } else {
        requested_libtype
    };

    if threads <= 1 {
        let mut scratch = MapperScratch::new();
        let mut accum = WorkerAccum::new(max_frag_len);
        for batch in prefetched {
            process_paired_batch(
                index,
                &batch,
                effective_libtype,
                max_frag_len,
                allow_orphans,
                &mut scratch,
                &mut accum,
            );
        }
        let mut batch = Vec::with_capacity(BATCH_SIZE);
        loop {
            let n = read_paired_batch(&mut r1, &mut r2, &mut batch, BATCH_SIZE)?;
            if n == 0 {
                break;
            }
            process_paired_batch(
                index,
                &batch,
                effective_libtype,
                max_frag_len,
                allow_orphans,
                &mut scratch,
                &mut accum,
            );
        }
        return Ok((accum, effective_libtype));
    }

    let (tx, rx) = mpsc::sync_channel::<Vec<(Vec<u8>, Vec<u8>)>>(threads * 2);
    let rx_shared = Mutex::new(rx);
    let mut read_err: Option<String> = None;

    let worker_accums = thread::scope(|scope| {
        let mut handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let rx_ref = &rx_shared;
            handles.push(scope.spawn(move || {
                let mut scratch = MapperScratch::new();
                let mut accum = WorkerAccum::new(max_frag_len);
                loop {
                    let batch = {
                        let guard = rx_ref.lock().unwrap();
                        guard.recv()
                    };
                    match batch {
                        Ok(b) => process_paired_batch(
                            index,
                            &b,
                            effective_libtype,
                            max_frag_len,
                            allow_orphans,
                            &mut scratch,
                            &mut accum,
                        ),
                        Err(_) => break,
                    }
                }
                accum
            }));
        }

        for batch in prefetched {
            if tx.send(batch).is_err() {
                break;
            }
        }
        loop {
            let mut batch = Vec::with_capacity(BATCH_SIZE);
            match read_paired_batch(&mut r1, &mut r2, &mut batch, BATCH_SIZE) {
                Ok(0) => break,
                Ok(_) => {
                    if tx.send(batch).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            }
        }
        drop(tx);

        handles
            .into_iter()
            .map(|h| h.join().expect("quant worker panicked"))
            .collect::<Vec<_>>()
    });

    if let Some(e) = read_err {
        return Err(e);
    }

    let mut total = WorkerAccum::new(max_frag_len);
    for a in worker_accums {
        total.merge(a);
    }
    Ok((total, effective_libtype))
}

/// Writes the Salmon-compatible 5-column `quant.sf` output file.
fn write_quant_sf(path: &Path, index: &SqiIndex, em: &EmResult) -> Result<(), String> {
    let mut w = open_writer(path)?;
    writeln!(w, "Name\tLength\tEffectiveLength\tTPM\tNumReads")
        .map_err(|e| format!("Failed writing quant.sf header: {e}"))?;
    for i in 0..index.num_transcripts() {
        writeln!(
            w,
            "{}\t{}\t{:.3}\t{:.6}\t{:.3}",
            index.tx_names[i],
            index.tx_lengths[i],
            em.eff_lengths[i],
            em.tpm[i],
            em.num_reads[i]
        )
        .map_err(|e| format!("Failed writing quant.sf row: {e}"))?;
    }
    w.finish()
        .map_err(|e| format!("Failed finalizing quant.sf: {e}"))?;
    Ok(())
}

/// Writes per-MAG transcriptional summary (`mag_tpm.tsv`) using contig->bin and source contig / GFF3 gene->contig maps.
fn write_mag_tpm(
    path: &Path,
    index: &SqiIndex,
    em: &EmResult,
    bins_path: &Path,
    gff_path: &Path,
) -> Result<usize, String> {
    let contig_to_bin = load_contig_to_bin(bins_path)?;
    let gene_to_contig = load_gff_gene_to_contig_checked(gff_path)?;

    struct MagAgg {
        n_genes: usize,
        n_expressed: usize,
        total_reads: f64,
        total_tpm: f64,
        expressed_tpms: Vec<f64>,
    }

    let mut mags: FxHashMap<String, MagAgg> = fx_hashmap_with_capacity(64);
    for i in 0..index.num_transcripts() {
        let name = &index.tx_names[i];
        let source_contig: Option<&str> = match index.tx_contigs.get(i).map(|s| s.as_str()) {
            Some(c) if !c.is_empty() => Some(c),
            _ => match gene_to_contig.get(name) {
                Some(GffContigLookup::Unique(c)) => Some(c.as_str()),
                Some(GffContigLookup::Ambiguous) => {
                    return Err(format!(
                        "Ambiguous GFF3 contig association for target '{name}' across multiple contigs; rebuild the index with --gff or assign unique target IDs"
                    ));
                }
                None => None,
            },
        };
        let bin_name = source_contig
            .and_then(|contig| contig_to_bin.get(contig))
            .map(|s| s.as_str())
            .unwrap_or("unbinned");
        let entry = mags.entry(bin_name.to_string()).or_insert_with(|| MagAgg {
            n_genes: 0,
            n_expressed: 0,
            total_reads: 0.0,
            total_tpm: 0.0,
            expressed_tpms: Vec::new(),
        });
        entry.n_genes += 1;
        let nr = em.num_reads[i];
        let tpm = em.tpm[i];
        entry.total_reads += nr;
        entry.total_tpm += tpm;
        if nr > 0.0 {
            entry.n_expressed += 1;
            entry.expressed_tpms.push(tpm);
        }
    }

    let mut rows: Vec<(String, MagAgg)> = mags.into_iter().collect();
    rows.sort_by(|a, b| {
        b.1.total_tpm
            .total_cmp(&a.1.total_tpm)
            .then_with(|| a.0.cmp(&b.0))
    });

    let mut w = open_writer(path)?;
    writeln!(
        w,
        "bin\tn_genes\tn_expressed_genes\ttotal_num_reads\ttotal_tpm\tmean_tpm\tmedian_expressed_tpm\tpct_transcriptome"
    )
    .map_err(|e| format!("Failed writing mag_tpm.tsv header: {e}"))?;

    for (bin, agg) in &mut rows {
        let mean_tpm = if agg.n_genes > 0 {
            agg.total_tpm / (agg.n_genes as f64)
        } else {
            0.0
        };
        let med_tpm = if agg.expressed_tpms.is_empty() {
            0.0
        } else {
            agg.expressed_tpms.sort_unstable_by(|x, y| x.total_cmp(y));
            let m = agg.expressed_tpms.len();
            if m % 2 == 1 {
                agg.expressed_tpms[m / 2]
            } else {
                0.5 * (agg.expressed_tpms[m / 2 - 1] + agg.expressed_tpms[m / 2])
            }
        };
        let pct = agg.total_tpm / 10_000.0;
        writeln!(
            w,
            "{}\t{}\t{}\t{:.3}\t{:.6}\t{:.6}\t{:.6}\t{:.4}",
            bin, agg.n_genes, agg.n_expressed, agg.total_reads, agg.total_tpm, mean_tpm, med_tpm, pct
        )
        .map_err(|e| format!("Failed writing mag_tpm.tsv row: {e}"))?;
    }
    w.finish()
        .map_err(|e| format!("Failed finalizing mag_tpm.tsv: {e}"))?;
    Ok(rows.len())
}

/// Writes `meta_info.json` recording mapping statistics, FLD estimates, and EM diagnostics.
fn write_meta_info_json(
    path: &Path,
    index: &SqiIndex,
    cfg: &QuantConfig,
    summary: &QuantSummary,
) -> Result<(), String> {
    let pct_mapped = if summary.num_processed > 0 {
        100.0 * (summary.num_mapped as f64) / (summary.num_processed as f64)
    } else {
        0.0
    };
    for (label, val) in [
        ("percent_mapped", pct_mapped),
        ("frag_len_mean", summary.frag_len_mean),
        ("frag_len_sd", summary.frag_len_sd),
        ("em_final_delta", summary.em_final_delta),
        ("sum_num_reads", summary.sum_num_reads),
        ("sum_tpm", summary.sum_tpm),
    ] {
        if !val.is_finite() {
            return Err(format!(
                "Cannot emit valid meta_info.json: non-finite numeric value for '{label}' ({val})"
            ));
        }
    }
    let em_mode = if cfg.em.vbem { "vbem" } else { "em" };
    let json = format!(
        "{{\n  \"salmon_rs_version\": {},\n  \"index_path\": {},\n  \"k\": {},\n  \"w\": {},\n  \"libtype_requested\": {},\n  \"libtype_detected\": {},\n  \"num_targets\": {},\n  \"num_processed\": {},\n  \"num_mapped\": {},\n  \"num_concordant\": {},\n  \"num_orphan_rescued\": {},\n  \"percent_mapped\": {:.4},\n  \"num_eq_classes\": {},\n  \"frag_len_mean\": {:.4},\n  \"frag_len_sd\": {:.4},\n  \"em_mode\": {},\n  \"em_iters\": {},\n  \"em_converged\": {},\n  \"em_final_delta\": {:.9},\n  \"gc_bias_enabled\": {},\n  \"sum_num_reads\": {:.4},\n  \"sum_tpm\": {:.4}\n}}\n",
        json_escape(env!("CARGO_PKG_VERSION")),
        json_escape(&cfg.index_path.display().to_string()),
        index.k,
        index.w,
        json_escape(summary.libtype_requested.as_str()),
        json_escape(summary.libtype_detected.as_str()),
        summary.num_targets,
        summary.num_processed,
        summary.num_mapped,
        summary.num_concordant,
        summary.num_orphan_rescued,
        pct_mapped,
        summary.num_eq_classes,
        summary.frag_len_mean,
        summary.frag_len_sd,
        json_escape(em_mode),
        summary.em_iters,
        summary.em_converged,
        summary.em_final_delta,
        cfg.em.gc_bias,
        summary.sum_num_reads,
        summary.sum_tpm
    );

    let mut w = open_writer(path)?;
    w.write_all(json.as_bytes())
        .map_err(|e| format!("Failed writing meta_info.json: {e}"))?;
    w.finish()
        .map_err(|e| format!("Failed finalizing meta_info.json: {e}"))?;
    Ok(())
}
