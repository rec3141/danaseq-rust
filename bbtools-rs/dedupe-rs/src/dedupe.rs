//! Assembly contig deduplication and containment merging (`dedupe.sh` equivalent).
//!
//! Pipeline:
//! 1. Load sequences into a flat arena and order descending by length.
//! 2. Remove exact forward and reverse-complement duplicates via 128-bit canonical hashing
//!    with byte-exact verification.
//! 3. Build a 2-pass Bloom-filtered sharded CSR minimizer index over remaining contigs
//!    (dropping singletons and capping repetitive minimizer postings).
//! 4. Query contigs in parallel against strictly earlier (longer) contigs using minimizer
//!    diagonal chaining plus exact, ungapped, and anchor-guided banded edit-distance verification.

use std::collections::{HashMap, HashSet};
use std::fs::OpenOptions;
use std::io::{self, BufWriter, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::fastx::{
    infer_format_from_name, revcomp_upper_into, write_fasta, write_fastq, FastxReader, FastxRecord,
    QualityOffset, SeqFormat, BASE_2BIT, UPPER_COMPLEMENT_TABLE,
};
use crate::gzip::{open_auto_reader, validate_output_paths, AutoWriter};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SortOrder {
    Length,
    Name,
    Input,
    None,
}

#[derive(Debug, Clone)]
pub struct DedupeConfig {
    pub inputs: Vec<String>,
    pub out: String,
    pub out_dupes: Option<String>,
    pub clusters_tsv: Option<String>,
    pub min_identity: f64,
    pub min_overlap: usize,
    pub min_length: usize,
    pub max_edits: Option<usize>,
    pub max_subs: usize,
    pub absorb_exact: bool,
    pub absorb_containment: bool,
    pub absorb_rc: bool,
    pub unique_names: bool,
    pub sort: SortOrder,
    pub ascending: bool,
    pub threads: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
    pub wrap: usize,
    pub max_occ: usize,
}

impl Default for DedupeConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            out: "stdout.fa".to_string(),
            out_dupes: None,
            clusters_tsv: None,
            min_identity: 100.0,
            min_overlap: 200,
            min_length: 0,
            max_edits: None,
            max_subs: 0,
            absorb_exact: true,
            absorb_containment: true,
            absorb_rc: true,
            unique_names: true,
            sort: SortOrder::Length,
            ascending: false,
            threads: 2,
            overwrite: true,
            ziplevel: 2,
            wrap: 0,
            max_occ: 256,
        }
    }
}

#[derive(Debug, Clone)]
pub struct DedupeSummary {
    pub input_contigs: usize,
    pub input_bases: u64,
    pub kept_contigs: usize,
    pub kept_bases: u64,
    pub exact_removed: usize,
    pub containment_removed: usize,
    pub elapsed_secs: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AbsorbKind {
    Exact,
    Containment,
}

impl AbsorbKind {
    fn as_str(self) -> &'static str {
        match self {
            Self::Exact => "exact",
            Self::Containment => "containment",
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct AbsorbInfo {
    parent: usize,
    kind: AbsorbKind,
    identity: f32,
    same_strand: bool,
    start: usize,
    end: usize,
}

struct ContigMeta {
    orig_idx: usize,
    name_idx: usize,
    seq_start: usize,
    seq_len: usize,
    qual_start: usize,
    qual_len: usize,
    is_fastq: bool,
}

struct ContigArena {
    names: Vec<String>,
    seq_arena: Vec<u8>,
    qual_arena: Vec<u8>,
    metas: Vec<ContigMeta>,
}

impl ContigArena {
    fn seq(&self, idx: usize) -> &[u8] {
        let m = &self.metas[idx];
        &self.seq_arena[m.seq_start..m.seq_start + m.seq_len]
    }

    fn qual(&self, idx: usize) -> &[u8] {
        let m = &self.metas[idx];
        &self.qual_arena[m.qual_start..m.qual_start + m.qual_len]
    }

    fn name(&self, idx: usize) -> &str {
        &self.names[self.metas[idx].name_idx]
    }
}

/// Runs the full deduplication pipeline according to `cfg`.
pub fn run_dedupe(cfg: &DedupeConfig) -> io::Result<DedupeSummary> {
    let t0 = Instant::now();
    if cfg.inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "dedupe requires at least one input file (in=<file>)",
        ));
    }

    let input_refs: Vec<&str> = cfg.inputs.iter().map(String::as_str).collect();
    let mut output_refs: Vec<&str> = vec![cfg.out.as_str()];
    if let Some(ref p) = cfg.out_dupes {
        output_refs.push(p.as_str());
    }
    if let Some(ref p) = cfg.clusters_tsv {
        output_refs.push(p.as_str());
    }
    validate_output_paths(&input_refs, &output_refs, cfg.overwrite)?;

    let mut arena = load_contigs(&cfg.inputs, cfg.min_length)?;
    let n = arena.metas.len();
    let input_bases: u64 = arena.metas.iter().map(|m| m.seq_len as u64).sum();

    if cfg.unique_names {
        ensure_unique_names(&mut arena.names);
    }

    // Order descending by length (stable on original index) so every potential container precedes its query.
    arena.metas.sort_by(|a, b| {
        b.seq_len
            .cmp(&a.seq_len)
            .then_with(|| a.orig_idx.cmp(&b.orig_idx))
    });

    let threads = cfg.threads.max(1);
    let mut absorbed: Vec<Option<AbsorbInfo>> = vec![None; n];
    let mut exact_removed = 0usize;
    let mut containment_removed = 0usize;

    // Stage 1: Exact forward and reverse-complement duplicate removal.
    if cfg.absorb_exact && n > 1 {
        let hashes = compute_canonical_hashes(&arena, cfg.absorb_rc, threads);
        let mut buckets: HashMap<(usize, u128), Vec<usize>> = HashMap::with_capacity(n);
        for i in 0..n {
            let len = arena.metas[i].seq_len;
            let key = (len, hashes[i]);
            let mut matched = None;
            if let Some(cands) = buckets.get(&key) {
                let s_i = arena.seq(i);
                for &rep in cands {
                    let s_r = arena.seq(rep);
                    if s_i == s_r {
                        matched = Some((rep, true));
                        break;
                    }
                    if cfg.absorb_rc && eq_revcomp(s_i, s_r) {
                        matched = Some((rep, false));
                        break;
                    }
                }
            }
            if let Some((rep, same_strand)) = matched {
                absorbed[i] = Some(AbsorbInfo {
                    parent: rep,
                    kind: AbsorbKind::Exact,
                    identity: 100.0,
                    same_strand,
                    start: 0,
                    end: len,
                });
                exact_removed += 1;
            } else {
                buckets.entry(key).or_default().push(i);
            }
        }
    }

    // Stage 2: Exact and high-identity containment absorption via minimizer index.
    let active_indices: Vec<usize> = (0..n).filter(|&i| absorbed[i].is_none()).collect();
    if cfg.absorb_containment && active_indices.len() > 1 {
        let active_bases: u64 = active_indices
            .iter()
            .map(|&i| arena.metas[i].seq_len as u64)
            .sum();
        let (k, w) = choose_minimizer_params(cfg.min_identity, active_bases);

        let index = build_minimizer_index(&arena, &active_indices, k, w, cfg.max_occ, threads);
        let stage2_hits = query_containments(
            &arena,
            &active_indices,
            &index,
            k,
            w,
            cfg,
            threads,
        );

        // Apply hits and verify transitive roots so every absorbed contig is represented by a kept contig.
        for (a_idx, hit) in stage2_hits.into_iter().enumerate() {
            if let Some(info) = hit {
                let global_q = active_indices[a_idx];
                let global_p = active_indices[info.parent];
                absorbed[global_q] = Some(AbsorbInfo {
                    parent: global_p,
                    ..info
                });
            }
        }

        // Resolve chains: if q -> p -> root, verify q against root when min_identity < 100.
        let mut rc_buf = Vec::new();
        let mut dp_buf = BandedScratch::default();
        for &q in &active_indices {
            if let Some(info) = absorbed[q] {
                let mut root = info.parent;
                let mut depth = 0usize;
                while let Some(p_info) = absorbed[root] {
                    root = p_info.parent;
                    depth += 1;
                    if depth > n {
                        break;
                    }
                }
                if root != info.parent {
                    if cfg.min_identity >= 100.0 && cfg.max_edits.unwrap_or(0) == 0 && cfg.max_subs == 0 {
                        absorbed[q] = Some(AbsorbInfo {
                            parent: root,
                            ..info
                        });
                    } else {
                        // Direct verification against the kept root prevents identity drift across chains.
                        let ok = verify_against_target(
                            arena.seq(q),
                            arena.seq(root),
                            k,
                            w,
                            cfg,
                            &mut rc_buf,
                            &mut dp_buf,
                        );
                        if let Some((id, same_strand, start, end)) = ok {
                            absorbed[q] = Some(AbsorbInfo {
                                parent: root,
                                kind: AbsorbKind::Containment,
                                identity: id as f32,
                                same_strand,
                                start,
                                end,
                            });
                        } else {
                            absorbed[q] = None;
                        }
                    }
                }
            }
        }

        for &q in &active_indices {
            if absorbed[q].is_some() {
                containment_removed += 1;
            }
        }
    }

    // Resolve final roots for exact duplicates whose representative was later absorbed by containment.
    for i in 0..n {
        if let Some(mut info) = absorbed[i] {
            let mut root = info.parent;
            let mut depth = 0usize;
            while let Some(p_info) = absorbed[root] {
                root = p_info.parent;
                depth += 1;
                if depth > n {
                    break;
                }
            }
            info.parent = root;
            absorbed[i] = Some(info);
        }
    }

    // Determine output ordering for kept contigs.
    let mut kept_order: Vec<usize> = (0..n).filter(|&i| absorbed[i].is_none()).collect();
    sort_indices(&arena, &mut kept_order, cfg.sort, cfg.ascending);

    let kept_contigs = kept_order.len();
    let kept_bases: u64 = kept_order
        .iter()
        .map(|&i| arena.metas[i].seq_len as u64)
        .sum();

    // Write retained contigs.
    write_selected_contigs(&arena, &kept_order, &cfg.out, cfg.overwrite, cfg.ziplevel, cfg.wrap)?;

    // Optionally write removed duplicates.
    if let Some(ref dup_path) = cfg.out_dupes {
        let mut dup_order: Vec<usize> = (0..n).filter(|&i| absorbed[i].is_some()).collect();
        sort_indices(&arena, &mut dup_order, cfg.sort, cfg.ascending);
        write_selected_contigs(&arena, &dup_order, dup_path, cfg.overwrite, cfg.ziplevel, cfg.wrap)?;
    }

    // Optionally emit cluster membership TSV.
    if let Some(ref tsv_path) = cfg.clusters_tsv {
        write_clusters_tsv(&arena, &absorbed, tsv_path, cfg.overwrite)?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    Ok(DedupeSummary {
        input_contigs: n,
        input_bases,
        kept_contigs,
        kept_bases,
        exact_removed,
        containment_removed,
        elapsed_secs: elapsed,
    })
}

fn load_contigs(inputs: &[String], min_length: usize) -> io::Result<ContigArena> {
    let mut names = Vec::new();
    let mut seq_arena = Vec::new();
    let mut qual_arena = Vec::new();
    let mut metas = Vec::new();
    let mut rec = FastxRecord::default();
    let mut orig_idx = 0usize;

    for path in inputs {
        let reader = open_auto_reader(path)?;
        let hint = infer_format_from_name(path);
        let mut fx = FastxReader::new(reader, hint, QualityOffset::Auto);
        while fx.next_record(&mut rec)? {
            if rec.seq.len() < min_length {
                continue;
            }
            let seq_start = seq_arena.len();
            seq_arena.reserve(rec.seq.len());
            for &b in &rec.seq {
                seq_arena.push(b.to_ascii_uppercase());
            }
            let qual_start = qual_arena.len();
            if rec.is_fastq {
                qual_arena.extend_from_slice(&rec.qual);
            }
            let name_idx = names.len();
            names.push(String::from_utf8_lossy(&rec.header).into_owned());
            metas.push(ContigMeta {
                orig_idx,
                name_idx,
                seq_start,
                seq_len: rec.seq.len(),
                qual_start,
                qual_len: if rec.is_fastq { rec.qual.len() } else { 0 },
                is_fastq: rec.is_fastq,
            });
            orig_idx += 1;
        }
    }

    Ok(ContigArena {
        names,
        seq_arena,
        qual_arena,
        metas,
    })
}

fn ensure_unique_names(names: &mut [String]) {
    let mut seen: HashSet<String> = HashSet::with_capacity(names.len());
    let mut counts: HashMap<String, usize> = HashMap::new();
    for name in names.iter_mut() {
        let base_id = name.split_whitespace().next().unwrap_or("").to_string();
        if seen.insert(base_id.clone()) {
            continue;
        }
        let c = counts.entry(base_id.clone()).or_insert(1);
        loop {
            *c += 1;
            let cand_id = format!("{}_{}", base_id, *c);
            if seen.insert(cand_id.clone()) {
                if let Some(pos) = name.find(|ch: char| ch.is_ascii_whitespace()) {
                    let rest = &name[pos..];
                    *name = format!("{}{}", cand_id, rest);
                } else {
                    *name = cand_id;
                }
                break;
            }
        }
    }
}

fn sort_indices(arena: &ContigArena, order: &mut [usize], sort: SortOrder, ascending: bool) {
    match sort {
        SortOrder::Length => {
            order.sort_by(|&a, &b| {
                let cmp = arena.metas[b]
                    .seq_len
                    .cmp(&arena.metas[a].seq_len)
                    .then_with(|| arena.metas[a].orig_idx.cmp(&arena.metas[b].orig_idx));
                if ascending { cmp.reverse() } else { cmp }
            });
        }
        SortOrder::Name => {
            order.sort_by(|&a, &b| {
                let cmp = arena.name(a).cmp(arena.name(b));
                if ascending { cmp } else { cmp.reverse() }
            });
        }
        SortOrder::Input => {
            order.sort_by(|&a, &b| {
                let cmp = arena.metas[a].orig_idx.cmp(&arena.metas[b].orig_idx);
                if ascending { cmp } else { cmp.reverse() }
            });
        }
        SortOrder::None => {}
    }
}

fn write_selected_contigs(
    arena: &ContigArena,
    order: &[usize],
    out_spec: &str,
    overwrite: bool,
    ziplevel: i32,
    wrap: usize,
) -> io::Result<()> {
    let mut writer = AutoWriter::create(out_spec, overwrite, ziplevel)?;
    let out_fmt = infer_format_from_name(out_spec);
    let mut fake_buf = Vec::new();
    for &idx in order {
        let m = &arena.metas[idx];
        let fmt = out_fmt.unwrap_or(if m.is_fastq {
            SeqFormat::Fastq
        } else {
            SeqFormat::Fasta
        });
        match fmt {
            SeqFormat::Fasta => {
                write_fasta(&mut writer, arena.name(idx).as_bytes(), arena.seq(idx), wrap)?;
            }
            SeqFormat::Fastq => {
                write_fastq(
                    &mut writer,
                    arena.name(idx).as_bytes(),
                    arena.seq(idx),
                    arena.qual(idx),
                    b'I',
                    &mut fake_buf,
                )?;
            }
        }
    }
    writer.finish()
}

fn write_clusters_tsv(
    arena: &ContigArena,
    absorbed: &[Option<AbsorbInfo>],
    path: &str,
    overwrite: bool,
) -> io::Result<()> {
    let p = std::path::Path::new(path);
    let mut opts = OpenOptions::new();
    opts.write(true);
    if overwrite {
        opts.create(true).truncate(true);
    } else {
        opts.create_new(true);
    }
    let file = opts.open(p).map_err(|e| {
        if e.kind() == io::ErrorKind::AlreadyExists {
            io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("cluster TSV '{}' already exists (use ow=t to overwrite)", path),
            )
        } else {
            e
        }
    })?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "contig\trepresentative\tstatus\tidentity\tstrand\tquery_len\trep_len\tstart\tend"
    )?;
    for i in 0..arena.metas.len() {
        let qname = arena.name(i).split_whitespace().next().unwrap_or("");
        let qlen = arena.metas[i].seq_len;
        if let Some(info) = absorbed[i] {
            let rname = arena.name(info.parent).split_whitespace().next().unwrap_or("");
            let rlen = arena.metas[info.parent].seq_len;
            let strand = if info.same_strand { '+' } else { '-' };
            writeln!(
                w,
                "{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}",
                qname,
                rname,
                info.kind.as_str(),
                info.identity,
                strand,
                qlen,
                rlen,
                info.start,
                info.end
            )?;
        } else {
            writeln!(
                w,
                "{}\t{}\tkept\t100.00\t+\t{}\t{}\t0\t{}",
                qname, qname, qlen, qlen, qlen
            )?;
        }
    }
    w.flush()
}

/// Computes dual 64-bit FNV/SplitMix canonical sequence hashes in parallel.
fn compute_canonical_hashes(arena: &ContigArena, absorb_rc: bool, threads: usize) -> Vec<u128> {
    let n = arena.metas.len();
    let mut out = vec![0u128; n];
    let chunk_size = (n + threads - 1) / threads;
    std::thread::scope(|s| {
        for (tid, out_chunk) in out.chunks_mut(chunk_size.max(1)).enumerate() {
            let start = tid * chunk_size.max(1);
            s.spawn(move || {
                for (off, slot) in out_chunk.iter_mut().enumerate() {
                    let seq = arena.seq(start + off);
                    let fwd = hash128_fwd(seq);
                    *slot = if absorb_rc {
                        fwd.min(hash128_rc(seq))
                    } else {
                        fwd
                    };
                }
            });
        }
    });
    out
}

#[inline]
fn hash128_fwd(seq: &[u8]) -> u128 {
    let mut h1: u64 = 0xcbf29ce484222325;
    let mut h2: u64 = 0x9e3779b97f4a7c15;
    for &b in seq {
        h1 = (h1 ^ (b as u64)).wrapping_mul(0x100000001b3);
        h2 = (h2 ^ (b as u64)).wrapping_mul(0xbf58476d1ce4e5b9);
        h2 ^= h2 >> 29;
    }
    ((h1 as u128) << 64) | (h2 as u128)
}

#[inline]
fn hash128_rc(seq: &[u8]) -> u128 {
    let mut h1: u64 = 0xcbf29ce484222325;
    let mut h2: u64 = 0x9e3779b97f4a7c15;
    for &b in seq.iter().rev() {
        let cb = UPPER_COMPLEMENT_TABLE[b as usize] as u64;
        h1 = (h1 ^ cb).wrapping_mul(0x100000001b3);
        h2 = (h2 ^ cb).wrapping_mul(0xbf58476d1ce4e5b9);
        h2 ^= h2 >> 29;
    }
    ((h1 as u128) << 64) | (h2 as u128)
}

#[inline]
fn eq_revcomp(a: &[u8], b: &[u8]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let n = a.len();
    for i in 0..n {
        if a[i] != UPPER_COMPLEMENT_TABLE[b[n - 1 - i] as usize] {
            return false;
        }
    }
    true
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Chooses minimizer `(k, w)` balancing sensitivity at `min_identity` and memory at `total_bases`.
fn choose_minimizer_params(min_identity: f64, total_bases: u64) -> (usize, usize) {
    if min_identity >= 100.0 {
        if total_bases > 200_000_000 {
            (25, 29)
        } else {
            (25, 21)
        }
    } else if min_identity >= 98.0 {
        if total_bases > 200_000_000 {
            (21, 19)
        } else {
            (21, 15)
        }
    } else if min_identity >= 95.0 {
        (17, 13)
    } else {
        (15, 11)
    }
}

#[derive(Debug, Clone, Copy)]
struct Minimizer {
    hash: u64,
    pos: u32,
    is_rc: bool,
}

/// Extracts canonical `(k, w)` minimizers into `out`, skipping k-mers containing non-ACGT bases.
fn extract_minimizers(seq: &[u8], k: usize, w: usize, out: &mut Vec<Minimizer>) {
    out.clear();
    let n = seq.len();
    if n < k {
        return;
    }

    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k - 1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_run = 0usize;

    // Monotonic ring buffer holding `(hash, pos, is_rc)` for the active window of `w` k-mers.
    let mut ring: Vec<(u64, u32, bool)> = Vec::with_capacity(w + 2);
    let mut ring_head = 0usize;
    let mut last_emitted_pos: u32 = u32::MAX;
    let mut kmer_in_run = 0usize;

    for (i, &base) in seq.iter().enumerate() {
        let code = BASE_2BIT[base as usize];
        if code >= 4 {
            valid_run = 0;
            kmer_in_run = 0;
            fwd = 0;
            rc = 0;
            ring.clear();
            ring_head = 0;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_run += 1;

        if valid_run < k {
            continue;
        }

        let pos = (i + 1 - k) as u32;
        let (canon, is_rc) = if fwd <= rc { (fwd, false) } else { (rc, true) };
        let h = mix64(canon);

        // Pop elements worse than `h` from the back of the monotonic deque.
        while ring.len() > ring_head && ring[ring.len() - 1].0 > h {
            ring.pop();
        }
        ring.push((h, pos, is_rc));

        // Expire elements outside the window `[pos - w + 1 ..= pos]`.
        let min_valid_pos = pos.saturating_sub((w - 1) as u32);
        while ring_head < ring.len() && ring[ring_head].1 < min_valid_pos {
            ring_head += 1;
        }
        if ring_head > 64 && ring_head * 2 >= ring.len() {
            ring.drain(0..ring_head);
            ring_head = 0;
        }

        kmer_in_run += 1;
        if kmer_in_run >= w {
            let (mh, mpos, mrc) = ring[ring_head];
            if mpos != last_emitted_pos {
                out.push(Minimizer {
                    hash: mh,
                    pos: mpos,
                    is_rc: mrc,
                });
                last_emitted_pos = mpos;
            }
        }
    }

    // For short contigs (`k <= len < k + w - 1`), emit the single global minimum k-mer.
    if out.is_empty() && ring_head < ring.len() {
        let (mh, mpos, mrc) = ring[ring_head];
        out.push(Minimizer {
            hash: mh,
            pos: mpos,
            is_rc: mrc,
        });
    }
}

const NUM_SHARDS: usize = 256;
const SHARD_SHIFT: u32 = 56;

struct IndexShard {
    keys: Vec<u64>,
    offsets: Vec<u32>,
    postings: Vec<(u32, u32)>, // (active_cid, (pos << 1) | is_rc)
}

impl IndexShard {
    #[inline]
    fn lookup(&self, hash: u64) -> &[(u32, u32)] {
        match self.keys.binary_search(&hash) {
            Ok(idx) => {
                let s = self.offsets[idx] as usize;
                let e = self.offsets[idx + 1] as usize;
                &self.postings[s..e]
            }
            Err(_) => &[],
        }
    }
}

struct MinimizerIndex {
    shards: Vec<IndexShard>,
}

impl MinimizerIndex {
    #[inline]
    fn lookup(&self, hash: u64) -> &[(u32, u32)] {
        let shard = (hash >> SHARD_SHIFT) as usize;
        self.shards[shard].lookup(hash)
    }
}

/// Lock-free 2-bit saturating counter filter used to discard singleton minimizers before indexing.
struct TwoBitFilter {
    words: Vec<AtomicU64>,
    mask: usize,
}

impl TwoBitFilter {
    fn new(total_bases: u64) -> Self {
        let target_slots = ((total_bases / 3).max(1 << 18) as usize)
            .next_power_of_two()
            .min(1 << 28); // Up to 256M 2-bit slots = 64 MB.
        let n_words = target_slots / 32;
        let mut words = Vec::with_capacity(n_words);
        for _ in 0..n_words {
            words.push(AtomicU64::new(0));
        }
        Self {
            words,
            mask: target_slots - 1,
        }
    }

    #[inline]
    fn increment(&self, hash: u64) {
        let slot = (hash as usize) & self.mask;
        let word_idx = slot >> 5;
        let shift = (slot & 31) << 1;
        let atom = &self.words[word_idx];
        let mut cur = atom.load(Ordering::Relaxed);
        loop {
            let val = (cur >> shift) & 3;
            if val >= 2 {
                return;
            }
            let next = (cur & !(3u64 << shift)) | ((val + 1) << shift);
            match atom.compare_exchange_weak(cur, next, Ordering::Relaxed, Ordering::Relaxed) {
                Ok(_) => return,
                Err(v) => cur = v,
            }
        }
    }

    #[inline]
    fn is_repeated(&self, hash: u64) -> bool {
        let slot = (hash as usize) & self.mask;
        let word_idx = slot >> 5;
        let shift = (slot & 31) << 1;
        ((self.words[word_idx].load(Ordering::Relaxed) >> shift) & 3) >= 2
    }
}

fn build_minimizer_index(
    arena: &ContigArena,
    active: &[usize],
    k: usize,
    w: usize,
    max_occ: usize,
    threads: usize,
) -> MinimizerIndex {
    let total_bases: u64 = active.iter().map(|&i| arena.metas[i].seq_len as u64).sum();
    let filter = TwoBitFilter::new(total_bases);
    let n_active = active.len();
    let chunk_size = ((n_active + threads - 1) / threads).max(1);

    // Pass 1: mark minimizers occurring at least twice across the dataset.
    std::thread::scope(|s| {
        for tid in 0..threads {
            let lo = tid * chunk_size;
            if lo >= n_active {
                break;
            }
            let hi = (lo + chunk_size).min(n_active);
            let fref = &filter;
            s.spawn(move || {
                let mut mins = Vec::with_capacity(2048);
                for a_idx in lo..hi {
                    let seq = arena.seq(active[a_idx]);
                    extract_minimizers(seq, k, w, &mut mins);
                    for m in &mins {
                        fref.increment(m.hash);
                    }
                }
            });
        }
    });

    // Pass 2: collect non-singleton minimizers into thread-local shard buffers.
    let mut thread_shards: Vec<Vec<Vec<(u64, u32, u32)>>> = Vec::with_capacity(threads);
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for tid in 0..threads {
            let lo = tid * chunk_size;
            if lo >= n_active {
                break;
            }
            let hi = (lo + chunk_size).min(n_active);
            let fref = &filter;
            handles.push(s.spawn(move || {
                let mut local: Vec<Vec<(u64, u32, u32)>> =
                    (0..NUM_SHARDS).map(|_| Vec::new()).collect();
                let mut mins = Vec::with_capacity(2048);
                for a_idx in lo..hi {
                    let seq = arena.seq(active[a_idx]);
                    extract_minimizers(seq, k, w, &mut mins);
                    let cid = a_idx as u32;
                    for m in &mins {
                        if fref.is_repeated(m.hash) {
                            let sh = (m.hash >> SHARD_SHIFT) as usize;
                            let ps = (m.pos << 1) | (m.is_rc as u32);
                            local[sh].push((m.hash, cid, ps));
                        }
                    }
                }
                local
            }));
        }
        for h in handles {
            thread_shards.push(h.join().expect("minimizer collection thread panicked"));
        }
    });
    drop(filter);

    // Merge shard vectors and compact into CSR format in parallel.
    let mut merged: Vec<Vec<(u64, u32, u32)>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
    for mut t_local in thread_shards {
        for (sh, mut buf) in t_local.drain(..).enumerate() {
            if merged[sh].is_empty() {
                merged[sh] = buf;
            } else {
                merged[sh].append(&mut buf);
            }
        }
    }

    let mut shards: Vec<IndexShard> = (0..NUM_SHARDS)
        .map(|_| IndexShard {
            keys: Vec::new(),
            offsets: Vec::new(),
            postings: Vec::new(),
        })
        .collect();

    let shard_chunk = ((NUM_SHARDS + threads - 1) / threads).max(1);
    std::thread::scope(|s| {
        for (out_slice, in_slice) in shards
            .chunks_mut(shard_chunk)
            .zip(merged.chunks_mut(shard_chunk))
        {
            s.spawn(move || {
                for (out_sh, raw) in out_slice.iter_mut().zip(in_slice.iter_mut()) {
                    if raw.is_empty() {
                        out_sh.offsets.push(0);
                        continue;
                    }
                    // Sort by (hash, cid, pos_strand) so postings are ordered longest-contig-first.
                    raw.sort_unstable();

                    let mut keys = Vec::new();
                    let mut offsets = Vec::new();
                    let mut postings = Vec::new();

                    let mut i = 0usize;
                    while i < raw.len() {
                        let h = raw[i].0;
                        let mut j = i + 1;
                        while j < raw.len() && raw[j].0 == h {
                            j += 1;
                        }
                        let group = &raw[i..j];
                        // Drop keys that only occur within a single contig.
                        if group.len() >= 2 && group[0].1 != group[group.len() - 1].1 {
                            keys.push(h);
                            offsets.push(postings.len() as u32);
                            let keep = group.len().min(max_occ);
                            for &(_, cid, ps) in &group[..keep] {
                                postings.push((cid, ps));
                            }
                        }
                        i = j;
                    }
                    offsets.push(postings.len() as u32);

                    // Release raw shard memory immediately after compacting.
                    raw.clear();
                    raw.shrink_to_fit();

                    out_sh.keys = keys;
                    out_sh.offsets = offsets;
                    out_sh.postings = postings;
                }
            });
        }
    });

    MinimizerIndex { shards }
}

#[derive(Default)]
struct BandedScratch {
    prev: Vec<u32>,
    curr: Vec<u32>,
}

fn query_containments(
    arena: &ContigArena,
    active: &[usize],
    index: &MinimizerIndex,
    k: usize,
    w: usize,
    cfg: &DedupeConfig,
    threads: usize,
) -> Vec<Option<AbsorbInfo>> {
    let n_active = active.len();
    let mut results: Vec<Option<AbsorbInfo>> = vec![None; n_active];
    let next_idx = AtomicU64::new(1); // Contig 0 has no longer predecessor.

    std::thread::scope(|s| {
        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let next_ref = &next_idx;
            workers.push(s.spawn(move || {
                let mut local_hits: Vec<(usize, AbsorbInfo)> = Vec::new();
                let mut mins = Vec::with_capacity(2048);
                let mut raw_hits: Vec<(u32, bool, isize, usize, usize)> = Vec::with_capacity(1024);
                let mut rc_buf = Vec::new();
                let mut dp = BandedScratch::default();
                let mut anchors: Vec<(usize, usize)> = Vec::with_capacity(256);

                loop {
                    let start = next_ref.fetch_add(64, Ordering::Relaxed) as usize;
                    if start >= n_active {
                        break;
                    }
                    let end = (start + 64).min(n_active);
                    for a_q in start..end {
                        let q_global = active[a_q];
                        let q_seq = arena.seq(q_global);
                        if q_seq.len() < k {
                            continue;
                        }
                        if let Some(info) = find_container_for_query(
                            a_q,
                            q_seq,
                            arena,
                            active,
                            index,
                            k,
                            w,
                            cfg,
                            &mut mins,
                            &mut raw_hits,
                            &mut rc_buf,
                            &mut dp,
                            &mut anchors,
                        ) {
                            local_hits.push((a_q, info));
                        }
                    }
                }
                local_hits
            }));
        }

        for w_handle in workers {
            for (a_q, info) in w_handle.join().expect("containment query thread panicked") {
                results[a_q] = Some(info);
            }
        }
    });

    results
}

#[allow(clippy::too_many_arguments)]
fn find_container_for_query(
    a_q: usize,
    q_seq: &[u8],
    arena: &ContigArena,
    active: &[usize],
    index: &MinimizerIndex,
    k: usize,
    w: usize,
    cfg: &DedupeConfig,
    mins: &mut Vec<Minimizer>,
    raw_hits: &mut Vec<(u32, bool, isize, usize, usize)>,
    rc_buf: &mut Vec<u8>,
    dp: &mut BandedScratch,
    anchors: &mut Vec<(usize, usize)>,
) -> Option<AbsorbInfo> {
    let lq = q_seq.len();
    extract_minimizers(q_seq, k, w, mins);
    if mins.is_empty() {
        return None;
    }

    let max_edits_id = ((lq as f64) * (1.0 - cfg.min_identity / 100.0)).floor().max(0.0) as usize;
    let allowed_indels = cfg.max_edits.unwrap_or(0);
    let abs_subs = cfg.max_subs.max(allowed_indels);
    let allowed_subs = abs_subs.max(max_edits_id);
    // Indel/banded alignment is gated strictly on maxedits > 0 (matching BBTools Dedupe.java).
    let allow_indels = allowed_indels > 0 && lq >= cfg.min_overlap;
    let allow_near = (allow_indels || allowed_subs > 0) && lq >= cfg.min_overlap;
    let margin = if allow_indels {
        (allowed_indels + 16) as isize
    } else {
        0isize
    };

    raw_hits.clear();
    let a_q_u32 = a_q as u32;
    let stride = if mins.len() > 1024 {
        (mins.len() / 512).max(1)
    } else {
        1
    };
    let n_probes = (mins.len() + stride - 1) / stride;
    for m in mins.iter().step_by(stride) {
        let postings = index.lookup(m.hash);
        if postings.is_empty() {
            continue;
        }
        let q_pos = m.pos as usize;
        for &(t_cid, t_ps) in postings {
            // Postings are sorted ascending by active contig ID (descending length).
            if t_cid >= a_q_u32 {
                break;
            }
            let t_is_rc = (t_ps & 1) != 0;
            let same_strand = m.is_rc == t_is_rc;
            if !same_strand && !cfg.absorb_rc {
                continue;
            }
            let t_pos = (t_ps >> 1) as usize;
            let lt = arena.metas[active[t_cid as usize]].seq_len;
            let q_oriented_pos = if same_strand { q_pos } else { lq - k - q_pos };
            let offset = t_pos as isize - q_oriented_pos as isize;
            if offset < -margin || offset + (lq as isize) > (lt as isize) + margin {
                continue;
            }
            raw_hits.push((t_cid, same_strand, offset, q_oriented_pos, t_pos));
        }
    }

    if raw_hits.is_empty() {
        return None;
    }

    // Group hits by (target, strand, offset).
    raw_hits.sort_unstable_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    let diag_tol = if allow_indels {
        (allowed_indels as isize + 16).max(32)
    } else {
        0isize
    };
    let base_min_votes = if lq >= 120 && n_probes >= 4 { 2usize } else { 1usize };
    let expected_kmer_survival = (cfg.min_identity / 100.0).powi(k as i32);
    // Require a conservative fraction of expected intact minimizers to reject partial repeat hits.
    let prop_votes = if n_probes >= 12 {
        ((n_probes as f64) * expected_kmer_survival * 0.20).floor() as usize
    } else {
        0
    };
    let min_votes = base_min_votes.max(prop_votes);

    // Collect top candidate clusters `(votes, range_start, range_end, t_cid, same_strand, best_offset)`.
    let mut cands: [(usize, usize, usize, u32, bool, isize); 8] = [(0, 0, 0, 0, true, 0); 8];
    let mut n_cands = 0usize;

    let mut i = 0usize;
    while i < raw_hits.len() {
        let t_cid = raw_hits[i].0;
        let strand = raw_hits[i].1;
        let mut j = i + 1;
        while j < raw_hits.len() && raw_hits[j].0 == t_cid && raw_hits[j].1 == strand {
            j += 1;
        }

        // Sliding window over sorted offsets within `[i..j]` to find densest diagonal band.
        let mut best_count = 0usize;
        let mut best_lo = i;
        let mut best_hi = i;
        let mut lo = i;
        for hi in i..j {
            while raw_hits[hi].2 - raw_hits[lo].2 > diag_tol {
                lo += 1;
            }
            let cnt = hi - lo + 1;
            if cnt > best_count {
                best_count = cnt;
                best_lo = lo;
                best_hi = hi + 1;
            }
        }

        if best_count >= min_votes {
            let median_off = raw_hits[best_lo + (best_hi - best_lo) / 2].2;
            let entry = (best_count, best_lo, best_hi, t_cid, strand, median_off);
            if n_cands < cands.len() {
                cands[n_cands] = entry;
                n_cands += 1;
            } else {
                // Replace minimum-vote candidate if this one has more votes.
                let mut min_pos = 0;
                for c in 1..cands.len() {
                    if cands[c].0 < cands[min_pos].0 {
                        min_pos = c;
                    }
                }
                if best_count > cands[min_pos].0 {
                    cands[min_pos] = entry;
                }
            }
        }

        i = j;
    }

    if n_cands == 0 {
        return None;
    }

    // Sort top candidates descending by vote count.
    cands[..n_cands].sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.3.cmp(&b.3)));

    let mut rc_ready = false;
    for &(_votes, lo, hi, t_cid, same_strand, median_off) in &cands[..n_cands] {
        let t_seq = arena.seq(active[t_cid as usize]);
        let q_oriented: &[u8] = if same_strand {
            q_seq
        } else {
            if !rc_ready {
                revcomp_upper_into(q_seq, rc_buf);
                rc_ready = true;
            }
            rc_buf.as_slice()
        };

        // Fast exact substring check.
        if median_off >= 0 {
            let off = median_off as usize;
            if off + lq <= t_seq.len() && &t_seq[off..off + lq] == q_oriented {
                return Some(AbsorbInfo {
                    parent: t_cid as usize,
                    kind: AbsorbKind::Containment,
                    identity: 100.0,
                    same_strand,
                    start: off,
                    end: off + lq,
                });
            }
        }

        if !allow_near {
            continue;
        }

        // Fast ungapped substitution check.
        if median_off >= 0 {
            let off = median_off as usize;
            if off + lq <= t_seq.len() {
                if let Some(mism) = count_mismatches_bounded(q_oriented, &t_seq[off..off + lq], allowed_subs) {
                    let id = 100.0 * ((lq - mism) as f64) / (lq as f64);
                    if mism <= abs_subs || id >= cfg.min_identity {
                        return Some(AbsorbInfo {
                            parent: t_cid as usize,
                            kind: AbsorbKind::Containment,
                            identity: id as f32,
                            same_strand,
                            start: off,
                            end: off + lq,
                        });
                    }
                }
            }
        }

        // Anchor-guided banded edit-distance verification for alignments with indels (maxedits > 0 only).
        if allow_indels {
            anchors.clear();
            for &(_, _, _, qp, tp) in &raw_hits[lo..hi] {
                if qp + k <= lq && tp + k <= t_seq.len() && &q_oriented[qp..qp + k] == &t_seq[tp..tp + k] {
                    anchors.push((qp, tp));
                }
            }
            if let Some((id, start, end)) =
                verify_anchored_containment(q_oriented, t_seq, k, anchors, allowed_indels, cfg.min_identity, dp)
            {
                return Some(AbsorbInfo {
                    parent: t_cid as usize,
                    kind: AbsorbKind::Containment,
                    identity: id as f32,
                    same_strand,
                    start,
                    end,
                });
            }
        }
    }

    None
}

/// Ungapped substitution containment check using anchor-implied offsets.
fn verify_ungapped_from_anchors(
    q: &[u8],
    t: &[u8],
    anchors: &[(usize, usize)],
    allowed_subs: usize,
    abs_subs: usize,
    min_identity: f64,
) -> Option<(f64, usize, usize)> {
    let lq = q.len();
    let lt = t.len();
    if lq > lt || anchors.is_empty() {
        return None;
    }

    let mut offsets: Vec<usize> = anchors
        .iter()
        .filter_map(|&(qp, tp)| {
            if tp >= qp {
                let off = tp - qp;
                if off + lq <= lt {
                    return Some(off);
                }
            }
            None
        })
        .collect();
    if offsets.is_empty() {
        return None;
    }
    offsets.sort_unstable();

    // Rank distinct offsets by anchor vote count (descending).
    let mut ranked: Vec<(usize, usize)> = Vec::new();
    let mut i = 0usize;
    while i < offsets.len() {
        let off = offsets[i];
        let mut j = i + 1;
        while j < offsets.len() && offsets[j] == off {
            j += 1;
        }
        ranked.push((j - i, off));
        i = j;
    }
    ranked.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    for &(_, off) in ranked.iter().take(4) {
        if let Some(mism) = count_mismatches_bounded(q, &t[off..off + lq], allowed_subs) {
            let id = 100.0 * ((lq - mism) as f64) / (lq as f64);
            if mism <= abs_subs || id >= min_identity {
                return Some((id, off, off + lq));
            }
        }
    }
    None
}

/// Direct pairwise verification used to confirm transitive root containment.
fn verify_against_target(
    q_seq: &[u8],
    t_seq: &[u8],
    k: usize,
    w: usize,
    cfg: &DedupeConfig,
    rc_buf: &mut Vec<u8>,
    dp: &mut BandedScratch,
) -> Option<(f64, bool, usize, usize)> {
    let lq = q_seq.len();
    let allowed_indels = cfg.max_edits.unwrap_or(0);
    let allow_indels = allowed_indels > 0 && lq >= cfg.min_overlap;
    if lq < k || t_seq.len() < lq.saturating_sub(if allow_indels { allowed_indels } else { 0 }) {
        return None;
    }
    let max_edits_id = ((lq as f64) * (1.0 - cfg.min_identity / 100.0)).floor().max(0.0) as usize;
    let abs_subs = cfg.max_subs.max(allowed_indels);
    let allowed_subs = abs_subs.max(max_edits_id);

    let mut t_mins = Vec::new();
    let mut q_mins = Vec::new();
    extract_minimizers(t_seq, k, w, &mut t_mins);
    extract_minimizers(q_seq, k, w, &mut q_mins);

    let mut t_map: HashMap<u64, Vec<(usize, bool)>> = HashMap::with_capacity(t_mins.len());
    for m in t_mins {
        let entry = t_map.entry(m.hash).or_default();
        if entry.len() < 16 {
            entry.push((m.pos as usize, m.is_rc));
        }
    }

    let mut fwd_anchors = Vec::new();
    let mut rev_anchors = Vec::new();
    for m in q_mins {
        if let Some(posts) = t_map.get(&m.hash) {
            for &(tp, t_rc) in posts {
                if m.is_rc == t_rc {
                    fwd_anchors.push((m.pos as usize, tp));
                } else if cfg.absorb_rc {
                    rev_anchors.push((lq - k - m.pos as usize, tp));
                }
            }
        }
    }

    if !fwd_anchors.is_empty() {
        if let Some((id, s, e)) =
            verify_ungapped_from_anchors(q_seq, t_seq, &fwd_anchors, allowed_subs, abs_subs, cfg.min_identity)
        {
            return Some((id, true, s, e));
        }
        if allow_indels {
            if let Some((id, s, e)) =
                verify_anchored_containment(q_seq, t_seq, k, &mut fwd_anchors, allowed_indels, cfg.min_identity, dp)
            {
                return Some((id, true, s, e));
            }
        }
    }
    if cfg.absorb_rc && !rev_anchors.is_empty() {
        revcomp_upper_into(q_seq, rc_buf);
        if let Some((id, s, e)) =
            verify_ungapped_from_anchors(rc_buf, t_seq, &rev_anchors, allowed_subs, abs_subs, cfg.min_identity)
        {
            return Some((id, false, s, e));
        }
        if allow_indels {
            if let Some((id, s, e)) = verify_anchored_containment(
                rc_buf,
                t_seq,
                k,
                &mut rev_anchors,
                allowed_indels,
                cfg.min_identity,
                dp,
            ) {
                return Some((id, false, s, e));
            }
        }
    }
    None
}

#[inline]
fn count_mismatches_bounded(a: &[u8], b: &[u8], limit: usize) -> Option<usize> {
    let mut mism = 0usize;
    for i in 0..a.len() {
        if a[i] != b[i] {
            mism += 1;
            if mism > limit {
                return None;
            }
        }
    }
    Some(mism)
}

/// Verifies full containment of `q` inside `t` using colinear exact k-mer anchors and banded edit distance.
fn verify_anchored_containment(
    q: &[u8],
    t: &[u8],
    k: usize,
    anchors: &mut Vec<(usize, usize)>,
    max_edits: usize,
    min_identity: f64,
    dp: &mut BandedScratch,
) -> Option<(f64, usize, usize)> {
    if anchors.is_empty() {
        return None;
    }
    let lq = q.len();
    let lt = t.len();

    // Sort anchors by query position and build a greedy colinear chain consistent with the median diagonal.
    anchors.sort_unstable();
    anchors.dedup();

    let mut diags: Vec<isize> = anchors.iter().map(|&(qp, tp)| tp as isize - qp as isize).collect();
    diags.sort_unstable();
    let med_diag = diags[diags.len() / 2];
    let tol = max_edits as isize + 16;

    let mut chain: Vec<(usize, usize)> = Vec::with_capacity(anchors.len().min(64));
    for &(qp, tp) in anchors.iter() {
        let d = tp as isize - qp as isize;
        if (d - med_diag).abs() > tol {
            continue;
        }
        if let Some(&(pqp, ptp)) = chain.last() {
            if qp < pqp + k || tp < ptp + k {
                continue;
            }
            let dq = qp - pqp;
            let dt = tp - ptp;
            if dq.abs_diff(dt) > max_edits {
                continue;
            }
        }
        chain.push((qp, tp));
    }

    if chain.is_empty() {
        return None;
    }

    let (first_qp, first_tp) = chain[0];
    let (last_qp, last_tp) = *chain.last().unwrap();
    let q_tail_start = last_qp + k;
    let t_tail_start = last_tp + k;

    // Reject partial-overlap candidates lacking anchors across large terminal spans.
    if lq >= 600 && min_identity >= 95.0 {
        let max_unanchored_flank = (lq / 3).max(500).min(2500);
        let tail_len = lq.saturating_sub(q_tail_start);
        if first_qp > max_unanchored_flank || tail_len > max_unanchored_flank {
            return None;
        }
    }

    let mut total_edits = 0usize;

    // 1. Left flank before first anchor (semi-global on target start).
    let aln_start = if first_qp > 0 {
        let rem = max_edits.saturating_sub(total_edits);
        let t_lo = first_tp.saturating_sub(first_qp + rem);
        let (ed, rel_start) =
            banded_edit_distance_suffix_prog(&q[..first_qp], &t[t_lo..first_tp], rem, dp)?;
        total_edits += ed;
        if total_edits > max_edits {
            return None;
        }
        t_lo + rel_start
    } else {
        first_tp
    };

    // 2. Inter-anchor gaps (global banded edit distance with progressive band widening).
    for pair in chain.windows(2) {
        let (q1, t1) = pair[0];
        let (q2, t2) = pair[1];
        let q_gap = &q[q1 + k..q2];
        let t_gap = &t[t1 + k..t2];
        if q_gap == t_gap {
            continue;
        }
        let rem = max_edits.saturating_sub(total_edits);
        if q_gap.len() == t_gap.len() {
            if let Some(mism) = count_mismatches_bounded(q_gap, t_gap, rem.min(1)) {
                total_edits += mism;
                continue;
            }
        }
        let ed = banded_edit_distance_global_prog(q_gap, t_gap, rem, dp)?;
        total_edits += ed;
        if total_edits > max_edits {
            return None;
        }
    }

    // 3. Right flank after last anchor (semi-global on target end).
    let aln_end = if q_tail_start < lq {
        let q_tail = &q[q_tail_start..];
        let rem = max_edits.saturating_sub(total_edits);
        let t_hi = (t_tail_start + q_tail.len() + rem).min(lt);
        let (ed, rel_end) =
            banded_edit_distance_prefix_prog(q_tail, &t[t_tail_start..t_hi], rem, dp)?;
        total_edits += ed;
        if total_edits > max_edits {
            return None;
        }
        t_tail_start + rel_end
    } else {
        t_tail_start
    };

    let denom = lq.max(aln_end.saturating_sub(aln_start)).max(1);
    let identity = 100.0 * (1.0 - (total_edits as f64) / (denom as f64));
    if total_edits <= max_edits {
        Some((identity, aln_start, aln_end))
    } else {
        None
    }
}

/// Exponentially widens the edit-distance band from `max(diff, 8)` up to `max_k`.
fn banded_edit_distance_global_prog(
    a: &[u8],
    b: &[u8],
    max_k: usize,
    scratch: &mut BandedScratch,
) -> Option<usize> {
    let diff = a.len().abs_diff(b.len());
    if diff > max_k {
        return None;
    }
    let cap = max_k.min(a.len().max(b.len()));
    let mut k = diff.max(8).min(cap);
    loop {
        if let Some(ed) = banded_edit_distance_global(a, b, k, scratch) {
            return Some(ed);
        }
        if k >= cap {
            return None;
        }
        k = (k * 4).min(cap);
    }
}

fn banded_edit_distance_prefix_prog(
    q: &[u8],
    t: &[u8],
    max_k: usize,
    scratch: &mut BandedScratch,
) -> Option<(usize, usize)> {
    let cap = max_k.min(q.len());
    let mut k = 8usize.min(cap);
    loop {
        if let Some(res) = banded_edit_distance_prefix(q, t, k, scratch) {
            return Some(res);
        }
        if k >= cap {
            return None;
        }
        k = (k * 4).min(cap);
    }
}

fn banded_edit_distance_suffix_prog(
    q: &[u8],
    t: &[u8],
    max_k: usize,
    scratch: &mut BandedScratch,
) -> Option<(usize, usize)> {
    let cap = max_k.min(q.len());
    let mut k = 8usize.min(cap);
    loop {
        if let Some(res) = banded_edit_distance_suffix(q, t, k, scratch) {
            return Some(res);
        }
        if k >= cap {
            return None;
        }
        k = (k * 4).min(cap);
    }
}

/// Exact banded global edit distance with early abort above `max_k`.
fn banded_edit_distance_global(
    a: &[u8],
    b: &[u8],
    max_k: usize,
    scratch: &mut BandedScratch,
) -> Option<usize> {
    let m = a.len();
    let n = b.len();
    if m.abs_diff(n) > max_k {
        return None;
    }
    if m == 0 {
        return Some(n);
    }
    if n == 0 {
        return Some(m);
    }

    let eff_k = max_k.min(m.max(n));
    let band_width = 2 * eff_k + 1;
    let inf = (eff_k + 1) as u32;
    scratch.prev.clear();
    scratch.prev.resize(band_width, inf);
    scratch.curr.clear();
    scratch.curr.resize(band_width, inf);

    let offset = eff_k as isize;
    for j in 0..=n.min(eff_k) {
        scratch.prev[eff_k + j] = j as u32;
    }

    for i in 1..=m {
        scratch.curr.fill(inf);
        let j_min = i.saturating_sub(eff_k);
        let j_max = (i + eff_k).min(n);
        let mut row_min = inf;
        let ai = a[i - 1];

        for j in j_min..=j_max {
            let d = (j as isize - i as isize + offset) as usize;
            let mut best = inf;
            if j == 0 {
                best = i as u32;
            } else {
                let sub = scratch.prev[d] + if ai == b[j - 1] { 0 } else { 1 };
                best = best.min(sub);
                if d + 1 < band_width {
                    best = best.min(scratch.prev[d + 1] + 1);
                }
                if d > 0 {
                    best = best.min(scratch.curr[d - 1] + 1);
                }
            }
            scratch.curr[d] = best;
            if best < row_min {
                row_min = best;
            }
        }
        if row_min > eff_k as u32 {
            return None;
        }
        std::mem::swap(&mut scratch.prev, &mut scratch.curr);
    }

    let final_d = (n as isize - m as isize + offset) as usize;
    let ans = scratch.prev[final_d] as usize;
    if ans <= eff_k {
        Some(ans)
    } else {
        None
    }
}

/// Banded semi-global edit distance aligning all of `q` to the best prefix of `t`.
fn banded_edit_distance_prefix(
    q: &[u8],
    t: &[u8],
    max_k: usize,
    scratch: &mut BandedScratch,
) -> Option<(usize, usize)> {
    let m = q.len();
    let n = t.len();
    if m == 0 {
        return Some((0, 0));
    }
    if m > n + max_k {
        return None;
    }

    let eff_k = max_k.min(m);
    let band_width = 2 * eff_k + 1;
    let inf = (eff_k + 1) as u32;
    scratch.prev.clear();
    scratch.prev.resize(band_width, inf);
    scratch.curr.clear();
    scratch.curr.resize(band_width, inf);

    let offset = eff_k as isize;
    for j in 0..=n.min(eff_k) {
        scratch.prev[eff_k + j] = j as u32;
    }

    for i in 1..=m {
        scratch.curr.fill(inf);
        let j_min = i.saturating_sub(eff_k);
        let j_max = (i + eff_k).min(n);
        let mut row_min = inf;
        let qi = q[i - 1];

        for j in j_min..=j_max {
            let d = (j as isize - i as isize + offset) as usize;
            let mut best = inf;
            if j == 0 {
                best = i as u32;
            } else {
                let sub = scratch.prev[d] + if qi == t[j - 1] { 0 } else { 1 };
                best = best.min(sub);
                if d + 1 < band_width {
                    best = best.min(scratch.prev[d + 1] + 1);
                }
                if d > 0 {
                    best = best.min(scratch.curr[d - 1] + 1);
                }
            }
            scratch.curr[d] = best;
            if best < row_min {
                row_min = best;
            }
        }
        if row_min > eff_k as u32 {
            return None;
        }
        std::mem::swap(&mut scratch.prev, &mut scratch.curr);
    }

    let j_min = m.saturating_sub(eff_k);
    let j_max = (m + eff_k).min(n);
    let mut best_ed = inf;
    let mut best_end = 0usize;
    for j in j_min..=j_max {
        let d = (j as isize - m as isize + offset) as usize;
        let v = scratch.prev[d];
        if v < best_ed {
            best_ed = v;
            best_end = j;
        }
    }
    if best_ed <= eff_k as u32 {
        Some((best_ed as usize, best_end))
    } else {
        None
    }
}

/// Banded semi-global edit distance aligning all of `q` to the best suffix of `t`.
fn banded_edit_distance_suffix(
    q: &[u8],
    t: &[u8],
    max_k: usize,
    scratch: &mut BandedScratch,
) -> Option<(usize, usize)> {
    let m = q.len();
    let n = t.len();
    if m == 0 {
        return Some((0, n));
    }
    if m > n + max_k {
        return None;
    }

    let eff_k = max_k.min(m);
    let band_width = 2 * eff_k + 1;
    let inf = (eff_k + 1) as u32;
    scratch.prev.clear();
    scratch.prev.resize(band_width, inf);
    scratch.curr.clear();
    scratch.curr.resize(band_width, inf);

    let offset = eff_k as isize;
    for j in 0..=n.min(eff_k) {
        scratch.prev[eff_k + j] = j as u32;
    }

    for i in 1..=m {
        scratch.curr.fill(inf);
        let j_min = i.saturating_sub(eff_k);
        let j_max = (i + eff_k).min(n);
        let mut row_min = inf;
        let qi = q[m - i];

        for j in j_min..=j_max {
            let d = (j as isize - i as isize + offset) as usize;
            let mut best = inf;
            if j == 0 {
                best = i as u32;
            } else {
                let sub = scratch.prev[d] + if qi == t[n - j] { 0 } else { 1 };
                best = best.min(sub);
                if d + 1 < band_width {
                    best = best.min(scratch.prev[d + 1] + 1);
                }
                if d > 0 {
                    best = best.min(scratch.curr[d - 1] + 1);
                }
            }
            scratch.curr[d] = best;
            if best < row_min {
                row_min = best;
            }
        }
        if row_min > eff_k as u32 {
            return None;
        }
        std::mem::swap(&mut scratch.prev, &mut scratch.curr);
    }

    let j_min = m.saturating_sub(eff_k);
    let j_max = (m + eff_k).min(n);
    let mut best_ed = inf;
    let mut best_rev_end = 0usize;
    for j in j_min..=j_max {
        let d = (j as isize - m as isize + offset) as usize;
        let v = scratch.prev[d];
        if v < best_ed {
            best_ed = v;
            best_rev_end = j;
        }
    }
    if best_ed <= eff_k as u32 {
        Some((best_ed as usize, n - best_rev_end))
    } else {
        None
    }
}
