use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasher, Hasher};
use std::io::{self, Write};
use std::thread;

use crate::cli::Config;
use crate::correct::build_sketch;
use crate::io::{OutputWriter, ReadStream, ReadUnit};
use crate::kmer::{for_each_canonical_kmer, KmerWord, BITS_TO_BASE};

const BATCH_UNITS: usize = 4096;

/// Fast non-cryptographic hasher leveraging KmerWord's pre-mixed 64-bit hash.
#[derive(Default, Clone, Copy)]
pub struct KmerBuildHasher;

pub struct KmerHasher(u64);

impl Hasher for KmerHasher {
    #[inline(always)]
    fn finish(&self) -> u64 {
        self.0
    }

    #[inline(always)]
    fn write(&mut self, bytes: &[u8]) {
        let mut h = self.0;
        for &b in bytes {
            h = h.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (b as u64);
        }
        self.0 = h;
    }

    #[inline(always)]
    fn write_u64(&mut self, i: u64) {
        self.0 = i.wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ (i >> 31);
    }

    #[inline(always)]
    fn write_u128(&mut self, i: u128) {
        let lo = i as u64;
        let hi = (i >> 64) as u64;
        let h = lo ^ hi.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h.wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ (h >> 31);
    }
}

impl BuildHasher for KmerBuildHasher {
    type Hasher = KmerHasher;

    #[inline(always)]
    fn build_hasher(&self) -> Self::Hasher {
        KmerHasher(0)
    }
}

type KmerMap<K> = HashMap<K, u32, KmerBuildHasher>;
type KmerSet<K> = HashSet<K, KmerBuildHasher>;

#[derive(Debug, Default, Clone, Copy)]
pub struct AssembleStats {
    pub reads_in: u64,
    pub solid_kmers_initial: usize,
    pub solid_kmers_final: usize,
    pub tips_clipped: usize,
    pub bubbles_popped: usize,
    pub contigs_out: usize,
    pub total_bp: usize,
    pub n50: usize,
    pub max_contig: usize,
}

struct Unitig<K: KmerWord> {
    head: K,
    tail: K,
    kmers: Vec<K>,
    seq: Vec<u8>,
    mean_cov: f64,
    is_cycle: bool,
}

#[inline]
fn right_neighbors<K: KmerWord>(
    u: K,
    k: usize,
    mask: K,
    graph: &KmerMap<K>,
) -> ([K; 4], usize) {
    let mut out = [K::ZERO; 4];
    let mut n = 0usize;
    for b in 0..4u8 {
        let v = u.push_right(b, mask);
        if graph.contains_key(&v.to_canonical(k)) {
            out[n] = v;
            n += 1;
        }
    }
    (out, n)
}

#[inline]
fn left_neighbors<K: KmerWord>(u: K, k: usize, graph: &KmerMap<K>) -> ([K; 4], usize) {
    let mut out = [K::ZERO; 4];
    let mut n = 0usize;
    for b in 0..4u8 {
        let v = u.push_left(b, k);
        if graph.contains_key(&v.to_canonical(k)) {
            out[n] = v;
            n += 1;
        }
    }
    (out, n)
}

#[inline]
fn unique_right_linear<K: KmerWord>(
    u: K,
    k: usize,
    mask: K,
    graph: &KmerMap<K>,
) -> Option<K> {
    let (rn, rn_len) = right_neighbors(u, k, mask, graph);
    if rn_len != 1 {
        return None;
    }
    let v = rn[0];
    if v.to_canonical(k) == u.to_canonical(k) {
        return None;
    }
    let (_, ln_len) = left_neighbors(v, k, graph);
    if ln_len == 1 {
        Some(v)
    } else {
        None
    }
}

#[inline]
fn unique_left_linear<K: KmerWord>(
    u: K,
    k: usize,
    mask: K,
    graph: &KmerMap<K>,
) -> Option<K> {
    let (ln, ln_len) = left_neighbors(u, k, graph);
    if ln_len != 1 {
        return None;
    }
    let p = ln[0];
    if p.to_canonical(k) == u.to_canonical(k) {
        return None;
    }
    let (_, rn_len) = right_neighbors(p, k, mask, graph);
    if rn_len == 1 {
        Some(p)
    } else {
        None
    }
}

fn compact_unitigs<K: KmerWord>(graph: &KmerMap<K>, k: usize) -> Vec<Unitig<K>> {
    let mask = K::mask(k);
    let mut visited: KmerSet<K> =
        HashSet::with_capacity_and_hasher(graph.len(), KmerBuildHasher);
    let mut unitigs = Vec::new();

    for &seed in graph.keys() {
        if visited.contains(&seed) {
            continue;
        }

        // Walk leftward to find unitig start (or detect a pure cycle).
        let mut start = seed;
        let mut is_cycle = false;
        let mut steps = 0usize;
        let max_steps = graph.len();
        while let Some(prev) = unique_left_linear(start, k, mask, graph) {
            let prev_can = prev.to_canonical(k);
            if prev_can == seed {
                is_cycle = true;
                break;
            }
            if visited.contains(&prev_can) || steps > max_steps {
                break;
            }
            start = prev;
            steps += 1;
        }

        // Walk rightward collecting all k-mers in this maximal non-branching path.
        let mut kmers = Vec::new();
        let mut cov_sum = 0u64;
        let mut cur = start;
        loop {
            let cur_can = cur.to_canonical(k);
            if !visited.insert(cur_can) {
                break;
            }
            kmers.push(cur);
            cov_sum += graph.get(&cur_can).copied().unwrap_or(0) as u64;
            match unique_right_linear(cur, k, mask, graph) {
                Some(next) => cur = next,
                None => break,
            }
        }

        if kmers.is_empty() {
            continue;
        }

        let head = kmers[0];
        let tail = *kmers.last().unwrap();
        let mut seq = Vec::with_capacity(k + kmers.len() - 1);
        head.append_dna(k, &mut seq);
        for &km in &kmers[1..] {
            seq.push(BITS_TO_BASE[km.last_base() as usize]);
        }

        // For an isolated closed cycle, trim the redundant (k-1)-bp wrap overlap so
        // reconstructed contig length matches the exact circular genome length.
        if is_cycle && kmers.len() > k {
            let (rn, rn_len) = right_neighbors(tail, k, mask, graph);
            if rn_len == 1 && rn[0] == head {
                seq.truncate(kmers.len());
            } else {
                is_cycle = false;
            }
        } else {
            is_cycle = false;
        }

        let mean_cov = (cov_sum as f64) / (kmers.len() as f64);
        unitigs.push(Unitig {
            head,
            tail,
            kmers,
            seq,
            mean_cov,
            is_cycle,
        });
    }

    unitigs
}

fn clip_tips<K: KmerWord>(graph: &mut KmerMap<K>, k: usize, tip_len: usize) -> usize {
    let mask = K::mask(k);
    let unitigs = compact_unitigs(graph, k);

    // Map canonical head/tail k-mers to unitig index for O(1) junction lookup.
    let mut head_to_idx: HashMap<K, usize, KmerBuildHasher> =
        HashMap::with_capacity_and_hasher(unitigs.len() * 2, KmerBuildHasher);
    for (idx, u) in unitigs.iter().enumerate() {
        head_to_idx.insert(u.head, idx);
        head_to_idx.insert(u.tail.revcomp(k), idx);
    }

    let mut to_remove = vec![false; unitigs.len()];
    for (idx, u) in unitigs.iter().enumerate() {
        if u.is_cycle || u.seq.len() > tip_len {
            continue;
        }
        let (_, rn_len) = right_neighbors(u.tail, k, mask, graph);
        let (ln, ln_len) = left_neighbors(u.head, k, graph);

        // Right dead-end tip: 0 outgoing edges, 1 incoming junction with a better alternative
        if rn_len == 0 && ln_len == 1 {
            let junc = ln[0];
            let (alts, alt_len) = right_neighbors(junc, k, mask, graph);
            if alt_len >= 2 {
                let has_better = alts[..alt_len].iter().any(|&a| {
                    if a == u.head {
                        return false;
                    }
                    if let Some(&alt_idx) = head_to_idx.get(&a) {
                        let alt = &unitigs[alt_idx];
                        alt.seq.len() > u.seq.len() || alt.mean_cov > u.mean_cov * 1.5
                    } else {
                        true
                    }
                });
                if has_better {
                    to_remove[idx] = true;
                    continue;
                }
            }
        }

        // Left dead-end tip: 0 incoming edges, 1 outgoing junction with a better alternative
        let (rn, rn_len) = right_neighbors(u.tail, k, mask, graph);
        if ln_len == 0 && rn_len == 1 {
            let junc = rn[0];
            let (alts, alt_len) = left_neighbors(junc, k, graph);
            if alt_len >= 2 {
                let has_better = alts[..alt_len].iter().any(|&a| {
                    if a == u.tail {
                        return false;
                    }
                    if let Some(&alt_idx) = head_to_idx.get(&a.revcomp(k)) {
                        let alt = &unitigs[alt_idx];
                        alt.seq.len() > u.seq.len() || alt.mean_cov > u.mean_cov * 1.5
                    } else {
                        true
                    }
                });
                if has_better {
                    to_remove[idx] = true;
                }
            }
        }
    }

    let mut clipped = 0usize;
    for (idx, &rm) in to_remove.iter().enumerate() {
        if rm {
            clipped += 1;
            for &km in &unitigs[idx].kmers {
                graph.remove(&km.to_canonical(k));
            }
        }
    }
    clipped
}

fn pop_bubbles<K: KmerWord>(
    graph: &mut KmerMap<K>,
    k: usize,
    max_bubble_len: usize,
) -> usize {
    let mask = K::mask(k);
    let unitigs = compact_unitigs(graph, k);

    // Map directed unitig head k-mer -> (unitig_idx, reversed) for O(1) unitig-graph traversal.
    let mut head_map: HashMap<K, (usize, bool), KmerBuildHasher> =
        HashMap::with_capacity_and_hasher(unitigs.len() * 2, KmerBuildHasher);
    for (idx, u) in unitigs.iter().enumerate() {
        head_map.insert(u.head, (idx, false));
        head_map.insert(u.tail.revcomp(k), (idx, true));
    }

    // Sort candidate short branches by coverage ascending so low-coverage error branches
    // are popped before considering higher-coverage paths.
    let mut candidates: Vec<usize> = (0..unitigs.len())
        .filter(|&i| !unitigs[i].is_cycle && unitigs[i].seq.len() <= max_bubble_len)
        .collect();
    candidates.sort_by(|&a, &b| {
        unitigs[a]
            .mean_cov
            .total_cmp(&unitigs[b].mean_cov)
            .then_with(|| unitigs[a].seq.len().cmp(&unitigs[b].seq.len()))
            .then_with(|| unitigs[a].seq.cmp(&unitigs[b].seq))
    });

    let mut removed = vec![false; unitigs.len()];
    let mut popped = 0usize;
    let max_alt_kmers = max_bubble_len + k;

    for idx in candidates {
        if removed[idx] {
            continue;
        }
        let u = &unitigs[idx];
        let (ln, ln_len) = left_neighbors(u.head, k, graph);
        let (rn, rn_len) = right_neighbors(u.tail, k, mask, graph);
        if ln_len != 1 || rn_len != 1 {
            continue;
        }
        let pred = ln[0];
        let succ = rn[0];
        if pred.to_canonical(k) == succ.to_canonical(k) {
            continue;
        }

        // Bounded DFS/BFS over unitigs from `pred` to `succ` avoiding `idx` and any already-removed
        // unitigs, looking for a higher-coverage alternative path (handles both simple and compound bubbles).
        let (starts, start_len) = right_neighbors(pred, k, mask, graph);
        if start_len < 2 {
            continue;
        }

        let mut stack: Vec<(K, usize, usize, f64)> = Vec::new(); // (next_kmer, dist_kmers, hops, min_cov)
        for &s in &starts[..start_len] {
            if s == u.head {
                continue;
            }
            stack.push((s, 0, 0, f64::INFINITY));
        }

        let mut found_better_alt = false;
        let mut best_tie_beat = false;

        while let Some((cur_head, dist_kmers, hops, path_min_cov)) = stack.pop() {
            if cur_head == succ {
                if path_min_cov > u.mean_cov {
                    found_better_alt = true;
                    break;
                } else if (path_min_cov - u.mean_cov).abs() < 1e-9 && dist_kmers >= u.kmers.len() {
                    best_tie_beat = true;
                }
                continue;
            }
            if hops >= 6 || dist_kmers > max_alt_kmers {
                continue;
            }
            let Some(&(next_idx, rev)) = head_map.get(&cur_head) else {
                continue;
            };
            if next_idx == idx || removed[next_idx] {
                continue;
            }
            let nu = &unitigs[next_idx];
            let new_min_cov = path_min_cov.min(nu.mean_cov);
            if new_min_cov < u.mean_cov {
                continue;
            }
            let new_dist = dist_kmers + nu.kmers.len();
            if new_dist > max_alt_kmers {
                continue;
            }
            let tail_dir = if rev { nu.head.revcomp(k) } else { nu.tail };
            let (nexts, next_len) = right_neighbors(tail_dir, k, mask, graph);
            for &nk in &nexts[..next_len] {
                stack.push((nk, new_dist, hops + 1, new_min_cov));
            }
        }

        if found_better_alt || best_tie_beat {
            removed[idx] = true;
            popped += 1;
            for &km in &u.kmers {
                graph.remove(&km.to_canonical(k));
            }
        }
    }

    popped
}

fn build_exact_solid_graph<K: KmerWord>(cfg: &Config) -> io::Result<(KmerMap<K>, u64)> {
    let prefilter_sketch = if cfg.prefilter && cfg.min_solid >= 2 {
        let (sk, _, _) = build_sketch::<K>(cfg)?;
        Some(sk)
    } else {
        None
    };

    let mut stream = ReadStream::open(&cfg.in1, &cfg.in2, cfg.interleaved)?;
    let mut graph: KmerMap<K> = HashMap::with_hasher(KmerBuildHasher);
    let mut reads_in = 0u64;

    let k = cfg.k;
    let min_qual = cfg.min_qual;
    let min_solid_u16 = cfg.min_solid.min(u16::MAX as u32) as u16;
    let sketch_ref = prefilter_sketch.as_ref();

    loop {
        let batch = stream.read_batch(BATCH_UNITS)?;
        if batch.is_empty() {
            break;
        }
        let chunk_size = (batch.len() + cfg.threads - 1) / cfg.threads;

        let (batch_reads, locals) = thread::scope(|s| {
            let mut handles = Vec::with_capacity(cfg.threads);
            for chunk in batch.chunks(chunk_size.max(1)) {
                handles.push(s.spawn(move || {
                    let mut local: KmerMap<K> = HashMap::with_hasher(KmerBuildHasher);
                    let mut r = 0u64;
                    let mut insert_seq = |seq: &[u8], qual: &[u8]| {
                        for_each_canonical_kmer::<K, _>(seq, qual, k, min_qual, |_, ck| {
                            if let Some(sk) = sketch_ref {
                                if sk.query(ck) < min_solid_u16 {
                                    return;
                                }
                            }
                            let c = local.entry(ck).or_insert(0);
                            *c = c.saturating_add(1);
                        });
                    };
                    for unit in chunk {
                        match unit {
                            ReadUnit::Single(rec) => {
                                r += 1;
                                insert_seq(&rec.seq, &rec.qual);
                            }
                            ReadUnit::Pair(r1, r2) => {
                                r += 2;
                                insert_seq(&r1.seq, &r1.qual);
                                insert_seq(&r2.seq, &r2.qual);
                            }
                        }
                    }
                    (r, local)
                }));
            }
            let mut br = 0u64;
            let mut maps = Vec::with_capacity(handles.len());
            for h in handles {
                let (r, m) = h.join().expect("assemble worker panicked");
                br += r;
                maps.push(m);
            }
            (br, maps)
        });

        reads_in += batch_reads;
        for local in locals {
            for (km, cnt) in local {
                let e = graph.entry(km).or_insert(0);
                *e = e.saturating_add(cnt);
            }
        }
    }

    if cfg.min_solid > 1 {
        let min_s = cfg.min_solid;
        graph.retain(|_, &mut cnt| cnt >= min_s);
    }

    Ok((graph, reads_in))
}

fn compute_n50(lengths: &[usize]) -> usize {
    let total: usize = lengths.iter().sum();
    if total == 0 {
        return 0;
    }
    let half = (total + 1) / 2;
    let mut acc = 0usize;
    for &l in lengths {
        acc += l;
        if acc >= half {
            return l;
        }
    }
    0
}

pub fn run_assemble<K: KmerWord>(cfg: &Config) -> io::Result<AssembleStats> {
    let (mut graph, reads_in) = build_exact_solid_graph::<K>(cfg)?;
    let solid_initial = graph.len();

    let tip_len = cfg.tip_len.unwrap_or_else(|| (2 * cfg.k).max(150));
    let max_bubble_len = cfg.max_bubble_len.unwrap_or(2 * cfg.k + 60);

    let mut total_tips = 0usize;
    let mut total_bubbles = 0usize;

    for _round in 0..4 {
        let tips = clip_tips(&mut graph, cfg.k, tip_len);
        let bubbles = pop_bubbles(&mut graph, cfg.k, max_bubble_len);
        total_tips += tips;
        total_bubbles += bubbles;
        if tips == 0 && bubbles == 0 {
            break;
        }
    }

    let solid_final = graph.len();
    let mut contigs: Vec<(Vec<u8>, f64)> = compact_unitigs(&graph, cfg.k)
        .into_iter()
        .filter(|u| u.seq.len() >= cfg.min_contig)
        .map(|u| (u.seq, u.mean_cov))
        .collect();

    contigs.sort_by(|a, b| Reverse(a.0.len()).cmp(&Reverse(b.0.len())).then_with(|| a.0.cmp(&b.0)));

    let out_path = cfg.out1.as_deref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "Output path (out=) is required for assemble mode",
        )
    })?;
    let mut out = OutputWriter::create(out_path, cfg.overwrite, cfg.compress_level)?;

    let mut lengths = Vec::with_capacity(contigs.len());
    for (idx, (seq, cov)) in contigs.iter().enumerate() {
        lengths.push(seq.len());
        writeln!(out, ">contig_{} len={} cov={:.2}", idx + 1, seq.len(), cov)?;
        for line in seq.chunks(80) {
            out.write_all(line)?;
            out.write_all(b"\n")?;
        }
    }
    out.finish()?;

    let total_bp: usize = lengths.iter().sum();
    let n50 = compute_n50(&lengths);
    let max_contig = lengths.first().copied().unwrap_or(0);

    Ok(AssembleStats {
        reads_in,
        solid_kmers_initial: solid_initial,
        solid_kmers_final: solid_final,
        tips_clipped: total_tips,
        bubbles_popped: total_bubbles,
        contigs_out: contigs.len(),
        total_bp,
        n50,
        max_contig,
    })
}
