//! Multi-threaded canonical `(k, w)` minimizer index backed by 2-bit packed contigs.

use crate::seq::{base_to_2bit, Contig, PackedSeq};
use std::collections::VecDeque;

const BUCKET_BITS: u32 = 18;
const NUM_BUCKETS: usize = 1 << BUCKET_BITS;
const SHARD_BITS: u32 = 8;
const NUM_SHARDS: usize = 1 << SHARD_BITS;

/// Invertible 64-bit Thomas Wang / SplitMix-style hash with strong avalanche.
#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x = (!x).wrapping_add(x << 21);
    x ^= x >> 24;
    x = x.wrapping_add(x << 3).wrapping_add(x << 8);
    x ^= x >> 14;
    x = x.wrapping_add(x << 2).wrapping_add(x << 4);
    x ^= x >> 28;
    x = x.wrapping_add(x << 31);
    x
}

/// Packs `(contig_id, pos, strand)` into a single `u64`.
/// Supports up to 2^28 contigs and 2^35 bp per contig.
#[inline(always)]
pub fn pack_loc(contig_id: u32, pos: u32, strand: bool) -> u64 {
    ((contig_id as u64) << 36) | ((pos as u64) << 1) | (strand as u64)
}

/// Unpacks `(contig_id, pos, strand)` from a packed `u64` location.
#[inline(always)]
pub fn unpack_loc(loc: u64) -> (u32, u32, bool) {
    let contig_id = (loc >> 36) as u32;
    let pos = ((loc >> 1) & ((1u64 << 35) - 1)) as u32;
    let strand = (loc & 1) != 0;
    (contig_id, pos, strand)
}

/// A canonical minimizer hit extracted from a sequence.
#[derive(Clone, Copy, Debug)]
pub struct Minimizer {
    pub hash: u64,
    pub pos: u32,
    pub strand: bool,
}

/// Extracts canonical `(k, w)` minimizers from an ASCII DNA sequence using a monotonic deque.
pub fn extract_minimizers_ascii(seq: &[u8], k: usize, w: usize, out: &mut Vec<Minimizer>) {
    out.clear();
    if k == 0 || k > 31 || w == 0 || seq.len() < k {
        return;
    }
    let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k - 1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_bases: usize = 0;
    let mut valid_kmers: usize = 0;
    let mut deque: VecDeque<(u64, u32, bool)> = VecDeque::with_capacity(w + 2);
    let mut last_emitted_pos: u32 = u32::MAX;

    for (i, &b) in seq.iter().enumerate() {
        let code = base_to_2bit(b);
        if code >= 4 {
            fwd = 0;
            rc = 0;
            valid_bases = 0;
            valid_kmers = 0;
            deque.clear();
            last_emitted_pos = u32::MAX;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_bases += 1;

        if valid_bases < k {
            continue;
        }
        let start_pos = (i + 1 - k) as u32;
        valid_kmers += 1;

        // Skip palindromic k-mers (only possible when k is even) to avoid strand ambiguity.
        if fwd == rc {
            continue;
        }
        let (canon, strand) = if fwd < rc { (fwd, false) } else { (rc, true) };
        let h = hash64(canon);

        // Evict entries that fell outside the window [start_pos + 1 - w ..= start_pos].
        while let Some(&(_, fpos, _)) = deque.front() {
            if fpos + (w as u32) <= start_pos {
                deque.pop_front();
            } else {
                break;
            }
        }
        // Maintain non-decreasing hash order in the deque.
        while let Some(&(bh, _, _)) = deque.back() {
            if bh > h {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((h, start_pos, strand));

        if valid_kmers >= w {
            if let Some(&(fh, fpos, fstrand)) = deque.front() {
                if fpos != last_emitted_pos {
                    out.push(Minimizer {
                        hash: fh,
                        pos: fpos,
                        strand: fstrand,
                    });
                    last_emitted_pos = fpos;
                } else if deque.len() > 1 {
                    // Emit any newly arrived tie equal to the window minimum for RC symmetry.
                    if let Some(&(bh, bpos, bstrand)) = deque.back() {
                        if bh == fh && bpos == start_pos && bpos != last_emitted_pos {
                            out.push(Minimizer {
                                hash: bh,
                                pos: bpos,
                                strand: bstrand,
                            });
                        }
                    }
                }
            }
        }
    }

    // Handle short sequences with k <= len < k + w - 1 by emitting the best valid k-mer.
    if out.is_empty() {
        if let Some(&(fh, fpos, fstrand)) = deque.front() {
            out.push(Minimizer {
                hash: fh,
                pos: fpos,
                strand: fstrand,
            });
        }
    }
}

/// Extracts canonical `(k, w)` minimizers directly from a 2-bit packed contig.
pub fn extract_minimizers_packed(seq: &PackedSeq, k: usize, w: usize, out: &mut Vec<Minimizer>) {
    out.clear();
    if k == 0 || k > 31 || w == 0 || seq.len < k {
        return;
    }
    let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k - 1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_bases: usize = 0;
    let mut valid_kmers: usize = 0;
    let mut deque: VecDeque<(u64, u32, bool)> = VecDeque::with_capacity(w + 2);
    let mut last_emitted_pos: u32 = u32::MAX;

    for i in 0..seq.len {
        let code = seq.get_code(i);
        if code >= 4 {
            fwd = 0;
            rc = 0;
            valid_bases = 0;
            valid_kmers = 0;
            deque.clear();
            last_emitted_pos = u32::MAX;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_bases += 1;

        if valid_bases < k {
            continue;
        }
        let start_pos = (i + 1 - k) as u32;
        valid_kmers += 1;

        if fwd == rc {
            continue;
        }
        let (canon, strand) = if fwd < rc { (fwd, false) } else { (rc, true) };
        let h = hash64(canon);

        while let Some(&(_, fpos, _)) = deque.front() {
            if fpos + (w as u32) <= start_pos {
                deque.pop_front();
            } else {
                break;
            }
        }
        while let Some(&(bh, _, _)) = deque.back() {
            if bh > h {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((h, start_pos, strand));

        if valid_kmers >= w {
            if let Some(&(fh, fpos, fstrand)) = deque.front() {
                if fpos != last_emitted_pos {
                    out.push(Minimizer {
                        hash: fh,
                        pos: fpos,
                        strand: fstrand,
                    });
                    last_emitted_pos = fpos;
                } else if deque.len() > 1 {
                    if let Some(&(bh, bpos, bstrand)) = deque.back() {
                        if bh == fh && bpos == start_pos && bpos != last_emitted_pos {
                            out.push(Minimizer {
                                hash: bh,
                                pos: bpos,
                                strand: bstrand,
                            });
                        }
                    }
                }
            }
        }
    }

    if out.is_empty() {
        if let Some(&(fh, fpos, fstrand)) = deque.front() {
            out.push(Minimizer {
                hash: fh,
                pos: fpos,
                strand: fstrand,
            });
        }
    }
}

/// Compact radix-bucketed CSR canonical minimizer index over an assembly.
pub struct MinimizerIndex {
    pub k: usize,
    pub w: usize,
    pub max_occ: usize,
    pub contigs: Vec<Contig>,
    pub total_bp: u64,
    bucket_starts: Vec<u32>,
    keys: Vec<u64>,
    offsets: Vec<u32>,
    locs: Vec<u64>,
}

impl MinimizerIndex {
    /// Builds a minimizer index in parallel across `threads` worker threads.
    pub fn build(contigs: Vec<Contig>, k: usize, w: usize, max_occ: usize, threads: usize) -> Self {
        let total_bp: u64 = contigs.iter().map(|c| c.seq.len as u64).sum();
        let n_threads = threads.max(1).min(contigs.len().max(1));

        if contigs.is_empty() {
            return Self {
                k,
                w,
                max_occ,
                contigs,
                total_bp: 0,
                bucket_starts: vec![0u32; NUM_BUCKETS + 1],
                keys: Vec::new(),
                offsets: vec![0u32],
                locs: Vec::new(),
            };
        }

        // Phase 1: extract minimizers in parallel into NUM_SHARDS hash-partitioned vectors per worker.
        let mut worker_shards: Vec<Vec<Vec<(u64, u64)>>> = (0..n_threads)
            .map(|_| (0..NUM_SHARDS).map(|_| Vec::new()).collect())
            .collect();

        let contigs_ref = &contigs;
        std::thread::scope(|s| {
            let chunk_size = (contigs_ref.len() + n_threads - 1) / n_threads;
            for (tid, shards) in worker_shards.iter_mut().enumerate() {
                let start = tid * chunk_size;
                let end = (start + chunk_size).min(contigs_ref.len());
                s.spawn(move || {
                    let mut mins = Vec::with_capacity(4096);
                    for cid in start..end {
                        extract_minimizers_packed(&contigs_ref[cid].seq, k, w, &mut mins);
                        for m in &mins {
                            // Re-hash minimizer order key so shards and radix buckets are uniformly balanced.
                            let bkey = hash64(m.hash ^ 0x517cc1b727220a95);
                            let shard = (bkey >> (64 - SHARD_BITS)) as usize;
                            shards[shard].push((bkey, pack_loc(cid as u32, m.pos, m.strand)));
                        }
                    }
                });
            }
        });

        // Transpose worker_shards into per-shard merged vectors so each shard sorts independently.
        let mut merged_shards: Vec<Vec<(u64, u64)>> = (0..NUM_SHARDS)
            .map(|sh| {
                let cap: usize = worker_shards.iter().map(|ws| ws[sh].len()).sum();
                let mut v = Vec::with_capacity(cap);
                for ws in &mut worker_shards {
                    v.append(&mut ws[sh]);
                }
                v
            })
            .collect();
        drop(worker_shards);

        // Phase 2: sort and compact each shard in parallel.
        struct CompactShard {
            keys: Vec<u64>,
            counts: Vec<u32>,
            locs: Vec<u64>,
        }

        let mut compact_shards: Vec<Option<CompactShard>> = (0..NUM_SHARDS).map(|_| None).collect();
        let shard_chunk = (NUM_SHARDS + n_threads - 1) / n_threads;

        std::thread::scope(|s| {
            let merged_chunks = merged_shards.chunks_mut(shard_chunk);
            let out_chunks = compact_shards.chunks_mut(shard_chunk);
            for (m_chunk, o_chunk) in merged_chunks.zip(out_chunks) {
                s.spawn(move || {
                    for (entries, out_slot) in m_chunk.iter_mut().zip(o_chunk.iter_mut()) {
                        entries.sort_unstable_by_key(|&(h, loc)| (h, loc));
                        let mut keys = Vec::new();
                        let mut counts = Vec::new();
                        let mut locs = Vec::new();

                        let mut i = 0;
                        while i < entries.len() {
                            let key = entries[i].0;
                            let mut j = i + 1;
                            while j < entries.len() && entries[j].0 == key {
                                j += 1;
                            }
                            let cnt = j - i;
                            if cnt <= max_occ {
                                keys.push(key);
                                counts.push(cnt as u32);
                                for &(_, loc) in &entries[i..j] {
                                    locs.push(loc);
                                }
                            }
                            i = j;
                        }
                        entries.clear();
                        entries.shrink_to_fit();
                        *out_slot = Some(CompactShard { keys, counts, locs });
                    }
                });
            }
        });
        drop(merged_shards);

        // Phase 3: concatenate shards in shard order (already globally sorted by top SHARD_BITS)
        // and build the BUCKET_BITS lookup table.
        let total_keys: usize = compact_shards
            .iter()
            .map(|cs| cs.as_ref().unwrap().keys.len())
            .sum();
        let total_locs: usize = compact_shards
            .iter()
            .map(|cs| cs.as_ref().unwrap().locs.len())
            .sum();

        let mut keys = Vec::with_capacity(total_keys);
        let mut offsets = Vec::with_capacity(total_keys + 1);
        let mut locs = Vec::with_capacity(total_locs);
        let mut bucket_counts = vec![0u32; NUM_BUCKETS];

        let mut cur_off: u32 = 0;
        offsets.push(0);
        for cs_opt in compact_shards {
            let cs = cs_opt.unwrap();
            for (&key, &cnt) in cs.keys.iter().zip(cs.counts.iter()) {
                let b = (key >> (64 - BUCKET_BITS)) as usize;
                bucket_counts[b] += 1;
                keys.push(key);
                cur_off += cnt;
                offsets.push(cur_off);
            }
            locs.extend_from_slice(&cs.locs);
        }

        let mut bucket_starts = vec![0u32; NUM_BUCKETS + 1];
        let mut acc: u32 = 0;
        for b in 0..NUM_BUCKETS {
            bucket_starts[b] = acc;
            acc += bucket_counts[b];
        }
        bucket_starts[NUM_BUCKETS] = acc;

        Self {
            k,
            w,
            max_occ,
            contigs,
            total_bp,
            bucket_starts,
            keys,
            offsets,
            locs,
        }
    }

    /// Looks up all packed locations for canonical minimizer hash `key`.
    #[inline]
    pub fn lookup(&self, key: u64) -> &[u64] {
        let bkey = hash64(key ^ 0x517cc1b727220a95);
        let b = (bkey >> (64 - BUCKET_BITS)) as usize;
        let lo = self.bucket_starts[b] as usize;
        let hi = self.bucket_starts[b + 1] as usize;
        if lo == hi {
            return &[];
        }
        match self.keys[lo..hi].binary_search(&bkey) {
            Ok(rel) => {
                let idx = lo + rel;
                let s = self.offsets[idx] as usize;
                let e = self.offsets[idx + 1] as usize;
                &self.locs[s..e]
            }
            Err(_) => &[],
        }
    }

    /// Number of unique indexed minimizers.
    pub fn num_unique_keys(&self) -> usize {
        self.keys.len()
    }

    /// Total number of indexed minimizer occurrences.
    pub fn num_occurrences(&self) -> usize {
        self.locs.len()
    }
}
