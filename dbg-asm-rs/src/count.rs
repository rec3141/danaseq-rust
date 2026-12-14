//! Parallel sharded canonical k-mer counter with lock-free blocked Bloom prefilter.

use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};
use std::sync::Mutex;

use crate::fastq::ReadStore;
use crate::kmer::{for_each_canonical_kmer, Kmer};

const N_SHARDS: usize = 64;
const SHARD_SHIFT: u32 = 58; // Top 6 bits select shard 0..63.

const META_OCCUPIED: u32 = 1u32 << 29;
const META_PREV_K: u32 = 1u32 << 30;
const META_VISITED: u32 = 1u32 << 31;
const COUNT_MASK: u32 = (1u32 << 29) - 1;

/// Open-addressing linear-probing hash table shard using SoA layout.
pub struct KmerShard<K: Kmer> {
    keys: Vec<K>,
    meta: Vec<AtomicU32>,
    len: usize,
    mask: usize,
}

impl<K: Kmer> KmerShard<K> {
    pub fn with_capacity(min_cap: usize) -> Self {
        let cap = min_cap.max(64).next_power_of_two();
        let mut meta = Vec::with_capacity(cap);
        for _ in 0..cap {
            meta.push(AtomicU32::new(0));
        }
        Self {
            keys: vec![K::zero(); cap],
            meta,
            len: 0,
            mask: cap - 1,
        }
    }

    #[inline]
    fn maybe_grow(&mut self) {
        if (self.len + 1) * 10 >= self.keys.len() * 7 {
            let new_cap = self.keys.len() * 2;
            self.rehash(new_cap);
        }
    }

    fn rehash(&mut self, new_cap: usize) {
        let cap = new_cap.max(64).next_power_of_two();
        let new_mask = cap - 1;
        let mut new_keys = vec![K::zero(); cap];
        let mut new_meta = Vec::with_capacity(cap);
        for _ in 0..cap {
            new_meta.push(AtomicU32::new(0));
        }
        let mut new_len = 0usize;

        for i in 0..self.keys.len() {
            let m = *self.meta[i].get_mut();
            if m != 0 {
                let key = self.keys[i];
                let mut slot = (key.hash64() as usize) & new_mask;
                while *new_meta[slot].get_mut() != 0 {
                    slot = (slot + 1) & new_mask;
                }
                new_keys[slot] = key;
                *new_meta[slot].get_mut() = m;
                new_len += 1;
            }
        }
        self.keys = new_keys;
        self.meta = new_meta;
        self.len = new_len;
        self.mask = new_mask;
    }

    /// Insert a candidate key with count 0 (or set `META_PREV_K` if carried forward).
    #[inline]
    pub fn insert_candidate(&mut self, key: K, from_prev_k: bool) {
        self.maybe_grow();
        let mut slot = (key.hash64() as usize) & self.mask;
        let flag = META_OCCUPIED | if from_prev_k { META_PREV_K } else { 0 };
        loop {
            let m = self.meta[slot].get_mut();
            if *m == 0 {
                self.keys[slot] = key;
                *m = flag;
                self.len += 1;
                return;
            }
            if self.keys[slot] == key {
                if from_prev_k {
                    *m |= META_PREV_K;
                }
                return;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    /// Insert a key or increment its count directly (single-pass mode).
    #[inline]
    pub fn insert_or_inc(&mut self, key: K, from_prev_k: bool) {
        self.maybe_grow();
        let mut slot = (key.hash64() as usize) & self.mask;
        loop {
            let m = self.meta[slot].get_mut();
            if *m == 0 {
                self.keys[slot] = key;
                *m = META_OCCUPIED | if from_prev_k { META_PREV_K } else { 1 };
                self.len += 1;
                return;
            }
            if self.keys[slot] == key {
                if from_prev_k {
                    *m |= META_PREV_K;
                } else {
                    let c = *m & COUNT_MASK;
                    if c < COUNT_MASK {
                        *m = (*m & !COUNT_MASK) | (c + 1);
                    }
                }
                return;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    /// Lock-free atomic increment for an already-inserted candidate key (Pass 1b).
    #[inline]
    pub fn atomic_inc_if_present(&self, key: K) {
        let mut slot = (key.hash64() as usize) & self.mask;
        loop {
            let m = self.meta[slot].load(Ordering::Relaxed);
            if m == 0 {
                return;
            }
            if self.keys[slot] == key {
                if (m & COUNT_MASK) < COUNT_MASK {
                    self.meta[slot].fetch_add(1, Ordering::Relaxed);
                }
                return;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    /// Retain only solid k-mers (`count >= min_count` or `META_PREV_K`) and rehash compactly.
    pub fn filter_solid(&mut self, min_count: u32) {
        let mut keep = 0usize;
        for i in 0..self.keys.len() {
            let m = self.meta[i].get_mut();
            if *m != 0 {
                let c = *m & COUNT_MASK;
                let from_prev = (*m & META_PREV_K) != 0;
                if c >= min_count || from_prev {
                    // Floor carried-forward k-mers to count 1 when read count is 0.
                    let adj_c = c.max(1);
                    *m = META_OCCUPIED | adj_c;
                    keep += 1;
                } else {
                    *m = 0;
                }
            }
        }
        let target_cap = ((keep * 10) / 6 + 64).next_power_of_two();
        self.rehash(target_cap);
    }

    #[inline]
    pub fn get_count(&self, key: K) -> Option<u32> {
        let mut slot = (key.hash64() as usize) & self.mask;
        loop {
            let m = self.meta[slot].load(Ordering::Relaxed);
            if m == 0 {
                return None;
            }
            if self.keys[slot] == key {
                return Some(m & COUNT_MASK);
            }
            slot = (slot + 1) & self.mask;
        }
    }

    #[inline]
    pub fn contains(&self, key: K) -> bool {
        self.get_count(key).is_some()
    }

    #[inline]
    pub fn is_visited(&self, key: K) -> bool {
        let mut slot = (key.hash64() as usize) & self.mask;
        loop {
            let m = self.meta[slot].load(Ordering::Relaxed);
            if m == 0 {
                return false;
            }
            if self.keys[slot] == key {
                return (m & META_VISITED) != 0;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    /// Mark `key` visited and return its count (or `None` if absent).
    #[inline]
    pub fn mark_visited(&mut self, key: K) -> Option<u32> {
        let mut slot = (key.hash64() as usize) & self.mask;
        loop {
            let m = self.meta[slot].get_mut();
            if *m == 0 {
                return None;
            }
            if self.keys[slot] == key {
                *m |= META_VISITED;
                return Some(*m & COUNT_MASK);
            }
            slot = (slot + 1) & self.mask;
        }
    }

    pub fn len(&self) -> usize {
        self.len
    }

    /// Slot-indexed inspection used during graph compaction.
    #[inline]
    pub fn capacity(&self) -> usize {
        self.keys.len()
    }

    #[inline]
    pub fn slot_unvisited(&mut self, slot: usize) -> Option<(K, u32)> {
        let m = *self.meta[slot].get_mut();
        if m != 0 && (m & META_VISITED) == 0 {
            Some((self.keys[slot], m & COUNT_MASK))
        } else {
            None
        }
    }
}

/// 64-way sharded canonical k-mer table.
pub struct KmerTable<K: Kmer> {
    shards: Vec<KmerShard<K>>,
}

impl<K: Kmer> KmerTable<K> {
    pub fn new(initial_shard_cap: usize) -> Self {
        let mut shards = Vec::with_capacity(N_SHARDS);
        for _ in 0..N_SHARDS {
            shards.push(KmerShard::with_capacity(initial_shard_cap));
        }
        Self { shards }
    }

    #[inline]
    fn shard_idx(key: K) -> usize {
        (key.hash64() >> SHARD_SHIFT) as usize
    }

    #[inline]
    pub fn contains(&self, key: K) -> bool {
        self.shards[Self::shard_idx(key)].contains(key)
    }

    #[inline]
    pub fn get_count(&self, key: K) -> Option<u32> {
        self.shards[Self::shard_idx(key)].get_count(key)
    }

    #[inline]
    pub fn is_visited(&self, key: K) -> bool {
        self.shards[Self::shard_idx(key)].is_visited(key)
    }

    #[inline]
    pub fn mark_visited(&mut self, key: K) -> Option<u32> {
        self.shards[Self::shard_idx(key)].mark_visited(key)
    }

    #[inline]
    pub fn atomic_inc_if_present(&self, key: K) {
        self.shards[Self::shard_idx(key)].atomic_inc_if_present(key);
    }

    pub fn len(&self) -> usize {
        self.shards.iter().map(|s| s.len()).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn num_shards(&self) -> usize {
        self.shards.len()
    }

    pub fn shard_capacity(&self, shard: usize) -> usize {
        self.shards[shard].capacity()
    }

    pub fn slot_unvisited(&mut self, shard: usize, slot: usize) -> Option<(K, u32)> {
        self.shards[shard].slot_unvisited(slot)
    }
}

/// Summary counters returned alongside a solid k-mer table.
#[derive(Debug, Clone, Default)]
pub struct CountStats {
    pub k: usize,
    pub total_kmer_obs: u64,
    pub solid_kmers: usize,
    pub prev_unitigs_carried: usize,
    pub used_bloom_prefilter: bool,
}

/// Count solid canonical k-mers from `reads` plus solid pseudo-reads in `prev_unitigs`.
pub fn count_solid_kmers<K: Kmer>(
    reads: &ReadStore,
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
    threads: usize,
) -> (KmerTable<K>, CountStats) {
    let n_threads = threads.max(1);
    let n_reads = reads.num_reads();
    let total_bp = reads.total_bases();
    let use_bloom = min_count >= 2 && total_bp >= 1_000_000;

    let locked_shards: Vec<Mutex<KmerShard<K>>> = (0..N_SHARDS)
        .map(|_| Mutex::new(KmerShard::with_capacity(256)))
        .collect();

    let total_obs = AtomicU64::new(0);

    if use_bloom {
        // Single-word (64-bit) blocked Bloom filter with 3 bits per k-mer.
        // Each probe is one linearizable AtomicU64::fetch_or, eliminating races across threads.
        let n_words = (total_bp / 16).clamp(1 << 16, 1 << 24).next_power_of_two();
        let word_mask = n_words - 1;
        let bloom: Vec<AtomicU64> = (0..n_words).map(|_| AtomicU64::new(0)).collect();

        // Pass 1a: collect all k-mers observed at least twice (plus ~0.3% Bloom FPs).
        std::thread::scope(|s| {
            let chunk = (n_reads + n_threads - 1) / n_threads;
            for t in 0..n_threads {
                let start = t * chunk;
                let end = (start + chunk).min(n_reads);
                if start >= end {
                    continue;
                }
                let bloom_ref = &bloom;
                let shards_ref = &locked_shards;
                let obs_ref = &total_obs;
                s.spawn(move || {
                    let mut bufs: Vec<Vec<K>> =
                        (0..N_SHARDS).map(|_| Vec::with_capacity(512)).collect();
                    let mut local_obs = 0u64;
                    for r_idx in start..end {
                        let seq = reads.read_seq(r_idx);
                        for_each_canonical_kmer::<K, _>(seq, k, |km| {
                            local_obs += 1;
                            let h = km.hash64();
                            let w_idx = ((h >> 18) as usize) & word_mask;
                            let m64 = (1u64 << (h & 63))
                                | (1u64 << ((h >> 6) & 63))
                                | (1u64 << ((h >> 12) & 63));
                            let prev = bloom_ref[w_idx].fetch_or(m64, Ordering::Relaxed);
                            if (prev & m64) == m64 {
                                let sh = (h >> SHARD_SHIFT) as usize;
                                bufs[sh].push(km);
                                if bufs[sh].len() >= 1024 {
                                    let mut guard = shards_ref[sh].lock().unwrap();
                                    for &cand in &bufs[sh] {
                                        guard.insert_candidate(cand, false);
                                    }
                                    bufs[sh].clear();
                                }
                            }
                        });
                    }
                    for sh in 0..N_SHARDS {
                        if !bufs[sh].is_empty() {
                            let mut guard = shards_ref[sh].lock().unwrap();
                            for &cand in &bufs[sh] {
                                guard.insert_candidate(cand, false);
                            }
                        }
                    }
                    obs_ref.fetch_add(local_obs, Ordering::Relaxed);
                });
            }
        });
        drop(bloom);

        // Carry forward previous-k simplified unitigs as solid k-mers.
        insert_prev_unitigs(&locked_shards, prev_unitigs, k, true);

        let mut shards: Vec<KmerShard<K>> = locked_shards
            .into_iter()
            .map(|m| m.into_inner().unwrap())
            .collect();
        let table = KmerTable { shards };

        // Pass 1b: lock-free exact recount of all candidate k-mers.
        std::thread::scope(|s| {
            let chunk = (n_reads + n_threads - 1) / n_threads;
            for t in 0..n_threads {
                let start = t * chunk;
                let end = (start + chunk).min(n_reads);
                if start >= end {
                    continue;
                }
                let table_ref = &table;
                s.spawn(move || {
                    for r_idx in start..end {
                        let seq = reads.read_seq(r_idx);
                        for_each_canonical_kmer::<K, _>(seq, k, |km| {
                            table_ref.atomic_inc_if_present(km);
                        });
                    }
                });
            }
        });

        shards = table.shards;
        // Filter solid k-mers per shard in parallel.
        filter_shards_parallel(&mut shards, min_count, n_threads);
        let solid_table = KmerTable { shards };
        let stats = CountStats {
            k,
            total_kmer_obs: total_obs.load(Ordering::Relaxed),
            solid_kmers: solid_table.len(),
            prev_unitigs_carried: prev_unitigs.iter().filter(|u| u.len() >= k).count(),
            used_bloom_prefilter: true,
        };
        (solid_table, stats)
    } else {
        // Direct single-pass counting for small inputs or min_count <= 1.
        std::thread::scope(|s| {
            let chunk = (n_reads + n_threads - 1) / n_threads;
            for t in 0..n_threads {
                let start = t * chunk;
                let end = (start + chunk).min(n_reads);
                if start >= end {
                    continue;
                }
                let shards_ref = &locked_shards;
                let obs_ref = &total_obs;
                s.spawn(move || {
                    let mut bufs: Vec<Vec<K>> =
                        (0..N_SHARDS).map(|_| Vec::with_capacity(512)).collect();
                    let mut local_obs = 0u64;
                    for r_idx in start..end {
                        let seq = reads.read_seq(r_idx);
                        for_each_canonical_kmer::<K, _>(seq, k, |km| {
                            local_obs += 1;
                            let sh = (km.hash64() >> SHARD_SHIFT) as usize;
                            bufs[sh].push(km);
                            if bufs[sh].len() >= 1024 {
                                let mut guard = shards_ref[sh].lock().unwrap();
                                for &x in &bufs[sh] {
                                    guard.insert_or_inc(x, false);
                                }
                                bufs[sh].clear();
                            }
                        });
                    }
                    for sh in 0..N_SHARDS {
                        if !bufs[sh].is_empty() {
                            let mut guard = shards_ref[sh].lock().unwrap();
                            for &x in &bufs[sh] {
                                guard.insert_or_inc(x, false);
                            }
                        }
                    }
                    obs_ref.fetch_add(local_obs, Ordering::Relaxed);
                });
            }
        });

        insert_prev_unitigs(&locked_shards, prev_unitigs, k, false);

        let mut shards: Vec<KmerShard<K>> = locked_shards
            .into_iter()
            .map(|m| m.into_inner().unwrap())
            .collect();
        filter_shards_parallel(&mut shards, min_count, n_threads);
        let solid_table = KmerTable { shards };
        let stats = CountStats {
            k,
            total_kmer_obs: total_obs.load(Ordering::Relaxed),
            solid_kmers: solid_table.len(),
            prev_unitigs_carried: prev_unitigs.iter().filter(|u| u.len() >= k).count(),
            used_bloom_prefilter: false,
        };
        (solid_table, stats)
    }
}

fn insert_prev_unitigs<K: Kmer>(
    locked_shards: &[Mutex<KmerShard<K>>],
    prev_unitigs: &[Vec<u8>],
    k: usize,
    candidate_mode: bool,
) {
    if prev_unitigs.is_empty() {
        return;
    }
    let mut bufs: Vec<Vec<K>> = (0..N_SHARDS).map(|_| Vec::with_capacity(256)).collect();
    for utg in prev_unitigs {
        if utg.len() < k {
            continue;
        }
        for_each_canonical_kmer::<K, _>(utg, k, |km| {
            let sh = (km.hash64() >> SHARD_SHIFT) as usize;
            bufs[sh].push(km);
            if bufs[sh].len() >= 1024 {
                let mut guard = locked_shards[sh].lock().unwrap();
                for &x in &bufs[sh] {
                    if candidate_mode {
                        guard.insert_candidate(x, true);
                    } else {
                        guard.insert_or_inc(x, true);
                    }
                }
                bufs[sh].clear();
            }
        });
    }
    for sh in 0..N_SHARDS {
        if !bufs[sh].is_empty() {
            let mut guard = locked_shards[sh].lock().unwrap();
            for &x in &bufs[sh] {
                if candidate_mode {
                    guard.insert_candidate(x, true);
                } else {
                    guard.insert_or_inc(x, true);
                }
            }
        }
    }
}

fn filter_shards_parallel<K: Kmer>(shards: &mut [KmerShard<K>], min_count: u32, threads: usize) {
    if threads <= 1 {
        for sh in shards.iter_mut() {
            sh.filter_solid(min_count);
        }
        return;
    }
    let chunk = (shards.len() + threads - 1) / threads;
    std::thread::scope(|s| {
        for slice in shards.chunks_mut(chunk) {
            s.spawn(move || {
                for sh in slice.iter_mut() {
                    sh.filter_solid(min_count);
                }
            });
        }
    });
}
