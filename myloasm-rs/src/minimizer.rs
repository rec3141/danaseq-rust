//! Canonical homopolymer-compressed (HPC) minimizer extraction and flat CSR inverted index.

use std::collections::VecDeque;
use std::thread;

use crate::io::{base_to_2bit, ReadRecord};

/// Reversible SplitMix64 mixer providing uniform minimizer ordering across k-mers.
#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// A single minimizer extracted from a read.
#[derive(Clone, Copy, Debug)]
pub struct Minimizer {
    pub hash: u64,
    /// Midpoint position of the HPC k-mer in raw read coordinates.
    pub pos: u32,
    /// `0` if forward k-mer is canonical, `1` if reverse-complement k-mer is canonical.
    pub strand: u8,
}

/// Extracts canonical HPC `(k, w)` minimizers from a DNA sequence.
///
/// Consecutive identical bases are compressed to a single HPC base while preserving each
/// k-mer's midpoint coordinate in the original raw read so forward and reverse-complement
/// anchor positions remain symmetric within +/-1 bp.
pub fn extract_hpc_minimizers(seq: &[u8], k: usize, w: usize) -> Vec<Minimizer> {
    if seq.len() < k || k == 0 || k > 31 || w == 0 {
        return Vec::new();
    }

    // Build homopolymer-compressed sequence with raw run start and end positions.
    let mut hpc_bases: Vec<u8> = Vec::with_capacity(seq.len() * 3 / 4);
    let mut hpc_starts: Vec<u32> = Vec::with_capacity(seq.len() * 3 / 4);
    let mut hpc_ends: Vec<u32> = Vec::with_capacity(seq.len() * 3 / 4);

    let mut i = 0usize;
    while i < seq.len() {
        let code = base_to_2bit(seq[i]);
        let start = i;
        i += 1;
        while i < seq.len() && base_to_2bit(seq[i]) == code {
            i += 1;
        }
        hpc_bases.push(code);
        hpc_starts.push(start as u32);
        hpc_ends.push((i - 1) as u32);
    }

    if hpc_bases.len() < k {
        return Vec::new();
    }

    let mask: u64 = (1u64 << (2 * k)) - 1;
    let rev_shift = 2 * (k - 1);

    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;

    // Monotonic deque storing (kmer_idx, hash, raw_mid_pos, strand).
    let mut deque: VecDeque<(usize, u64, u32, u8)> = VecDeque::with_capacity(w + 1);
    let mut out: Vec<Minimizer> = Vec::with_capacity(hpc_bases.len() / ((w + 1) / 2).max(1) + 4);
    let mut last_emitted_idx: usize = usize::MAX;
    let mut kmer_idx: usize = 0;

    for idx in 0..hpc_bases.len() {
        let b = hpc_bases[idx];
        if b >= 4 {
            valid_run = 0;
            fwd = 0;
            rev = 0;
            deque.clear();
            continue;
        }
        fwd = ((fwd << 2) | (b as u64)) & mask;
        rev = (rev >> 2) | (((3 - b) as u64) << rev_shift);
        valid_run += 1;

        if valid_run < k {
            continue;
        }

        let (canon, strand) = if fwd <= rev { (fwd, 0u8) } else { (rev, 1u8) };
        let h = hash64(canon);
        let raw_start = hpc_starts[idx + 1 - k];
        let raw_end = hpc_ends[idx];
        let raw_mid = (raw_start + raw_end) / 2;

        while let Some(&(_, back_h, _, _)) = deque.back() {
            if back_h > h {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((kmer_idx, h, raw_mid, strand));

        if let Some(&(front_idx, _, _, _)) = deque.front() {
            if kmer_idx >= w && front_idx <= kmer_idx - w {
                deque.pop_front();
            }
        }

        if valid_run >= k + w - 1 {
            if let Some(&(min_idx, min_h, min_pos, min_strand)) = deque.front() {
                if min_idx != last_emitted_idx {
                    out.push(Minimizer {
                        hash: min_h,
                        pos: min_pos,
                        strand: min_strand,
                    });
                    last_emitted_idx = min_idx;
                }
            }
        }
        kmer_idx += 1;
    }

    // Handle short sequences where valid_run >= k but < k + w - 1.
    if out.is_empty() {
        if let Some(&(_, min_h, min_pos, min_strand)) = deque.front() {
            out.push(Minimizer {
                hash: min_h,
                pos: min_pos,
                strand: min_strand,
            });
        }
    }

    out
}

/// Compact posting entry inside the flat inverted index.
#[derive(Clone, Copy, Debug)]
pub struct Posting {
    pub read_id: u32,
    /// Packed `(pos << 1) | strand`.
    pub pos_strand: u32,
}

impl Posting {
    #[inline(always)]
    pub fn pos(self) -> u32 {
        self.pos_strand >> 1
    }

    #[inline(always)]
    pub fn strand(self) -> u8 {
        (self.pos_strand & 1) as u8
    }
}

/// Flat CSR inverted index of non-repetitive canonical HPC minimizers.
pub struct MinimizerIndex {
    pub k: usize,
    pub w: usize,
    /// Per-read minimizer lists retained for fast query lookup.
    pub read_mins: Vec<Vec<Minimizer>>,
    /// Open-addressing hash table mapping `hash -> (offset, len)` into `postings`.
    table_keys: Vec<u64>,
    table_vals: Vec<(u32, u32)>,
    table_mask: usize,
    /// Contiguous postings array sorted by `(read_id, pos)` within each minimizer slice.
    pub postings: Vec<Posting>,
    /// Number of distinct minimizers before repeat filtering.
    pub total_distinct: usize,
    /// Occurrence threshold above which repetitive minimizers are dropped.
    pub max_occ_cutoff: usize,
    /// Number of repetitive minimizers dropped by the top-fraction filter.
    pub dropped_repetitive: usize,
}

impl MinimizerIndex {
    /// Builds the parallel HPC minimizer index and drops the top `drop_top_frac` (e.g. `0.0002`)
    /// most frequent minimizers.
    pub fn build(
        reads: &[ReadRecord],
        k: usize,
        w: usize,
        drop_top_frac: f64,
        threads: usize,
    ) -> Self {
        let n_reads = reads.len();
        let n_threads = threads.max(1).min(n_reads.max(1));

        // Step 1: extract minimizers per read in parallel.
        let mut read_mins: Vec<Vec<Minimizer>> = vec![Vec::new(); n_reads];
        if n_reads > 0 {
            let chunk_size = (n_reads + n_threads - 1) / n_threads;
            thread::scope(|s| {
                let mut rem = read_mins.as_mut_slice();
                let mut start_idx = 0usize;
                while !rem.is_empty() {
                    let take = chunk_size.min(rem.len());
                    let (chunk, rest) = rem.split_at_mut(take);
                    let read_slice = &reads[start_idx..start_idx + take];
                    s.spawn(move || {
                        for (slot, rec) in chunk.iter_mut().zip(read_slice.iter()) {
                            *slot = extract_hpc_minimizers(&rec.seq, k, w);
                        }
                    });
                    rem = rest;
                    start_idx += take;
                }
            });
        }

        // Step 2: flatten into (hash, read_id, pos_strand) and bucket-sort by top 12 bits.
        let total_entries: usize = read_mins.iter().map(|v| v.len()).sum();
        const N_BUCKETS: usize = 1024;
        const BUCKET_SHIFT: u32 = 64 - 10;
        let mut buckets: Vec<Vec<(u64, u32, u32)>> = (0..N_BUCKETS)
            .map(|_| Vec::with_capacity(total_entries / N_BUCKETS + 16))
            .collect();

        for (rid, mins) in read_mins.iter().enumerate() {
            let rid32 = rid as u32;
            for m in mins {
                let b = (m.hash >> BUCKET_SHIFT) as usize;
                buckets[b].push((m.hash, rid32, (m.pos << 1) | (m.strand as u32)));
            }
        }

        // Sort each bucket in parallel by (hash, read_id, pos_strand).
        let bucket_chunk = (N_BUCKETS + n_threads - 1) / n_threads;
        thread::scope(|s| {
            let mut rem = buckets.as_mut_slice();
            while !rem.is_empty() {
                let take = bucket_chunk.min(rem.len());
                let (chunk, rest) = rem.split_at_mut(take);
                s.spawn(move || {
                    for b in chunk.iter_mut() {
                        b.sort_unstable_by_key(|&(h, rid, ps)| (h, rid, ps));
                    }
                });
                rem = rest;
            }
        });

        // Step 3: count distinct minimizer frequencies to determine top `drop_top_frac` cutoff.
        let mut freqs: Vec<u32> = Vec::with_capacity(total_entries / 4 + 16);
        for b in &buckets {
            let mut i = 0;
            while i < b.len() {
                let h = b[i].0;
                let mut j = i + 1;
                while j < b.len() && b[j].0 == h {
                    j += 1;
                }
                freqs.push((j - i) as u32);
                i = j;
            }
        }

        let total_distinct = freqs.len();
        let max_occ_cutoff = if total_distinct == 0 || drop_top_frac <= 0.0 {
            usize::MAX
        } else {
            freqs.sort_unstable();
            let drop_n = ((total_distinct as f64) * drop_top_frac).floor() as usize;
            if drop_n == 0 {
                // On small genomes, drop only extreme high-copy repeat outliers (> 10x median).
                let med = freqs[total_distinct / 2].max(2) as usize;
                (med * 10).max(200)
            } else {
                let idx = total_distinct.saturating_sub(drop_n + 1);
                (freqs[idx] as usize).max(2)
            }
        };

        // Step 4: populate contiguous postings array and open-addressing hash table.
        // Keep only minimizers with 2 <= occ <= max_occ_cutoff (singletons cannot overlap).
        let mut kept_distinct = 0usize;
        let mut dropped_repetitive = 0usize;
        let mut kept_postings = 0usize;
        for &f in &freqs {
            let fu = f as usize;
            if fu > max_occ_cutoff {
                dropped_repetitive += 1;
            } else if fu >= 2 {
                kept_distinct += 1;
                kept_postings += fu;
            }
        }

        let cap = (kept_distinct * 2 + 16).next_power_of_two();
        let table_mask = cap - 1;
        let mut table_keys = vec![0u64; cap];
        let mut table_vals = vec![(0u32, 0u32); cap];
        let mut postings = Vec::with_capacity(kept_postings);

        for b in &buckets {
            let mut i = 0;
            while i < b.len() {
                let h = b[i].0;
                let mut j = i + 1;
                while j < b.len() && b[j].0 == h {
                    j += 1;
                }
                let count = j - i;
                if count >= 2 && count <= max_occ_cutoff {
                    let offset = postings.len() as u32;
                    for &(_, rid, ps) in &b[i..j] {
                        postings.push(Posting {
                            read_id: rid,
                            pos_strand: ps,
                        });
                    }
                    // Reserve key 0 as empty sentinel by mapping 0 -> 1 in table lookup.
                    let key = if h == 0 { 1 } else { h };
                    let mut slot = (key as usize) & table_mask;
                    while table_keys[slot] != 0 {
                        slot = (slot + 1) & table_mask;
                    }
                    table_keys[slot] = key;
                    table_vals[slot] = (offset, count as u32);
                }
                i = j;
            }
        }

        Self {
            k,
            w,
            read_mins,
            table_keys,
            table_vals,
            table_mask,
            postings,
            total_distinct,
            max_occ_cutoff,
            dropped_repetitive,
        }
    }

    /// Looks up the postings slice for a canonical minimizer hash.
    #[inline]
    pub fn lookup(&self, hash: u64) -> &[Posting] {
        let key = if hash == 0 { 1 } else { hash };
        let mut slot = (key as usize) & self.table_mask;
        loop {
            let k = self.table_keys[slot];
            if k == 0 {
                return &[];
            }
            if k == key {
                let (off, len) = self.table_vals[slot];
                let off = off as usize;
                let len = len as usize;
                return &self.postings[off..off + len];
            }
            slot = (slot + 1) & self.table_mask;
        }
    }
}
