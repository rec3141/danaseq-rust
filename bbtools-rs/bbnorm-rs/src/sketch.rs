use std::sync::atomic::{AtomicU16, Ordering};

use crate::kmer::{mix64, KmerWord};

// 32 u16 counters = 64 bytes (one CPU cache line).
const BLOCK_SLOTS: usize = 32;
const BLOCK_MASK: usize = BLOCK_SLOTS - 1;

/// Fixed-memory 4-way cache-line-blocked Count-Min Sketch with lock-free 16-bit
/// saturating counters and conservative update.
///
/// Each k-mer maps to 2 counters in cache-line block A (first half) and 2 counters
/// in cache-line block B (second half), halving DRAM cache-line misses while keeping
/// independent two-block collision resistance.
pub struct CountMinSketch {
    table: Vec<AtomicU16>,
    blocks_per_half: usize,
    half_slots: usize,
}

#[inline(always)]
fn reduce_range(hash: u64, n: usize) -> usize {
    (((hash as u128) * (n as u128)) >> 64) as usize
}

#[inline(always)]
fn four_offsets(h0: u64, blocks_per_half: usize, half_slots: usize) -> [usize; 4] {
    let h1 = mix64(h0 ^ 0xA076_1D64_78BD_642F);

    let blk_a = reduce_range(h0, blocks_per_half) * BLOCK_SLOTS;
    let s0 = (h0 as usize) & BLOCK_MASK;
    let mut s1 = ((h0 >> 8) as usize) & BLOCK_MASK;
    if s1 == s0 {
        s1 = (s0 + 1) & BLOCK_MASK;
    }

    let blk_b = half_slots + reduce_range(h1, blocks_per_half) * BLOCK_SLOTS;
    let s2 = (h1 as usize) & BLOCK_MASK;
    let mut s3 = ((h1 >> 8) as usize) & BLOCK_MASK;
    if s3 == s2 {
        s3 = (s2 + 1) & BLOCK_MASK;
    }

    [blk_a + s0, blk_a + s1, blk_b + s2, blk_b + s3]
}

impl CountMinSketch {
    pub fn with_mem_mb(mem_mb: usize) -> Self {
        let total_bytes = mem_mb.max(1) * 1024 * 1024;
        let bytes_per_block = BLOCK_SLOTS * std::mem::size_of::<AtomicU16>();
        let blocks_per_half = (total_bytes / (2 * bytes_per_block)).max(64);
        let half_slots = blocks_per_half * BLOCK_SLOTS;
        let total_slots = half_slots * 2;
        let mut table = Vec::with_capacity(total_slots);
        table.resize_with(total_slots, || AtomicU16::new(0));
        Self {
            table,
            blocks_per_half,
            half_slots,
        }
    }

    #[cfg(test)]
    pub fn memory_bytes(&self) -> usize {
        self.table.len() * std::mem::size_of::<AtomicU16>()
    }

    #[cfg(test)]
    pub fn row_len(&self) -> usize {
        self.half_slots / 2
    }

    #[inline]
    pub fn insert<K: KmerWord>(&self, canonical_kmer: K) {
        self.insert_hash(canonical_kmer.hash64());
    }

    #[inline]
    pub fn query<K: KmerWord>(&self, canonical_kmer: K) -> u16 {
        self.query_hash(canonical_kmer.hash64())
    }

    #[inline]
    pub fn insert_hash(&self, h0: u64) {
        let offsets = four_offsets(h0, self.blocks_per_half, self.half_slots);

        let c0 = self.table[offsets[0]].load(Ordering::Relaxed);
        let c1 = self.table[offsets[1]].load(Ordering::Relaxed);
        let c2 = self.table[offsets[2]].load(Ordering::Relaxed);
        let c3 = self.table[offsets[3]].load(Ordering::Relaxed);

        let min_val = c0.min(c1).min(c2).min(c3);
        if min_val == u16::MAX {
            return;
        }

        let vals = [c0, c1, c2, c3];
        // Conservative update: increment only counters currently at the 4-way minimum.
        for r in 0..4 {
            if vals[r] == min_val {
                let cell = &self.table[offsets[r]];
                let mut cur = min_val;
                while cur < u16::MAX {
                    match cell.compare_exchange_weak(
                        cur,
                        cur + 1,
                        Ordering::Relaxed,
                        Ordering::Relaxed,
                    ) {
                        Ok(_) => break,
                        Err(actual) => {
                            if actual > min_val.saturating_add(1) {
                                break;
                            }
                            cur = actual;
                        }
                    }
                }
            }
        }
    }

    #[inline]
    pub fn query_hash(&self, h0: u64) -> u16 {
        let offsets = four_offsets(h0, self.blocks_per_half, self.half_slots);
        let c0 = self.table[offsets[0]].load(Ordering::Relaxed);
        let c1 = self.table[offsets[1]].load(Ordering::Relaxed);
        let c2 = self.table[offsets[2]].load(Ordering::Relaxed);
        let c3 = self.table[offsets[3]].load(Ordering::Relaxed);
        c0.min(c1).min(c2).min(c3)
    }
}
