//! Streaming canonical PCR and optical deduplication keeping highest mean-Q copies.

use std::collections::HashMap;

use crate::fastq::{parse_illumina_coord, OpticalCoord, ReadPair};
use crate::kmer::{mix64, BASE_TO_2BIT};

/// Summary counters returned for each deduplicated batch.
#[derive(Clone, Copy, Debug, Default)]
pub struct DedupBatchStats {
    pub kept: u64,
    pub pcr_dups: u64,
    pub optical_dups: u64,
    pub native_coords_seen: u64,
    pub non_native_headers_seen: u64,
}

#[derive(Clone, Copy)]
struct TableEntry {
    hash: u64,
    best_q_x100: u16,
    has_coord: bool,
    lane_tile: u64,
    x: i32,
    y: i32,
}

/// Canonical 64-bit pair signature hashing `(R1 prefix+suffix, R2 prefix+suffix)`
/// symmetrically across mate order `(R1, R2)` vs `(R2, R1)`.
///
/// Uses up to 31 bp from the 5' prefix and 31 bp from the 3' suffix of each mate,
/// incorporating sequence lengths so unrelated read lengths cannot collide.
pub fn pair_dedup_hash(r1: &[u8], r2: &[u8]) -> u64 {
    let h1 = mate_signature(r1);
    let h2 = mate_signature(r2);
    // Combine in both orders and canonicalize via min to catch strand-swapped duplicates.
    let fwd = mix64(h1 ^ mix64(h2.wrapping_add(0x9e3779b97f4a7c15)));
    let rev = mix64(h2 ^ mix64(h1.wrapping_add(0x9e3779b97f4a7c15)));
    let canon = fwd.min(rev);
    // Reserve u64::MAX as empty-slot sentinel
    if canon == u64::MAX { 0 } else { canon }
}

/// Compute a 64-bit 2-bit-packed signature of a mate's prefix (<=31 bp), suffix (<=31 bp), and length.
#[inline]
fn mate_signature(seq: &[u8]) -> u64 {
    let len = seq.len();
    let pref_len = len.min(31);
    let suff_start = len.saturating_sub(31);

    let mut pref: u64 = 0;
    for &b in &seq[..pref_len] {
        let code = BASE_TO_2BIT[b as usize];
        let v = if code == 0xFF { 0 } else { code as u64 };
        pref = (pref << 2) | v;
    }

    let mut suff: u64 = 0;
    for &b in &seq[suff_start..] {
        let code = BASE_TO_2BIT[b as usize];
        let v = if code == 0xFF { 0 } else { code as u64 };
        suff = (suff << 2) | v;
    }

    mix64(pref) ^ mix64(suff.wrapping_add((len as u64) << 48))
}

#[inline]
fn pair_mean_q_x100(pair: &ReadPair) -> u16 {
    let total_len = pair.r1.qual.len() + pair.r2.qual.len();
    if total_len == 0 {
        return 0;
    }
    let sum: u64 = pair
        .r1
        .qual
        .iter()
        .chain(pair.r2.qual.iter())
        .map(|&q| q.saturating_sub(33) as u64)
        .sum();
    ((sum * 100) / (total_len as u64)).min(u16::MAX as u64) as u16
}

#[inline]
fn is_within_optical_dist(a: OpticalCoord, b: OpticalCoord, dist_sq: i64) -> bool {
    if a.lane_tile != b.lane_tile {
        return false;
    }
    let dx = (a.x as i64) - (b.x as i64);
    let dy = (a.y as i64) - (b.y as i64);
    dx * dx + dy * dy <= dist_sq
}

/// Streaming single-pass deduplicator.
///
/// Within each incoming batch, duplicates are resolved so the copy with the strictly
/// highest mean Phred quality survives. Across batches, seen signatures are tracked in
/// a compact open-addressed hash table (~24 bytes/unique pair) with optional optical
/// coordinate distance classification when native Illumina `>=6`-colon headers are present.
pub struct Deduplicator {
    slots: Vec<TableEntry>,
    mask: usize,
    len: usize,
    optical_dist_sq: i64,
    optical_only: bool,
}

const EMPTY_ENTRY: TableEntry = TableEntry {
    hash: u64::MAX,
    best_q_x100: 0,
    has_coord: false,
    lane_tile: 0,
    x: 0,
    y: 0,
};

impl Deduplicator {
    pub fn new(expected_unique: usize, optical_dist: i32, optical_only: bool) -> Self {
        let cap = (expected_unique.saturating_mul(2).max(1024)).next_power_of_two();
        let d = (optical_dist.max(0)) as i64;
        Self {
            slots: vec![EMPTY_ENTRY; cap],
            mask: cap - 1,
            len: 0,
            optical_dist_sq: d * d,
            optical_only,
        }
    }

    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![EMPTY_ENTRY; new_cap];
        for e in &self.slots {
            if e.hash != u64::MAX {
                let mut idx = (e.hash as usize) & new_mask;
                while new_slots[idx].hash != u64::MAX {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = *e;
            }
        }
        self.slots = new_slots;
        self.mask = new_mask;
    }

    #[inline]
    fn find_slot(&self, hash: u64) -> Option<usize> {
        let mut idx = (hash as usize) & self.mask;
        loop {
            let slot_hash = self.slots[idx].hash;
            if slot_hash == hash {
                return Some(idx);
            }
            if slot_hash == u64::MAX {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn insert_entry(&mut self, entry: TableEntry) {
        if (self.len + 1) * 10 >= self.slots.len() * 7 {
            self.grow();
        }
        let mut idx = (entry.hash as usize) & self.mask;
        loop {
            if self.slots[idx].hash == u64::MAX {
                self.slots[idx] = entry;
                self.len += 1;
                return;
            }
            if self.slots[idx].hash == entry.hash {
                if entry.best_q_x100 > self.slots[idx].best_q_x100 {
                    self.slots[idx] = entry;
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Evaluate a batch of pairs and return per-pair keep flags without consuming the batch.
    pub fn evaluate_batch(&mut self, batch: &[ReadPair]) -> (Vec<bool>, DedupBatchStats) {
        let n = batch.len();
        let mut stats = DedupBatchStats::default();
        if n == 0 {
            return (Vec::new(), stats);
        }

        // Precompute signatures, mean-Q, and optional Illumina coordinates for this batch.
        let mut hashes = Vec::with_capacity(n);
        let mut mean_qs = Vec::with_capacity(n);
        let mut coords = Vec::with_capacity(n);

        for pair in batch {
            hashes.push(pair_dedup_hash(&pair.r1.seq, &pair.r2.seq));
            mean_qs.push(pair_mean_q_x100(pair));
            let coord = parse_illumina_coord(&pair.r1.header);
            if coord.is_some() {
                stats.native_coords_seen += 1;
            } else {
                stats.non_native_headers_seen += 1;
            }
            coords.push(coord);
        }

        // Phase 1: Intra-batch winner selection (strictly highest mean-Q copy per hash).
        // For optical_only mode, retain all copies unless optically close to an already-kept copy.
        let mut keep_flags = vec![false; n];
        if !self.optical_only {
            let mut batch_best: HashMap<u64, usize> = HashMap::with_capacity(n);
            for i in 0..n {
                let h = hashes[i];
                // Check global table from earlier batches first
                if let Some(slot_idx) = self.find_slot(h) {
                    let prev = self.slots[slot_idx];
                    let is_opt = match (coords[i], prev.has_coord) {
                        (Some(c), true) => is_within_optical_dist(
                            c,
                            OpticalCoord {
                                lane_tile: prev.lane_tile,
                                x: prev.x,
                                y: prev.y,
                            },
                            self.optical_dist_sq,
                        ),
                        _ => false,
                    };
                    if is_opt {
                        stats.optical_dups += 1;
                    } else {
                        stats.pcr_dups += 1;
                    }
                    continue;
                }

                match batch_best.get_mut(&h) {
                    None => {
                        batch_best.insert(h, i);
                        keep_flags[i] = true;
                    }
                    Some(prev_idx) => {
                        let p = *prev_idx;
                        let is_opt = match (coords[i], coords[p]) {
                            (Some(c1), Some(c2)) => {
                                is_within_optical_dist(c1, c2, self.optical_dist_sq)
                            }
                            _ => false,
                        };
                        if is_opt {
                            stats.optical_dups += 1;
                        } else {
                            stats.pcr_dups += 1;
                        }
                        // Replace previous intra-batch winner if current copy has higher mean-Q
                        if mean_qs[i] > mean_qs[p] {
                            keep_flags[p] = false;
                            keep_flags[i] = true;
                            *prev_idx = i;
                        }
                    }
                }
            }

            // Record batch winners into global table
            for i in 0..n {
                if keep_flags[i] {
                    let c = coords[i];
                    self.insert_entry(TableEntry {
                        hash: hashes[i],
                        best_q_x100: mean_qs[i],
                        has_coord: c.is_some(),
                        lane_tile: c.map_or(0, |v| v.lane_tile),
                        x: c.map_or(0, |v| v.x),
                        y: c.map_or(0, |v| v.y),
                    });
                    stats.kept += 1;
                }
            }
        } else {
            // Optical-only mode: only drop pairs with identical hash AND same tile within optical_dist
            let mut batch_seen: HashMap<u64, Vec<usize>> = HashMap::with_capacity(n);
            for i in 0..n {
                let h = hashes[i];
                let Some(ci) = coords[i] else {
                    keep_flags[i] = true;
                    stats.kept += 1;
                    continue;
                };
                // Check against earlier batches
                if let Some(slot_idx) = self.find_slot(h) {
                    let prev = self.slots[slot_idx];
                    if prev.has_coord
                        && is_within_optical_dist(
                            ci,
                            OpticalCoord {
                                lane_tile: prev.lane_tile,
                                x: prev.x,
                                y: prev.y,
                            },
                            self.optical_dist_sq,
                        )
                    {
                        stats.optical_dups += 1;
                        continue;
                    }
                }
                // Check against same-batch optical clusters
                let entry_list = batch_seen.entry(h).or_default();
                let mut optical_match: Option<usize> = None;
                for &prev_i in entry_list.iter() {
                    if let Some(cp) = coords[prev_i] {
                        if is_within_optical_dist(ci, cp, self.optical_dist_sq) {
                            optical_match = Some(prev_i);
                            break;
                        }
                    }
                }
                if let Some(p) = optical_match {
                    stats.optical_dups += 1;
                    if mean_qs[i] > mean_qs[p] && keep_flags[p] {
                        keep_flags[p] = false;
                        keep_flags[i] = true;
                        entry_list.push(i);
                    }
                } else {
                    keep_flags[i] = true;
                    entry_list.push(i);
                }
            }

            for i in 0..n {
                if keep_flags[i] {
                    if let Some(c) = coords[i] {
                        self.insert_entry(TableEntry {
                            hash: hashes[i],
                            best_q_x100: mean_qs[i],
                            has_coord: true,
                            lane_tile: c.lane_tile,
                            x: c.x,
                            y: c.y,
                        });
                    }
                    stats.kept += 1;
                }
            }
        }

        (keep_flags, stats)
    }

    /// Deduplicate a batch of pairs in place, retaining only surviving pairs in original order.
    #[allow(dead_code)]
    pub fn filter_batch(&mut self, batch: Vec<ReadPair>) -> (Vec<ReadPair>, DedupBatchStats) {
        let (keep_flags, stats) = self.evaluate_batch(&batch);
        let mut kept = Vec::with_capacity(stats.kept as usize);
        for (pair, keep) in batch.into_iter().zip(keep_flags) {
            if keep {
                kept.push(pair);
            }
        }
        (kept, stats)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq::FastqRecord;

    fn make_pair(h1: &[u8], s1: &[u8], q1: u8, s2: &[u8], q2: u8) -> ReadPair {
        ReadPair {
            r1: FastqRecord {
                header: h1.to_vec(),
                seq: s1.to_vec(),
                qual: vec![q1; s1.len()],
            },
            r2: FastqRecord {
                header: h1.to_vec(),
                seq: s2.to_vec(),
                qual: vec![q2; s2.len()],
            },
        }
    }

    #[test]
    fn test_dedup_keeps_highest_mean_q_and_detects_optical() {
        let s1 = b"ACGTACGTACGTACGTACGTACGTACGTACGTTTTAAACCCGGGACGTACGTACGTACGTACGT";
        let s2 = b"TTGGCCAATTGGCCAATTGGCCAATTGGCCAACGTACGTACGTACGTTGGCCAATTGGCCAATT";

        // Copy 1: low quality (Q20 = '5'), native coord (1000, 1000)
        let p1 = make_pair(b"INST:1:FC1:1:1101:1000:1000 1:N:0:AAAA", s1, b'5', s2, b'5');
        // Copy 2: optical duplicate at (1020, 1015) with higher quality (Q37 = 'F')
        let p2 = make_pair(b"INST:1:FC1:1:1101:1020:1015 1:N:0:AAAA", s1, b'F', s2, b'F');
        // Copy 3: PCR duplicate far away at (5000, 5000) with medium quality (Q30 = '?')
        let p3 = make_pair(b"INST:1:FC1:1:1101:5000:5000 1:N:0:AAAA", s1, b'?', s2, b'?');
        // Copy 4: distinct read
        let p4 = make_pair(
            b"SRR19116071.99 99 length=64",
            b"GGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTT",
            b'F',
            s2,
            b'F',
        );

        let mut dedup = Deduplicator::new(100, 100, false);
        let (kept, stats) = dedup.filter_batch(vec![p1, p2, p3, p4]);
        assert_eq!(kept.len(), 2);
        assert_eq!(stats.optical_dups, 1);
        assert_eq!(stats.pcr_dups, 1);
        assert_eq!(stats.native_coords_seen, 3);
        assert_eq!(stats.non_native_headers_seen, 1);
        // Must have retained p2 (the highest mean-Q copy!)
        assert_eq!(kept[0].r1.header, b"INST:1:FC1:1:1101:1020:1015 1:N:0:AAAA");
        assert_eq!(kept[1].r1.header, b"SRR19116071.99 99 length=64");
    }

    #[test]
    fn test_dedup_canonical_mate_swap_and_sra_safety() {
        let s1 = b"ACGTACGTACGTACGTACGTACGTACGTACGTTTTAAACCCGGGACGTACGTACGTACGTACGT";
        let s2 = b"TTGGCCAATTGGCCAATTGGCCAATTGGCCAACGTACGTACGTACGTTGGCCAATTGGCCAATT";
        let p1 = make_pair(b"ERR15799235.1/1", s1, b'5', s2, b'5');
        let p2 = make_pair(b"ERR15799235.2/1", s2, b'F', s1, b'F'); // swapped R1/R2
        let mut dedup = Deduplicator::new(100, 100, false);
        let (kept, stats) = dedup.filter_batch(vec![p1, p2]);
        assert_eq!(kept.len(), 1);
        assert_eq!(stats.pcr_dups, 1);
        assert_eq!(stats.optical_dups, 0);
        assert_eq!(kept[0].r1.header, b"ERR15799235.2/1");
    }
}
