//! Streaming canonical PCR and optical deduplication keeping highest mean-Q copies.

use std::collections::HashMap;

use crate::fastq::{parse_illumina_coord, OpticalCoord, ReadPair};
use crate::kmer::mix64;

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
    hash: u128,
    best_q_x100: u16,
    has_coord: bool,
    lane_tile: u64,
    x: i32,
    y: i32,
}

/// Canonical 128-bit pair signature hashing the full `(R1, R2)` sequences
/// symmetrically across mate order `(R1, R2)` vs `(R2, R1)`.
///
/// Hashes every base of both mates case-insensitively while preserving `N`
/// distinctly from `A`/`C`/`G`/`T` and incorporating mate lengths.
pub fn pair_dedup_hash(r1: &[u8], r2: &[u8]) -> u128 {
    let s1 = mate_signature(r1);
    let s2 = mate_signature(r2);
    // Combine in both orders and canonicalize via min to catch strand-swapped duplicates.
    let fwd_lo = mix64((s1 as u64) ^ mix64((s2 as u64).wrapping_add(0x9e37_79b9_7f4a_7c15)));
    let fwd_hi = mix64(
        ((s1 >> 64) as u64) ^ mix64(((s2 >> 64) as u64).wrapping_add(0xbf58_476d_1ce4_e5b9)),
    );
    let rev_lo = mix64((s2 as u64) ^ mix64((s1 as u64).wrapping_add(0x9e37_79b9_7f4a_7c15)));
    let rev_hi = mix64(
        ((s2 >> 64) as u64) ^ mix64(((s1 >> 64) as u64).wrapping_add(0xbf58_476d_1ce4_e5b9)),
    );
    let fwd = ((fwd_hi as u128) << 64) | (fwd_lo as u128);
    let rev = ((rev_hi as u128) << 64) | (rev_lo as u128);
    let canon = fwd.min(rev);
    // Reserve u128::MAX as empty-slot sentinel.
    if canon == u128::MAX { 0 } else { canon }
}

/// Compute a 128-bit case-insensitive hash over the entire mate sequence,
/// preserving `N` and non-ACGT bytes distinctly from `A`/`C`/`G`/`T`.
#[inline]
fn mate_signature(seq: &[u8]) -> u128 {
    let mut h1: u64 = 0xcbf2_9ce4_8422_2325 ^ (seq.len() as u64);
    let mut h2: u64 =
        0x243f_6a88_85a3_08d3 ^ (seq.len() as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);

    let mut chunks = seq.chunks_exact(8);
    for chunk in &mut chunks {
        let word = u64::from_le_bytes([
            chunk[0].to_ascii_uppercase(),
            chunk[1].to_ascii_uppercase(),
            chunk[2].to_ascii_uppercase(),
            chunk[3].to_ascii_uppercase(),
            chunk[4].to_ascii_uppercase(),
            chunk[5].to_ascii_uppercase(),
            chunk[6].to_ascii_uppercase(),
            chunk[7].to_ascii_uppercase(),
        ]);
        h1 = mix64(h1 ^ word);
        h2 = mix64(h2.wrapping_add(word.rotate_left(29)));
    }

    let rem = chunks.remainder();
    if !rem.is_empty() {
        let mut tail = [0u8; 8];
        for (i, &b) in rem.iter().enumerate() {
            tail[i] = b.to_ascii_uppercase();
        }
        let word = u64::from_le_bytes(tail);
        h1 = mix64(h1 ^ word ^ ((rem.len() as u64) << 56));
        h2 = mix64(h2.wrapping_add(word.rotate_left(17)));
    }

    ((mix64(h1) as u128) << 64) | (mix64(h2) as u128)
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
/// highest mean Phred quality survives. Across batches, full-sequence 128-bit signatures
/// are tracked in an open-addressed hash table (PCR+optical mode) or a per-signature
/// coordinate list (optical-only mode) so all kept tile coordinates remain active across batches.
pub struct Deduplicator {
    slots: Vec<TableEntry>,
    mask: usize,
    len: usize,
    optical_dist_sq: i64,
    optical_only: bool,
    optical_coords: HashMap<u128, Vec<OpticalCoord>>,
}

const EMPTY_ENTRY: TableEntry = TableEntry {
    hash: u128::MAX,
    best_q_x100: 0,
    has_coord: false,
    lane_tile: 0,
    x: 0,
    y: 0,
};

impl Deduplicator {
    pub fn new(expected_unique: usize, optical_dist: i32, optical_only: bool) -> Self {
        let d = (optical_dist.max(0)) as i64;
        if optical_only {
            Self {
                slots: Vec::new(),
                mask: 0,
                len: 0,
                optical_dist_sq: d * d,
                optical_only: true,
                optical_coords: HashMap::with_capacity(expected_unique.max(1024)),
            }
        } else {
            let cap = (expected_unique.saturating_mul(2).max(1024)).next_power_of_two();
            Self {
                slots: vec![EMPTY_ENTRY; cap],
                mask: cap - 1,
                len: 0,
                optical_dist_sq: d * d,
                optical_only: false,
                optical_coords: HashMap::new(),
            }
        }
    }

    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![EMPTY_ENTRY; new_cap];
        for e in &self.slots {
            if e.hash != u128::MAX {
                let mut idx = (e.hash as usize) & new_mask;
                while new_slots[idx].hash != u128::MAX {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = *e;
            }
        }
        self.slots = new_slots;
        self.mask = new_mask;
    }

    #[inline]
    fn find_slot(&self, hash: u128) -> Option<usize> {
        let mut idx = (hash as usize) & self.mask;
        loop {
            let slot_hash = self.slots[idx].hash;
            if slot_hash == hash {
                return Some(idx);
            }
            if slot_hash == u128::MAX {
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
            if self.slots[idx].hash == u128::MAX {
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
            let mut batch_best: HashMap<u128, usize> = HashMap::with_capacity(n);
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
            // Optical-only mode: only drop pairs with identical full-sequence signature AND same
            // tile within optical_dist against any previously kept coordinate for that signature.
            let mut batch_seen: HashMap<u128, Vec<usize>> = HashMap::with_capacity(n);
            for i in 0..n {
                let h = hashes[i];
                let Some(ci) = coords[i] else {
                    keep_flags[i] = true;
                    continue;
                };
                // Check against all retained coordinates from earlier batches.
                if let Some(prev_coords) = self.optical_coords.get(&h) {
                    if prev_coords
                        .iter()
                        .any(|&cp| is_within_optical_dist(ci, cp, self.optical_dist_sq))
                    {
                        stats.optical_dups += 1;
                        continue;
                    }
                }
                // Check against live same-batch optical cluster representatives.
                let entry_list = batch_seen.entry(h).or_default();
                let mut optical_slot: Option<usize> = None;
                for (slot, &prev_i) in entry_list.iter().enumerate() {
                    if let Some(cp) = coords[prev_i] {
                        if is_within_optical_dist(ci, cp, self.optical_dist_sq) {
                            optical_slot = Some(slot);
                            break;
                        }
                    }
                }
                if let Some(slot) = optical_slot {
                    let p = entry_list[slot];
                    stats.optical_dups += 1;
                    if mean_qs[i] > mean_qs[p] && keep_flags[p] {
                        keep_flags[p] = false;
                        keep_flags[i] = true;
                        entry_list[slot] = i;
                    }
                } else {
                    keep_flags[i] = true;
                    entry_list.push(i);
                }
            }

            for i in 0..n {
                if keep_flags[i] {
                    if let Some(c) = coords[i] {
                        self.optical_coords.entry(hashes[i]).or_default().push(c);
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

    #[test]
    fn test_dedup_hashes_full_sequence_and_preserves_n() {
        // Two 150-bp reads with identical 31-bp prefix AND identical 31-bp suffix,
        // differing only at internal base 75.
        let prefix = b"ACGTACGTACGTACGTACGTACGTACGTACG"; // 31 bp
        let suffix = b"TGCATGCATGCATGCATGCATGCATGCATGC"; // 31 bp
        let mut r1_a = Vec::with_capacity(150);
        r1_a.extend_from_slice(prefix);
        r1_a.extend_from_slice(&vec![b'C'; 88]);
        r1_a.extend_from_slice(suffix);
        let mut r1_b = r1_a.clone();
        r1_b[75] = b'G'; // Internal difference outside first/last 31 bp

        let r2 = b"GGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCC";
        assert_ne!(
            pair_dedup_hash(&r1_a, r2),
            pair_dedup_hash(&r1_b, r2),
            "internal base difference outside 31-bp ends must produce distinct hashes"
        );

        // N must be hashed distinctly from A (not collapsed to A).
        let mut r1_n = r1_a.clone();
        r1_n[0] = b'N';
        assert_ne!(
            pair_dedup_hash(&r1_a, r2),
            pair_dedup_hash(&r1_n, r2),
            "N must not collide with A in pair_dedup_hash"
        );

        // Lowercase and uppercase of the same sequence must match.
        let r1_lower: Vec<u8> = r1_a.iter().map(|b| b.to_ascii_lowercase()).collect();
        assert_eq!(pair_dedup_hash(&r1_a, r2), pair_dedup_hash(&r1_lower, r2));

        let p_a = make_pair(b"r1/1", &r1_a, b'F', r2, b'F');
        let p_b = make_pair(b"r2/1", &r1_b, b'F', r2, b'F');
        let p_n = make_pair(b"r3/1", &r1_n, b'F', r2, b'F');
        let mut dedup = Deduplicator::new(100, 100, false);
        let (kept, stats) = dedup.filter_batch(vec![p_a, p_b, p_n]);
        assert_eq!(kept.len(), 3);
        assert_eq!(stats.pcr_dups, 0);
    }

    #[test]
    fn test_optical_only_retains_all_coords_across_batches() {
        let s1 = b"ACGTACGTACGTACGTACGTACGTACGTACGTTTTAAACCCGGGACGTACGTACGTACGTACGT";
        let s2 = b"TTGGCCAATTGGCCAATTGGCCAATTGGCCAACGTACGTACGTACGTTGGCCAATTGGCCAATT";

        let mut dedup = Deduplicator::new(100, 100, true);

        // Batch 1: two distant copies on same tile — copy 2 has higher Q than copy 1.
        // Both must be kept AND both coordinates must remain tracked.
        let b1_a = make_pair(b"INST:1:FC1:1:1101:100:100 1:N:0:AAAA", s1, b'5', s2, b'5');
        let b1_b = make_pair(b"INST:1:FC1:1:1101:5000:5000 1:N:0:AAAA", s1, b'I', s2, b'I');
        let b1_sra = make_pair(b"SRR1.1", s1, b'I', s2, b'I');
        let (kept1, st1) = dedup.filter_batch(vec![b1_a, b1_b, b1_sra]);
        assert_eq!(kept1.len(), 3);
        assert_eq!(st1.kept, 3, "non-native header in optical_only must not double-count kept");
        assert_eq!(st1.optical_dups, 0);

        // Batch 2: optical dup of earlier lower-Q copy A (110, 110), optical dup of copy B (5010, 5010),
        // and a third distant copy E (9000, 9000).
        let b2_near_a = make_pair(b"INST:1:FC1:1:1101:110:110 1:N:0:AAAA", s1, b'F', s2, b'F');
        let b2_near_b = make_pair(b"INST:1:FC1:1:1101:5010:5010 1:N:0:AAAA", s1, b'F', s2, b'F');
        let b2_far = make_pair(b"INST:1:FC1:1:1101:9000:9000 1:N:0:AAAA", s1, b'F', s2, b'F');
        let (kept2, st2) = dedup.filter_batch(vec![b2_near_a, b2_near_b, b2_far]);
        assert_eq!(kept2.len(), 1);
        assert_eq!(kept2[0].r1.header, b"INST:1:FC1:1:1101:9000:9000 1:N:0:AAAA");
        assert_eq!(st2.optical_dups, 2, "must catch optical dups of BOTH earlier kept coords");
        assert_eq!(st2.kept, 1);

        // Batch 3: optical dup of Batch 2's distant copy E (9015, 9015).
        let b3_near_far = make_pair(b"INST:1:FC1:1:1101:9015:9015 1:N:0:AAAA", s1, b'I', s2, b'I');
        let (kept3, st3) = dedup.filter_batch(vec![b3_near_far]);
        assert_eq!(kept3.len(), 0);
        assert_eq!(st3.optical_dups, 1);
    }
}
