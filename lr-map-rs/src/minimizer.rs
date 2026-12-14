//! Canonical 2-bit monotonic-deque minimizer extraction with Thomas Wang hashing.

use crate::seq::NT4_TABLE;

/// A canonical minimizer hit on a DNA sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    /// Hashed canonical 2-bit k-mer value (lower `2*k` bits).
    pub hash: u64,
    /// 0-based inclusive end position of the k-mer on the sequence (`[pos + 1 - k ..= pos]`).
    pub pos: u32,
    /// Strand of the canonical orientation (`0` = forward, `1` = reverse complement).
    pub strand: u8,
}

/// Thomas Wang's invertible 64-bit integer hash, masked to `2*k` bits (Li 2018 minimap2).
#[inline(always)]
pub fn hash64(mut key: u64, mask: u64) -> u64 {
    key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = key.wrapping_add(key << 3).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = key.wrapping_add(key << 2).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & mask;
    key
}

/// Extracts canonical `(k, w)` minimizers in O(L) time using a ring-buffer monotonic deque.
///
/// Ties at the window minimum are all emitted so the minimizer multiset is strictly
/// reverse-complement invariant. Runs of valid bases shorter than `k + w - 1` (but `>= k`)
/// emit their minimum once on run termination.
pub fn extract_minimizers(seq: &[u8], k: usize, w: usize, out: &mut Vec<Minimizer>) {
    debug_assert!((1..=31).contains(&k));
    debug_assert!(w >= 1);
    out.clear();
    if seq.len() < k {
        return;
    }

    let k_mask: u64 = (1u64 << (2 * k)) - 1;
    let shift: usize = 2 * (k - 1);
    let w_u32 = w as u32;
    let full_window = k + w - 1;

    // Power-of-two ring buffer holds at most `w + 1` active window entries.
    let cap = (w + 1).next_power_of_two();
    let rmask = cap - 1;
    let mut deque: Vec<(u64, u32, u8)> = vec![(0, 0, 0); cap];
    let mut head: usize = 0;
    let mut tail: usize = 0;

    let mut kmer_f: u64 = 0;
    let mut kmer_r: u64 = 0;
    let mut valid_run: usize = 0;
    let mut last_emitted_pos: i64 = -1;

    let emit_front = |deque: &[(u64, u32, u8)],
                      head: usize,
                      tail: usize,
                      rmask: usize,
                      last_emitted_pos: &mut i64,
                      out: &mut Vec<Minimizer>| {
        if head == tail {
            return;
        }
        let min_h = deque[head & rmask].0;
        let mut idx = head;
        while idx != tail {
            let (eh, epos, estrand) = deque[idx & rmask];
            if eh != min_h {
                break;
            }
            if (epos as i64) > *last_emitted_pos {
                out.push(Minimizer {
                    hash: eh,
                    pos: epos,
                    strand: estrand,
                });
                *last_emitted_pos = epos as i64;
            }
            idx += 1;
        }
    };

    for (i, &b) in seq.iter().enumerate() {
        let c = NT4_TABLE[b as usize];
        if c < 4 {
            kmer_f = ((kmer_f << 2) | (c as u64)) & k_mask;
            kmer_r = (kmer_r >> 2) | (((3 ^ c) as u64) << shift);
            valid_run += 1;

            if valid_run >= k {
                let pos = i as u32;
                while head != tail && deque[head & rmask].1 + w_u32 <= pos {
                    head += 1;
                }

                // Skip palindromic k-mers (possible only when k is even).
                if kmer_f != kmer_r {
                    let (canon, strand) = if kmer_f < kmer_r {
                        (kmer_f, 0u8)
                    } else {
                        (kmer_r, 1u8)
                    };
                    let h = hash64(canon, k_mask);
                    while head != tail && deque[(tail - 1) & rmask].0 > h {
                        tail -= 1;
                    }
                    deque[tail & rmask] = (h, pos, strand);
                    tail += 1;
                }

                if valid_run >= full_window {
                    emit_front(&deque, head, tail, rmask, &mut last_emitted_pos, out);
                }
            }
        } else {
            if valid_run >= k && valid_run < full_window {
                emit_front(&deque, head, tail, rmask, &mut last_emitted_pos, out);
            }
            valid_run = 0;
            kmer_f = 0;
            kmer_r = 0;
            head = 0;
            tail = 0;
        }
    }

    if valid_run >= k && valid_run < full_window {
        emit_front(&deque, head, tail, rmask, &mut last_emitted_pos, out);
    }
}
