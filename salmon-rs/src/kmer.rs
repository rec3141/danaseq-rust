//! Canonical 2-bit k-mer encoding (`k=21..=31`), bijective 64-bit mixing, and
//! strand-symmetric sliding-window minimizer extraction.

use std::collections::VecDeque;

/// Lookup table mapping ASCII DNA bytes to 2-bit codes (`A=0, C=1, G=2, T/U=3, invalid=4`).
pub const BASE_LUT: [u8; 256] = {
    let mut lut = [4u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

/// Bijective SplitMix64 mixer: `mix64(a) == mix64(b)` iff `a == b`.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^= x >> 31;
    x
}

/// Extracted canonical minimizer k-mer from a nucleotide sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    /// Bijective hash of the canonical 2-bit k-mer.
    pub hash: u64,
    /// 0-based start coordinate of the k-mer on the forward strand of the sequence.
    pub pos: u32,
    /// True when the canonical representation comes from the reverse-complement strand.
    pub is_rc: bool,
    /// True when `fwd == rc` (possible only for even `k`).
    pub is_pal: bool,
}

/// Reusable scratch buffers for zero-allocation minimizer extraction across reads.
#[derive(Default)]
pub struct MinimizerScratch {
    deque: VecDeque<Minimizer>,
}

impl MinimizerScratch {
    pub fn new() -> Self {
        Self {
            deque: VecDeque::with_capacity(32),
        }
    }
}

/// Computes GC fraction over valid A/C/G/T bases in `[0.0, 1.0]` (defaults to `0.5` if none).
#[inline]
pub fn gc_fraction(seq: &[u8]) -> f32 {
    let mut gc = 0u32;
    let mut valid = 0u32;
    for &b in seq {
        let code = BASE_LUT[b as usize];
        if code < 4 {
            valid += 1;
            if code == 1 || code == 2 {
                gc += 1;
            }
        }
    }
    if valid == 0 {
        0.5
    } else {
        gc as f32 / valid as f32
    }
}

/// Returns true when a 2-bit k-mer is a homopolymer, dinucleotide, or trinucleotide
/// tandem repeat (period 1, 2, or 3 with at most 2 mismatching bases across the k-mer).
#[inline]
pub fn is_low_complexity_kmer(canon: u64, k: usize) -> bool {
    let m1 = (1u64 << (2 * (k - 1))) - 1;
    let m2 = (1u64 << (2 * (k - 2))) - 1;
    let m3 = (1u64 << (2 * (k - 3))) - 1;
    is_low_complexity_with_masks(canon, m1, m2, m3)
}

#[inline(always)]
fn is_low_complexity_with_masks(canon: u64, m1: u64, m2: u64, m3: u64) -> bool {
    let d1 = (canon ^ (canon >> 2)) & m1;
    if d1.count_ones() <= 4 {
        return true;
    }
    let d2 = (canon ^ (canon >> 4)) & m2;
    if d2.count_ones() <= 4 {
        return true;
    }
    let d3 = (canon ^ (canon >> 6)) & m3;
    d3.count_ones() <= 4
}

#[inline(always)]
fn pack_meta(pos: u32, is_rc: bool, is_pal: bool) -> u32 {
    (pos << 2) | ((is_rc as u32) << 1) | (is_pal as u32)
}

#[inline(always)]
fn unpack_meta(meta: u32) -> (u32, bool, bool) {
    (meta >> 2, (meta & 2) != 0, (meta & 1) != 0)
}

#[inline(always)]
fn extract_minimizers_ring_inner<const K: usize>(
    seq: &[u8],
    k_runtime: usize,
    win: usize,
    out: &mut Vec<Minimizer>,
) {
    let k = if K > 0 { K } else { k_runtime };
    let mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift: usize = 2 * (k - 1);
    let m1: u64 = (1u64 << (2 * (k - 1))) - 1;
    let m2: u64 = (1u64 << (2 * (k - 2))) - 1;
    let m3: u64 = (1u64 << (2 * (k - 3))) - 1;

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_run: usize = 0;

    if win == 1 {
        for (i, &b) in seq.iter().enumerate() {
            let code = BASE_LUT[b as usize];
            if code >= 4 {
                valid_run = 0;
                fwd = 0;
                rc = 0;
                continue;
            }
            fwd = ((fwd << 2) | (code as u64)) & mask;
            rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
            valid_run += 1;
            if valid_run >= k {
                let (canon, is_rc, is_pal) = if fwd < rc {
                    (fwd, false, false)
                } else if rc < fwd {
                    (rc, true, false)
                } else {
                    (fwd, false, true)
                };
                if !is_low_complexity_with_masks(canon, m1, m2, m3) {
                    out.push(Minimizer {
                        hash: mix64(canon),
                        pos: (i + 1 - k) as u32,
                        is_rc,
                        is_pal,
                    });
                }
            }
        }
        return;
    }

    // Fixed 64-slot stack ring buffer supports all index window sizes `w <= 31` without wraparound.
    const RING_MASK: usize = 63;
    let mut ring_hash = [0u64; 64];
    let mut ring_meta = [0u32; 64];
    let mut head: usize = 0;
    let mut tail: usize = 0;
    let mut run_kmers: usize = 0;
    let mut last_emitted_pos: u32 = u32::MAX;

    let flush_short = |head: &mut usize,
                       tail: &mut usize,
                       ring_hash: &[u64; 64],
                       ring_meta: &[u32; 64],
                       out: &mut Vec<Minimizer>,
                       last_emitted: &mut u32| {
        if *head != *tail {
            let min_h = ring_hash[*head & RING_MASK];
            if min_h != u64::MAX {
                let mut idx = *head;
                while idx != *tail {
                    let slot = idx & RING_MASK;
                    if ring_hash[slot] != min_h {
                        break;
                    }
                    let (pos, is_rc, is_pal) = unpack_meta(ring_meta[slot]);
                    if *last_emitted == u32::MAX || pos > *last_emitted {
                        out.push(Minimizer {
                            hash: min_h,
                            pos,
                            is_rc,
                            is_pal,
                        });
                        *last_emitted = pos;
                    }
                    idx = idx.wrapping_add(1);
                }
            }
            *head = 0;
            *tail = 0;
        }
    };

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_LUT[b as usize];
        if code >= 4 {
            if run_kmers > 0 && run_kmers < win {
                flush_short(
                    &mut head,
                    &mut tail,
                    &ring_hash,
                    &ring_meta,
                    out,
                    &mut last_emitted_pos,
                );
            } else {
                head = 0;
                tail = 0;
            }
            valid_run = 0;
            run_kmers = 0;
            fwd = 0;
            rc = 0;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_run += 1;
        if valid_run < k {
            continue;
        }

        let pos = (i + 1 - k) as u32;
        let (canon, is_rc, is_pal) = if fwd < rc {
            (fwd, false, false)
        } else if rc < fwd {
            (rc, true, false)
        } else {
            (fwd, false, true)
        };
        let hash = if is_low_complexity_with_masks(canon, m1, m2, m3) {
            u64::MAX
        } else {
            let h = mix64(canon);
            if h == u64::MAX { u64::MAX - 1 } else { h }
        };
        let meta = pack_meta(pos, is_rc, is_pal);

        // Keep ring buffer non-decreasing in hash; retain equal hashes for strand-symmetric tie emission.
        while head != tail {
            let back_idx = tail.wrapping_sub(1);
            if ring_hash[back_idx & RING_MASK] > hash {
                tail = back_idx;
            } else {
                break;
            }
        }
        ring_hash[tail & RING_MASK] = hash;
        ring_meta[tail & RING_MASK] = meta;
        tail = tail.wrapping_add(1);
        run_kmers += 1;

        if run_kmers >= win {
            let win_start = pos + 1 - win as u32;
            while head != tail && (ring_meta[head & RING_MASK] >> 2) < win_start {
                head = head.wrapping_add(1);
            }
            if head != tail {
                let front_slot = head & RING_MASK;
                let min_h = ring_hash[front_slot];
                if min_h != u64::MAX {
                    let front_meta = ring_meta[front_slot];
                    let front_pos = front_meta >> 2;
                    if last_emitted_pos == u32::MAX || front_pos > last_emitted_pos {
                        out.push(Minimizer {
                            hash: min_h,
                            pos: front_pos,
                            is_rc: (front_meta & 2) != 0,
                            is_pal: (front_meta & 1) != 0,
                        });
                        last_emitted_pos = front_pos;
                    }
                    let mut idx = head.wrapping_add(1);
                    while idx != tail {
                        let slot = idx & RING_MASK;
                        if ring_hash[slot] != min_h {
                            break;
                        }
                        let (tpos, is_rc, is_pal) = unpack_meta(ring_meta[slot]);
                        if last_emitted_pos == u32::MAX || tpos > last_emitted_pos {
                            out.push(Minimizer {
                                hash: min_h,
                                pos: tpos,
                                is_rc,
                                is_pal,
                            });
                            last_emitted_pos = tpos;
                        }
                        idx = idx.wrapping_add(1);
                    }
                }
            }
        }
    }

    if run_kmers > 0 && run_kmers < win {
        flush_short(
            &mut head,
            &mut tail,
            &ring_hash,
            &ring_meta,
            out,
            &mut last_emitted_pos,
        );
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn extract_minimizers_ring_popcnt_k31(seq: &[u8], win: usize, out: &mut Vec<Minimizer>) {
    extract_minimizers_ring_inner::<31>(seq, 31, win, out);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn extract_minimizers_ring_popcnt_gen(
    seq: &[u8],
    k: usize,
    win: usize,
    out: &mut Vec<Minimizer>,
) {
    extract_minimizers_ring_inner::<0>(seq, k, win, out);
}

#[inline(always)]
fn extract_window_minimizer_inner<const K: usize>(
    seq: &[u8],
    start: usize,
    k_runtime: usize,
    w: usize,
) -> Option<Minimizer> {
    let k = if K > 0 { K } else { k_runtime };
    let win = w.max(1);
    let end = start.checked_add(k + win - 1)?;
    if end > seq.len() || !(21..=31).contains(&k) {
        return None;
    }

    let mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift: usize = 2 * (k - 1);
    let m1: u64 = (1u64 << (2 * (k - 1))) - 1;
    let m2: u64 = (1u64 << (2 * (k - 2))) - 1;
    let m3: u64 = (1u64 << (2 * (k - 3))) - 1;

    let slice = &seq[start..end];
    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;

    // Warm up the first k - 1 bases.
    for &b in &slice[..k - 1] {
        let code = BASE_LUT[b as usize];
        if code >= 4 {
            return None;
        }
        fwd = (fwd << 2) | (code as u64);
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
    }

    let mut best_hash = u64::MAX;
    let mut best_pos = 0u32;
    let mut best_rc = false;
    let mut best_pal = false;
    let mut tied = false;

    for (j, &b) in slice[k - 1..].iter().enumerate() {
        let code = BASE_LUT[b as usize];
        if code >= 4 {
            return None;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        let (canon, is_rc, is_pal) = if fwd < rc {
            (fwd, false, false)
        } else if rc < fwd {
            (rc, true, false)
        } else {
            (fwd, false, true)
        };
        let hash = if is_low_complexity_with_masks(canon, m1, m2, m3) {
            u64::MAX
        } else {
            let h = mix64(canon);
            if h == u64::MAX { u64::MAX - 1 } else { h }
        };
        if hash < best_hash {
            best_hash = hash;
            best_pos = (start + j) as u32;
            best_rc = is_rc;
            best_pal = is_pal;
            tied = false;
        } else if hash == best_hash && hash != u64::MAX {
            tied = true;
        }
    }

    if best_hash == u64::MAX || tied || best_pal {
        return None;
    }
    Some(Minimizer {
        hash: best_hash,
        pos: best_pos,
        is_rc: best_rc,
        is_pal: false,
    })
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn extract_window_minimizer_popcnt_k31(
    seq: &[u8],
    start: usize,
    w: usize,
) -> Option<Minimizer> {
    extract_window_minimizer_inner::<31>(seq, start, 31, w)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn extract_window_minimizer_popcnt_gen(
    seq: &[u8],
    start: usize,
    k: usize,
    w: usize,
) -> Option<Minimizer> {
    extract_window_minimizer_inner::<0>(seq, start, k, w)
}

/// Extracts the unique canonical minimizer of the single `w`-kmer window at `seq[start..start+k+w-1]`.
///
/// Returns `None` if the slice contains an invalid base, all k-mers are low-complexity,
/// the minimum hash ties inside the window, or the winning k-mer is palindromic.
#[inline]
pub fn extract_window_minimizer(
    seq: &[u8],
    start: usize,
    k: usize,
    w: usize,
) -> Option<Minimizer> {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("popcnt") {
            return if k == 31 {
                unsafe { extract_window_minimizer_popcnt_k31(seq, start, w) }
            } else {
                unsafe { extract_window_minimizer_popcnt_gen(seq, start, k, w) }
            };
        }
    }
    if k == 31 {
        extract_window_minimizer_inner::<31>(seq, start, 31, w)
    } else {
        extract_window_minimizer_inner::<0>(seq, start, k, w)
    }
}

/// Extracts canonical minimizers from `seq` for k-mer size `k` (`21..=31`) and window `w` (`>= 1`).
///
/// Every position attaining the minimum canonical hash in any window of `w` consecutive valid
/// k-mers is emitted once in ascending `pos` order, guaranteeing strand symmetry. Low-complexity
/// period-1/2/3 microsatellite k-mers are excluded so repeat windows prefer adjacent complex seeds.
pub fn extract_minimizers(
    seq: &[u8],
    k: usize,
    w: usize,
    scratch: &mut MinimizerScratch,
    out: &mut Vec<Minimizer>,
) {
    out.clear();
    if seq.len() < k || !(21..=31).contains(&k) {
        return;
    }

    let win = w.max(1);
    if win <= 31 && seq.len() < (1usize << 30) {
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("popcnt") {
                if k == 31 {
                    unsafe { extract_minimizers_ring_popcnt_k31(seq, win, out) };
                } else {
                    unsafe { extract_minimizers_ring_popcnt_gen(seq, k, win, out) };
                }
                return;
            }
        }
        if k == 31 {
            extract_minimizers_ring_inner::<31>(seq, 31, win, out);
        } else {
            extract_minimizers_ring_inner::<0>(seq, k, win, out);
        }
        return;
    }

    let mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift: usize = 2 * (k - 1);
    let m1: u64 = (1u64 << (2 * (k - 1))) - 1;
    let m2: u64 = (1u64 << (2 * (k - 2))) - 1;
    let m3: u64 = (1u64 << (2 * (k - 3))) - 1;

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_run: usize = 0;

    scratch.deque.clear();
    let mut run_kmers: usize = 0;
    let mut last_emitted_pos: u32 = u32::MAX;

    let flush_short_run = |deque: &mut VecDeque<Minimizer>,
                           out: &mut Vec<Minimizer>,
                           last_emitted: &mut u32| {
        if let Some(front) = deque.front() {
            let min_h = front.hash;
            if min_h != u64::MAX {
                for m in deque.iter() {
                    if m.hash != min_h {
                        break;
                    }
                    if *last_emitted == u32::MAX || m.pos > *last_emitted {
                        out.push(*m);
                        *last_emitted = m.pos;
                    }
                }
            }
        }
        deque.clear();
    };

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_LUT[b as usize];
        if code >= 4 {
            if run_kmers > 0 && run_kmers < win {
                flush_short_run(&mut scratch.deque, out, &mut last_emitted_pos);
            } else {
                scratch.deque.clear();
            }
            valid_run = 0;
            run_kmers = 0;
            fwd = 0;
            rc = 0;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_run += 1;
        if valid_run < k {
            continue;
        }

        let pos = (i + 1 - k) as u32;
        let (canon, is_rc, is_pal) = if fwd < rc {
            (fwd, false, false)
        } else if rc < fwd {
            (rc, true, false)
        } else {
            (fwd, false, true)
        };
        let hash = if is_low_complexity_with_masks(canon, m1, m2, m3) {
            u64::MAX
        } else {
            let h = mix64(canon);
            if h == u64::MAX { u64::MAX - 1 } else { h }
        };
        let item = Minimizer {
            hash,
            pos,
            is_rc,
            is_pal,
        };

        // Keep deque non-decreasing in hash; retain equal hashes for strand-symmetric tie emission.
        while let Some(back) = scratch.deque.back() {
            if back.hash > item.hash {
                scratch.deque.pop_back();
            } else {
                break;
            }
        }
        scratch.deque.push_back(item);
        run_kmers += 1;

        if run_kmers >= win {
            let win_start = pos + 1 - win as u32;
            while let Some(front) = scratch.deque.front() {
                if front.pos < win_start {
                    scratch.deque.pop_front();
                } else {
                    break;
                }
            }
            if let Some(front) = scratch.deque.front() {
                let min_h = front.hash;
                if min_h != u64::MAX {
                    for m in scratch.deque.iter() {
                        if m.hash != min_h {
                            break;
                        }
                        if last_emitted_pos == u32::MAX || m.pos > last_emitted_pos {
                            out.push(*m);
                            last_emitted_pos = m.pos;
                        }
                    }
                }
            }
        }
    }

    if run_kmers > 0 && run_kmers < win {
        flush_short_run(&mut scratch.deque, out, &mut last_emitted_pos);
    }
}
