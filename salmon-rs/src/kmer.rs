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
    let d1 = (canon ^ (canon >> 2)) & m1;
    if d1.count_ones() <= 4 {
        return true;
    }
    let m2 = (1u64 << (2 * (k - 2))) - 1;
    let d2 = (canon ^ (canon >> 4)) & m2;
    if d2.count_ones() <= 4 {
        return true;
    }
    let m3 = (1u64 << (2 * (k - 3))) - 1;
    let d3 = (canon ^ (canon >> 6)) & m3;
    d3.count_ones() <= 4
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

    let mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift: usize = 2 * (k - 1);
    let win = w.max(1);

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
                if !is_low_complexity_kmer(canon, k) {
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
        let hash = if is_low_complexity_kmer(canon, k) {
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
