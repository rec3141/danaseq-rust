//! Canonical open syncmer extraction and `(2, k, w_min, w_max)` randstrobe linking.

use crate::seq::BASE_TO_2BIT;

/// Maximum base-pair span (`pos2 - pos1`) stored in a compact 8-bit strobe offset.
pub const MAX_STROBE_SPAN: u32 = 255;

/// Number of low bits reserved for the secondary strobe hash so strobe-1 (`main`) hits
/// sit contiguously inside each sorted CSR bucket for single-lookup partial seed matching.
pub const AUX_BITS: u32 = 16;
pub const AUX_MASK: u32 = (1u32 << AUX_BITS) - 1;
pub const MAIN_LO_MASK: u32 = !AUX_MASK;

/// Parameters controlling open syncmer selection and randstrobe pairing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StrobeParams {
    /// Syncmer k-mer length (default 20).
    pub k: usize,
    /// Inner s-mer length (default 16).
    pub s: usize,
    /// 1-based offset of the minimum canonical s-mer within the k-mer (default 3, exact center for k=20, s=16).
    pub t: usize,
    /// Minimum downstream syncmer index offset for strobe 2.
    pub w_min: usize,
    /// Maximum downstream syncmer index offset for strobe 2.
    pub w_max: usize,
}

impl Default for StrobeParams {
    fn default() -> Self {
        Self::from_read_len(150)
    }
}

impl StrobeParams {
    /// Selects open syncmer and randstrobe window parameters tuned to the target read length.
    pub fn from_read_len(read_len: usize) -> Self {
        let (w_min, w_max) = if read_len <= 100 {
            (2, 6)
        } else if read_len <= 125 {
            (2, 7)
        } else if read_len <= 185 {
            (3, 9)
        } else if read_len <= 260 {
            (4, 11)
        } else {
            (5, 14)
        };
        Self {
            k: 20,
            s: 16,
            t: 3,
            w_min,
            w_max,
        }
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.k < 4 || self.k > 31 {
            return Err(format!("k must be in 4..=31, got {}", self.k));
        }
        if self.s < 2 || self.s >= self.k {
            return Err(format!("s must be in 2..k ({}), got {}", self.k, self.s));
        }
        let window = self.k - self.s + 1;
        if self.t < 1 || self.t > window {
            return Err(format!("t must be in 1..={} (k-s+1), got {}", window, self.t));
        }
        if self.w_min == 0 || self.w_max < self.w_min {
            return Err(format!(
                "invalid randstrobe window: w_min={} w_max={}",
                self.w_min, self.w_max
            ));
        }
        Ok(())
    }
}

/// An extracted open syncmer with its 0-based position and forward k-mer hash.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Syncmer {
    pub pos: u32,
    pub hash: u64,
}

/// A `(2, k, w_min, w_max)` randstrobe linking two syncmers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Randstrobe {
    pub hash: u64,
    pub pos1: u32,
    pub pos2: u32,
}

/// Fast bijective 64-bit mixing hash (SplitMix64 finalizer).
#[inline(always)]
pub fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Combines two ordered syncmer hashes into a non-commutative 64-bit randstrobe hash.
///
/// The upper `64 - AUX_BITS` (48) bits are preserved directly from `h1` (strobe 1) while the
/// lower `AUX_BITS` (16) bits encode a mixed `(h1, h2)` auxiliary tag. This keeps all index
/// entries sharing the same strobe 1 contiguous inside each sorted bucket, enabling zero-extra-memory
/// partial (single-strobe) seed lookups alongside full 2-strobe exact lookups.
#[inline(always)]
pub fn combine_strobe_hash(h1: u64, h2: u64) -> u64 {
    const AUX_MASK_U64: u64 = (1u64 << AUX_BITS) - 1;
    let main_part = h1 & !AUX_MASK_U64;
    let aux_part = mix64(h1 ^ h2.wrapping_mul(0x9e37_79b9_7f4a_7c15)) & AUX_MASK_U64;
    main_part | aux_part
}

/// Extracts canonical open syncmers from `seq` into `out`.
///
/// S-mer minimality uses canonical s-mer hashes so syncmer positions are exact mirror images
/// under reverse complement whenever `t` is centered (`2 * (t - 1) == k - s`).
/// Syncmer hashes encode the forward k-mer so queries against forward and reverse-complement
/// strands match the forward-only reference index directly without strand ambiguity.
pub fn extract_open_syncmers(seq: &[u8], params: &StrobeParams, out: &mut Vec<Syncmer>) {
    out.clear();
    let k = params.k;
    let s = params.s;
    let t = params.t;
    if seq.len() < k {
        return;
    }

    if k == 20 && s == 16 && t == 3 {
        extract_open_syncmers_k20_s16_t3(seq, out);
        return;
    }

    let window = k - s + 1;
    let t0 = t - 1;
    let s_mask: u64 = (1u64 << (2 * s)) - 1;
    let k_mask: u64 = (1u64 << (2 * k)) - 1;
    let s_rc_shift: u32 = (2 * (s - 1)) as u32;

    let mut ring = vec![0u64; window];
    let mut s_fwd: u64 = 0;
    let mut s_rc: u64 = 0;
    let mut k_fwd: u64 = 0;
    let mut valid_run: usize = 0;
    let mut ring_idx: usize = 0;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code >= 4 {
            valid_run = 0;
            s_fwd = 0;
            s_rc = 0;
            k_fwd = 0;
            ring_idx = 0;
            continue;
        }
        let c = code as u64;
        s_fwd = ((s_fwd << 2) | c) & s_mask;
        s_rc = (s_rc >> 2) | ((3 - c) << s_rc_shift);
        k_fwd = ((k_fwd << 2) | c) & k_mask;
        valid_run += 1;

        if valid_run >= s {
            let s_canon = s_fwd.min(s_rc);
            ring[ring_idx] = mix64(s_canon);

            if valid_run >= k {
                let target_slot = (ring_idx + 1 + t0) % window;
                let target_h = ring[target_slot];
                let mut is_strict_min = true;
                for (slot, &h) in ring.iter().enumerate() {
                    if slot != target_slot && h <= target_h {
                        is_strict_min = false;
                        break;
                    }
                }
                if is_strict_min {
                    out.push(Syncmer {
                        pos: (i + 1 - k) as u32,
                        hash: mix64(k_fwd),
                    });
                }
            }

            ring_idx += 1;
            if ring_idx == window {
                ring_idx = 0;
            }
        }
    }
}

/// Specialized fast path for the default `(k=20, s=16, t=3)` open syncmer parameters.
fn extract_open_syncmers_k20_s16_t3(seq: &[u8], out: &mut Vec<Syncmer>) {
    const K: usize = 20;
    const S: usize = 16;
    const K_MASK: u64 = (1u64 << 40) - 1;

    let mut ring = [0u64; 5];
    let mut s_fwd: u32 = 0;
    let mut s_rc: u32 = 0;
    let mut k_fwd: u64 = 0;
    let mut valid_run: usize = 0;
    let mut ring_idx: usize = 0;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code >= 4 {
            valid_run = 0;
            s_fwd = 0;
            s_rc = 0;
            k_fwd = 0;
            ring_idx = 0;
            continue;
        }
        let c32 = code as u32;
        s_fwd = (s_fwd << 2) | c32;
        s_rc = (s_rc >> 2) | ((3 - c32) << 30);
        k_fwd = ((k_fwd << 2) | (code as u64)) & K_MASK;
        valid_run += 1;

        if valid_run >= S {
            let s_canon = s_fwd.min(s_rc) as u64;
            ring[ring_idx] = mix64(s_canon);

            if valid_run >= K {
                // Center slot (offset 2 of 5) is (ring_idx + 3) % 5.
                let center_idx = if ring_idx >= 2 {
                    ring_idx - 2
                } else {
                    ring_idx + 3
                };
                let c_h = ring[center_idx];
                let o1 = ring[if center_idx == 4 { 0 } else { center_idx + 1 }];
                let o2 = ring[if center_idx >= 3 {
                    center_idx - 3
                } else {
                    center_idx + 2
                }];
                let o3 = ring[if center_idx >= 2 {
                    center_idx - 2
                } else {
                    center_idx + 3
                }];
                let o4 = ring[if center_idx >= 1 {
                    center_idx - 1
                } else {
                    4
                }];
                if c_h < o1 && c_h < o2 && c_h < o3 && c_h < o4 {
                    out.push(Syncmer {
                        pos: (i + 1 - K) as u32,
                        hash: mix64(k_fwd),
                    });
                }
            }

            ring_idx += 1;
            if ring_idx == 5 {
                ring_idx = 0;
            }
        }
    }
}

/// Links each open syncmer `m_i` with the downstream partner `m_j` in `[i + w_min, i + w_max]`
/// (within `MAX_STROBE_SPAN` bp) that minimizes `hash(m_i) ^ hash(m_j)`.
pub fn link_randstrobes(
    syncmers: &[Syncmer],
    params: &StrobeParams,
    out: &mut Vec<Randstrobe>,
) {
    out.clear();
    let n = syncmers.len();
    if n <= params.w_min {
        return;
    }
    out.reserve(n - params.w_min);

    for i in 0..n {
        let start_j = i + params.w_min;
        if start_j >= n {
            break;
        }
        let end_j = (i + params.w_max).min(n - 1);
        let h1 = syncmers[i].hash;
        let p1 = syncmers[i].pos;

        let mut best_val = u64::MAX;
        let mut best_j = usize::MAX;
        for j in start_j..=end_j {
            let span = syncmers[j].pos - p1;
            if span > MAX_STROBE_SPAN {
                break;
            }
            let val = h1 ^ syncmers[j].hash;
            if val < best_val {
                best_val = val;
                best_j = j;
            }
        }
        if best_j != usize::MAX {
            out.push(Randstrobe {
                hash: combine_strobe_hash(h1, syncmers[best_j].hash),
                pos1: p1,
                pos2: syncmers[best_j].pos,
            });
        }
    }
}

/// Convenience helper extracting open syncmers and randstrobes directly from `seq`.
pub fn extract_randstrobes(
    seq: &[u8],
    params: &StrobeParams,
    sync_buf: &mut Vec<Syncmer>,
    out: &mut Vec<Randstrobe>,
) {
    extract_open_syncmers(seq, params, sync_buf);
    link_randstrobes(sync_buf, params, out);
}
