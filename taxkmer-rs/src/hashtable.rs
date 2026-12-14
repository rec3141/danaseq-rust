//! Compact 8-byte/slot open-addressed Robin-Hood power-of-2 minimizer hash table
//! with online LCA merging and HyperLogLog cardinality estimation.

use std::io::{self, Read, Write};

use crate::taxonomy::Taxonomy;

/// SplitMix64 hash finalizer producing independent, uniform 64-bit hashes.
#[inline(always)]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// 8-byte hash table slot.
///
/// `meta` packs a 25-bit upper hash tag in bits `[7..32)` and a 7-bit probe sequence
/// length (`psl`) in bits `[0..7)`. Together with the slot's home bucket (`p = log2(cap)`
/// bits derived from `(pos - psl) & mask`), every match verifies `25 + p` independent
/// hash bits (e.g. 50 bits at `cap = 2^25`), while `taxid == 0` marks an empty slot.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Slot {
    pub meta: u32,
    pub taxid: u32,
}

const PSL_BITS: u32 = 7;
const PSL_MASK: u32 = (1u32 << PSL_BITS) - 1; // 127
const TAG_SHIFT: u32 = 64 - (32 - PSL_BITS); // 39 -> top 25 bits of hash64

#[derive(Debug, Clone, Copy)]
pub struct TableFull;

pub struct CompactHashTable {
    pub slots: Vec<Slot>,
    pub mask: usize,
    pub occupied: u64,
    pub max_psl: u32,
}

impl CompactHashTable {
    /// Allocate a power-of-2 compact table with at least `min_capacity` slots.
    pub fn with_capacity_pow2(min_capacity: usize) -> Self {
        let cap = min_capacity.max(1024).next_power_of_two();
        assert!(cap.trailing_zeros() <= TAG_SHIFT, "table capacity exceeds 2^39 slots");
        Self {
            slots: vec![Slot::default(); cap],
            mask: cap - 1,
            occupied: 0,
            max_psl: 0,
        }
    }

    #[inline]
    pub fn capacity(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    pub fn load_factor(&self) -> f64 {
        (self.occupied as f64) / (self.slots.len() as f64)
    }

    /// Insert `hash64 -> node_id` with online LCA merging on key match.
    /// Returns `Err(TableFull)` if PSL would saturate `PSL_MASK` or load exceeds 88%.
    #[inline]
    pub fn insert_lca(
        &mut self,
        hash64: u64,
        mut node_id: u32,
        tax: &Taxonomy,
    ) -> Result<(), TableFull> {
        if node_id == 0 {
            return Ok(());
        }
        let mask = self.mask;
        let mut pos = (hash64 as usize) & mask;
        let mut tag = (hash64 >> TAG_SHIFT) as u32;
        let mut psl: u32 = 0;

        loop {
            let slot = self.slots[pos];
            if slot.taxid == 0 {
                self.slots[pos] = Slot {
                    meta: (tag << PSL_BITS) | psl,
                    taxid: node_id,
                };
                self.occupied += 1;
                if psl > self.max_psl {
                    self.max_psl = psl;
                }
                if self.occupied * 100 > (self.slots.len() as u64) * 88 {
                    return Err(TableFull);
                }
                return Ok(());
            }

            let s_psl = slot.meta & PSL_MASK;
            let s_tag = slot.meta >> PSL_BITS;

            if s_psl == psl && s_tag == tag {
                // Exact key match (home + 25-bit tag): merge via online LCA.
                if slot.taxid != node_id {
                    self.slots[pos].taxid = tax.lca(slot.taxid, node_id);
                }
                return Ok(());
            }

            if psl > s_psl {
                // Robin-Hood displacement: current entry is richer (further from home).
                self.slots[pos] = Slot {
                    meta: (tag << PSL_BITS) | psl,
                    taxid: node_id,
                };
                if psl > self.max_psl {
                    self.max_psl = psl;
                }
                tag = s_tag;
                psl = s_psl;
                node_id = slot.taxid;
            }

            pos = (pos + 1) & mask;
            psl += 1;
            if psl >= PSL_MASK {
                return Err(TableFull);
            }
        }
    }

    /// Look up `hash64` and return its dense `node_id` (or `0` on miss).
    #[inline(always)]
    pub fn lookup(&self, hash64: u64) -> u32 {
        let mask = self.mask;
        let tag = (hash64 >> TAG_SHIFT) as u32;
        let mut pos = (hash64 as usize) & mask;
        let mut psl: u32 = 0;
        let slots = &self.slots;

        loop {
            // SAFETY: `pos` is masked to `0..slots.len()` (power-of-2 capacity).
            let slot = unsafe { *slots.get_unchecked(pos) };
            if slot.taxid == 0 {
                return 0;
            }
            let s_psl = slot.meta & PSL_MASK;
            if psl > s_psl {
                return 0;
            }
            if s_psl == psl && (slot.meta >> PSL_BITS) == tag {
                return slot.taxid;
            }
            pos = (pos + 1) & mask;
            psl += 1;
        }
    }

    pub fn write_binary<W: Write>(&self, w: &mut W) -> io::Result<()> {
        let cap = self.slots.len() as u64;
        w.write_all(&cap.to_le_bytes())?;
        w.write_all(&self.occupied.to_le_bytes())?;
        w.write_all(&self.max_psl.to_le_bytes())?;

        #[cfg(target_endian = "little")]
        {
            // SAFETY: `Slot` is `#[repr(C)]` with two `u32` fields and no padding (8 bytes).
            let raw = unsafe {
                std::slice::from_raw_parts(
                    self.slots.as_ptr() as *const u8,
                    self.slots.len() * std::mem::size_of::<Slot>(),
                )
            };
            w.write_all(raw)?;
        }
        #[cfg(not(target_endian = "little"))]
        {
            const CHUNK_SLOTS: usize = 8192;
            let mut buf = vec![0u8; CHUNK_SLOTS * 8];
            for chunk in self.slots.chunks(CHUNK_SLOTS) {
                let bytes = chunk.len() * 8;
                for (i, s) in chunk.iter().enumerate() {
                    let off = i * 8;
                    buf[off..off + 4].copy_from_slice(&s.meta.to_le_bytes());
                    buf[off + 4..off + 8].copy_from_slice(&s.taxid.to_le_bytes());
                }
                w.write_all(&buf[..bytes])?;
            }
        }
        Ok(())
    }

    pub fn read_binary<R: Read>(r: &mut R) -> io::Result<Self> {
        let mut buf8 = [0u8; 8];
        let mut buf4 = [0u8; 4];
        r.read_exact(&mut buf8)?;
        let cap = u64::from_le_bytes(buf8) as usize;
        if cap == 0 || !cap.is_power_of_two() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid hash table capacity {cap}"),
            ));
        }
        r.read_exact(&mut buf8)?;
        let occupied = u64::from_le_bytes(buf8);
        r.read_exact(&mut buf4)?;
        let max_psl = u32::from_le_bytes(buf4);

        let mut slots = vec![Slot::default(); cap];
        #[cfg(target_endian = "little")]
        {
            // SAFETY: `Slot` is `#[repr(C)]` with two `u32` fields and no padding (8 bytes).
            let raw = unsafe {
                std::slice::from_raw_parts_mut(
                    slots.as_mut_ptr() as *mut u8,
                    slots.len() * std::mem::size_of::<Slot>(),
                )
            };
            r.read_exact(raw)?;
        }
        #[cfg(not(target_endian = "little"))]
        {
            const CHUNK_SLOTS: usize = 8192;
            let mut buf = vec![0u8; CHUNK_SLOTS * 8];
            for chunk in slots.chunks_mut(CHUNK_SLOTS) {
                let bytes = chunk.len() * 8;
                r.read_exact(&mut buf[..bytes])?;
                for (i, s) in chunk.iter_mut().enumerate() {
                    let off = i * 8;
                    s.meta = u32::from_le_bytes([buf[off], buf[off + 1], buf[off + 2], buf[off + 3]]);
                    s.taxid = u32::from_le_bytes([
                        buf[off + 4],
                        buf[off + 5],
                        buf[off + 6],
                        buf[off + 7],
                    ]);
                }
            }
        }

        Ok(Self {
            slots,
            mask: cap - 1,
            occupied,
            max_psl,
        })
    }
}

/// 14-bit HyperLogLog sketch (16,384 registers = 16 KiB, ~0.8% standard error)
/// used during Pass 1 of `build` to size the compact table in a single allocation.
pub struct HllSketch {
    regs: Vec<u8>,
}

const HLL_P: u32 = 14;
const HLL_M: usize = 1 << HLL_P;

impl HllSketch {
    pub fn new() -> Self {
        Self {
            regs: vec![0u8; HLL_M],
        }
    }

    #[inline(always)]
    pub fn add_hash(&mut self, h: u64) {
        let idx = (h >> (64 - HLL_P)) as usize;
        let w = (h << HLL_P) | (1u64 << (HLL_P - 1));
        let rho = (w.leading_zeros() + 1) as u8;
        if rho > self.regs[idx] {
            self.regs[idx] = rho;
        }
    }

    pub fn merge(&mut self, other: &Self) {
        for (a, &b) in self.regs.iter_mut().zip(other.regs.iter()) {
            if b > *a {
                *a = b;
            }
        }
    }

    pub fn estimate(&self) -> u64 {
        let m = HLL_M as f64;
        let alpha = 0.7213 / (1.0 + 1.079 / m);
        let mut sum = 0.0f64;
        let mut zeros = 0usize;
        for &r in &self.regs {
            sum += 2.0f64.powi(-(r as i32));
            if r == 0 {
                zeros += 1;
            }
        }
        let raw = alpha * m * m / sum;
        let est = if raw <= 2.5 * m && zeros > 0 {
            m * (m / (zeros as f64)).ln()
        } else {
            raw
        };
        est.round().max(0.0) as u64
    }
}
