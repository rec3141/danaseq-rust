//! Compact binary spaced-seed and minimizer inverted index (`.rrnaidx`) for rRNA references.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use crate::fastx::FastxReader;
use crate::kmer::{
    for_each_contiguous_minimizer, for_each_spaced_minimizer, hash64, is_low_complexity_kmer,
    pack_2bit, unpack_2bit_slice, SpacedShape,
};
use crate::taxonomy::{parse_ref_header, Kingdom, RrnaType, TaxonomyTree};

const MAGIC: &[u8; 8] = b"RRNAIDX1";
const VERSION: u32 = 1;
const EMPTY_SLOT: u64 = u64::MAX;
const SATURATED_COUNT: u16 = 511;

/// Auto sequence-storage threshold: store 2-bit sequences up to 64 Mbp total reference bases.
const AUTO_STORE_SEQS_MAX_BASES: u64 = 64_000_000;

/// Packed 16-byte open-addressed hash table slot.
/// - `word0`:
///   - bits `0..44`: tagged canonical seed key (42-bit seed + 2-bit shape_id)
///   - bits `44..51`: rRNA type bitmask (7 bits)
///   - bits `51..54`: kingdom bitmask (3 bits)
///   - bits `54..63`: posting count (`0..=510`, `511` = saturated)
///   - bit `63`: always `0` for occupied slots (`u64::MAX` marks empty)
/// - `word1`:
///   - bits `0..20`: LCA taxonomy node ID
///   - bits `20..34`: representative reference position (clamped to 16,383)
///   - bit `34`: representative reference strand (`0` or `1`)
///   - bits `35..64`: offset into flat `postings` vector (up to 536M postings)
#[derive(Copy, Clone, Debug)]
#[repr(C)]
pub struct SeedSlot {
    pub word0: u64,
    pub word1: u64,
}

impl SeedSlot {
    #[inline(always)]
    pub const fn empty() -> Self {
        Self {
            word0: EMPTY_SLOT,
            word1: 0,
        }
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.word0 == EMPTY_SLOT
    }

    #[inline(always)]
    pub fn key(&self) -> u64 {
        self.word0 & ((1u64 << 44) - 1)
    }

    #[inline(always)]
    pub fn rrna_type_mask(&self) -> u8 {
        ((self.word0 >> 44) & 0x7F) as u8
    }

    #[inline(always)]
    pub fn kingdom_mask(&self) -> u8 {
        ((self.word0 >> 51) & 0x07) as u8
    }

    #[inline(always)]
    pub fn posting_count_raw(&self) -> u16 {
        ((self.word0 >> 54) & 0x1FF) as u16
    }

    #[inline(always)]
    pub fn is_saturated(&self) -> bool {
        self.posting_count_raw() == SATURATED_COUNT
    }

    #[inline(always)]
    pub fn lca_tax_id(&self) -> u32 {
        (self.word1 & ((1u64 << 20) - 1)) as u32
    }

    #[inline(always)]
    pub fn rep_pos(&self) -> u16 {
        ((self.word1 >> 20) & 0x3FFF) as u16
    }

    #[inline(always)]
    pub fn rep_strand(&self) -> u8 {
        ((self.word1 >> 34) & 1) as u8
    }

    #[inline(always)]
    pub fn posting_offset(&self) -> usize {
        (self.word1 >> 35) as usize
    }

    #[inline(always)]
    fn pack(
        key: u64,
        rrna_mask: u8,
        king_mask: u8,
        count: u16,
        lca_tax_id: u32,
        rep_pos: u16,
        rep_strand: u8,
        posting_offset: u32,
    ) -> Self {
        let w0 = (key & ((1u64 << 44) - 1))
            | (((rrna_mask & 0x7F) as u64) << 44)
            | (((king_mask & 0x07) as u64) << 51)
            | (((count.min(SATURATED_COUNT)) as u64) << 54);
        let w1 = ((lca_tax_id as u64) & ((1u64 << 20) - 1))
            | (((rep_pos.min(16383)) as u64) << 20)
            | (((rep_strand & 1) as u64) << 34)
            | ((posting_offset as u64) << 35);
        Self { word0: w0, word1: w1 }
    }

    #[inline(always)]
    fn set_posting_offset(&mut self, offset: u32) {
        self.word1 = (self.word1 & ((1u64 << 35) - 1)) | ((offset as u64) << 35);
    }

    #[inline(always)]
    fn set_posting_count(&mut self, count: u16) {
        let cleared = self.word0 & !((0x1FFu64) << 54);
        self.word0 = cleared | (((count.min(SATURATED_COUNT)) as u64) << 54);
    }
}

/// Pack a `(seq_id, pos, strand)` posting into a single `u64`.
#[inline(always)]
pub fn pack_posting(seq_id: u32, pos: u32, strand: u8) -> u64 {
    (seq_id as u64) | (((pos & 0x7FFF_FFFF) as u64) << 32) | (((strand & 1) as u64) << 63)
}

#[inline(always)]
pub fn unpack_posting(p: u64) -> (u32, u32, u8) {
    let seq_id = p as u32;
    let pos = ((p >> 32) & 0x7FFF_FFFF) as u32;
    let strand = (p >> 63) as u8;
    (seq_id, pos, strand)
}

/// Metadata stored per indexed reference sequence.
#[derive(Clone, Debug)]
pub struct RefSeqMeta {
    pub accession: String,
    pub tax_id: u32,
    pub length: u32,
    pub rrna_type: RrnaType,
    pub kingdom: Kingdom,
    /// Byte offset into `packed_seqs` when reference sequences are stored.
    pub seq_byte_offset: u64,
}

/// Configuration for building an `.rrnaidx` index.
#[derive(Clone, Debug)]
pub struct IndexBuildConfig {
    pub k: u8,
    pub window: u8,
    pub spaced: bool,
    pub max_occ: u16,
    /// `None` = auto (`<= 64 Mbp`), `Some(true)` = force store, `Some(false)` = omit sequences.
    pub store_seqs: Option<bool>,
    pub max_seqs: Option<usize>,
}

impl Default for IndexBuildConfig {
    fn default() -> Self {
        Self {
            k: 18,
            window: 4,
            spaced: true,
            max_occ: 16,
            store_seqs: None,
            max_seqs: None,
        }
    }
}

/// Cache-friendly 2-probe Bloom prefilter for fast rejection of non-rRNA seeds.
pub struct BloomFilter {
    bits: Vec<u64>,
    bit_mask: u64,
}

impl BloomFilter {
    fn build(slots: &[SeedSlot], n_keys: usize) -> Option<Self> {
        if n_keys <= 32_768 {
            return None;
        }
        // Target ~10 bits per key, clamped to [1 MB, 32 MB] so it stays L3-cache-friendly
        let want_bits = (n_keys as u64).saturating_mul(10).next_power_of_two();
        let n_bits = want_bits.clamp(8 * 1024 * 1024, 256 * 1024 * 1024);
        let n_words = (n_bits / 64) as usize;
        let mut bits = vec![0u64; n_words];
        let mask = n_bits - 1;
        for s in slots {
            if !s.is_empty() {
                let h1 = hash64(s.key());
                let h2 = h1.rotate_right(32).wrapping_mul(0x9e3779b97f4a7c15);
                let b1 = h1 & mask;
                let b2 = h2 & mask;
                bits[(b1 >> 6) as usize] |= 1u64 << (b1 & 63);
                bits[(b2 >> 6) as usize] |= 1u64 << (b2 & 63);
            }
        }
        Some(Self {
            bits,
            bit_mask: mask,
        })
    }

    #[inline(always)]
    pub fn may_contain(&self, key: u64) -> bool {
        let h1 = hash64(key);
        let b1 = h1 & self.bit_mask;
        if (self.bits[(b1 >> 6) as usize] & (1u64 << (b1 & 63))) == 0 {
            return false;
        }
        let h2 = h1.rotate_right(32).wrapping_mul(0x9e3779b97f4a7c15);
        let b2 = h2 & self.bit_mask;
        (self.bits[(b2 >> 6) as usize] & (1u64 << (b2 & 63))) != 0
    }
}

/// Loaded rRNA seed index ready for concurrent read-only querying.
pub struct RrnaIndex {
    pub k: u8,
    pub window: u8,
    pub spaced: bool,
    pub max_occ: u16,
    pub store_seqs: bool,
    pub taxonomy: TaxonomyTree,
    pub seqs: Vec<RefSeqMeta>,
    pub packed_seqs: Vec<u8>,
    pub slots: Vec<SeedSlot>,
    pub table_mask: usize,
    pub n_keys: usize,
    pub postings: Vec<u64>,
    pub shapes: [SpacedShape; 2],
    pub bloom: Option<BloomFilter>,
    pub rrna_type_present_mask: u8,
}

impl RrnaIndex {
    /// Build an index from one or more reference FASTA files.
    pub fn build(paths: &[PathBuf], cfg: &IndexBuildConfig) -> io::Result<Self> {
        if !(15..=21).contains(&cfg.k) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("k must be in 15..=21, got {}", cfg.k),
            ));
        }
        let max_occ = cfg.max_occ.clamp(1, SATURATED_COUNT - 1);
        let shapes = SpacedShape::spaced_pair(cfg.k as usize);
        let mut taxonomy = TaxonomyTree::new();
        let mut seqs: Vec<RefSeqMeta> = Vec::new();
        let mut total_bases: u64 = 0;

        // First scan: determine total sequence count/bases if store_seqs is Auto, or build directly.
        // We collect metadata + seeds in Pass 1 using a dynamically resizing open-addressed table.
        let mut table_cap: usize = 1 << 18; // 262k initial slots
        let mut slots = vec![SeedSlot::empty(); table_cap];
        let mut n_keys: usize = 0;
        let mut rrna_type_present_mask: u8 = 0;

        // Tentatively buffer 2-bit sequences until total_bases exceeds AUTO_STORE_SEQS_MAX_BASES.
        let mut keeping_seqs = cfg.store_seqs.unwrap_or(true);
        let mut packed_seqs: Vec<u8> = Vec::new();

        'outer: for path in paths {
            let fname = path
                .file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_default();
            let mut reader = FastxReader::open(path)?;
            while let Some(rec) = reader.next_record()? {
                if let Some(limit) = cfg.max_seqs {
                    if seqs.len() >= limit {
                        break 'outer;
                    }
                }
                if rec.seq.len() < cfg.k as usize {
                    continue;
                }
                let header_str = rec.header_lossy();
                let (accession, lineage, rrna_type, kingdom) =
                    parse_ref_header(&header_str, &fname, rec.seq.len());
                let tax_id = if lineage.is_empty() {
                    0
                } else {
                    taxonomy.intern_lineage(&lineage)
                };
                rrna_type_present_mask |= rrna_type.bit();
                total_bases += rec.seq.len() as u64;

                if cfg.store_seqs.is_none() && keeping_seqs && total_bases > AUTO_STORE_SEQS_MAX_BASES {
                    keeping_seqs = false;
                    packed_seqs.clear();
                    packed_seqs.shrink_to_fit();
                }

                let seq_byte_offset = if keeping_seqs {
                    let off = packed_seqs.len() as u64;
                    let packed = pack_2bit(&rec.seq);
                    packed_seqs.extend_from_slice(&packed);
                    off
                } else {
                    0
                };

                seqs.push(RefSeqMeta {
                    accession,
                    tax_id,
                    length: rec.seq.len() as u32,
                    rrna_type,
                    kingdom,
                    seq_byte_offset,
                });

                let t_bit = rrna_type.bit();
                let k_bit = kingdom.bit();
                let w = cfg.window as usize;

                // Insert contiguous minimizers (shape 0), skipping low-complexity repeats
                for_each_contiguous_minimizer(&rec.seq, cfg.k as usize, w, |pos, key, strand| {
                    if is_low_complexity_kmer(key & ((1u64 << 42) - 1), cfg.k as usize) {
                        return;
                    }
                    insert_seed_pass1(
                        &mut slots,
                        &mut table_cap,
                        &mut n_keys,
                        key,
                        t_bit,
                        k_bit,
                        tax_id,
                        pos,
                        strand,
                        max_occ,
                        &taxonomy,
                    );
                });

                // Insert spaced-seed minimizers (shapes 1 & 2)
                if cfg.spaced {
                    for sh in &shapes {
                        let sw = sh.weight;
                        for_each_spaced_minimizer(&rec.seq, sh, w, |pos, key, strand| {
                            if is_low_complexity_kmer(key & ((1u64 << 42) - 1), sw) {
                                return;
                            }
                            insert_seed_pass1(
                                &mut slots,
                                &mut table_cap,
                                &mut n_keys,
                                key,
                                t_bit,
                                k_bit,
                                tax_id,
                                pos,
                                strand,
                                max_occ,
                                &taxonomy,
                            );
                        });
                    }
                }
            }
        }

        // Compute CSR offsets and allocate flat postings array.
        let mut total_postings: u64 = 0;
        let mut slot_caps: Vec<u16> = Vec::with_capacity(n_keys);
        for s in slots.iter_mut() {
            if !s.is_empty() {
                let raw_c = s.posting_count_raw();
                let cap = if raw_c >= SATURATED_COUNT {
                    max_occ
                } else {
                    raw_c.min(max_occ)
                };
                if total_postings + (cap as u64) < (1u64 << 29) {
                    s.set_posting_offset(total_postings as u32);
                    total_postings += cap as u64;
                    slot_caps.push(cap);
                } else {
                    s.set_posting_offset(0);
                    slot_caps.push(0);
                }
            }
        }
        let mut postings = vec![0u64; total_postings as usize];
        // Track written posting count per slot (compact u16 array indexed by slot position).
        let mut written = vec![0u16; slots.len()];
        let mask = slots.len() - 1;

        // Pass 2: populate postings either from in-memory packed sequences or by re-streaming FASTAs.
        if keeping_seqs {
            for (seq_idx, meta) in seqs.iter().enumerate() {
                let start = meta.seq_byte_offset as usize;
                let n_bytes = (meta.length as usize + 3) / 4;
                let seq = unpack_2bit_slice(&packed_seqs[start..start + n_bytes], 0, meta.length as usize);
                fill_postings_for_seq(
                    &seq,
                    seq_idx as u32,
                    cfg.k as usize,
                    cfg.window as usize,
                    cfg.spaced,
                    &shapes,
                    max_occ,
                    &slots,
                    mask,
                    &mut written,
                    &mut postings,
                );
            }
        } else {
            let mut seq_idx: u32 = 0;
            'outer2: for path in paths {
                let mut reader = FastxReader::open(path)?;
                while let Some(rec) = reader.next_record()? {
                    if (seq_idx as usize) >= seqs.len() {
                        break 'outer2;
                    }
                    if rec.seq.len() < cfg.k as usize {
                        continue;
                    }
                    fill_postings_for_seq(
                        &rec.seq,
                        seq_idx,
                        cfg.k as usize,
                        cfg.window as usize,
                        cfg.spaced,
                        &shapes,
                        max_occ,
                        &slots,
                        mask,
                        &mut written,
                        &mut postings,
                    );
                    seq_idx += 1;
                }
            }
        }

        // Update any truncated slots whose posting offset could not fit (only on >536M postings).
        for (i, s) in slots.iter_mut().enumerate() {
            if !s.is_empty() && written[i] == 0 && s.posting_count_raw() > 0 {
                s.set_posting_count(0);
            }
        }

        let bloom = BloomFilter::build(&slots, n_keys);
        Ok(Self {
            k: cfg.k,
            window: cfg.window,
            spaced: cfg.spaced,
            max_occ,
            store_seqs: keeping_seqs,
            taxonomy,
            seqs,
            packed_seqs,
            slots,
            table_mask: mask,
            n_keys,
            postings,
            shapes,
            bloom,
            rrna_type_present_mask,
        })
    }

    #[inline]
    pub fn has_seqs(&self) -> bool {
        self.store_seqs && !self.packed_seqs.is_empty()
    }

    /// Unpack a reference sequence slice `[start..end]` for banded verification.
    pub fn get_ref_slice(&self, seq_id: u32, start: usize, end: usize) -> Option<Vec<u8>> {
        if !self.has_seqs() {
            return None;
        }
        let meta = self.seqs.get(seq_id as usize)?;
        let len = meta.length as usize;
        let s = start.min(len);
        let e = end.min(len);
        if s >= e {
            return None;
        }
        let off = meta.seq_byte_offset as usize;
        let n_bytes = (len + 3) / 4;
        Some(unpack_2bit_slice(&self.packed_seqs[off..off + n_bytes], s, e))
    }

    /// Lookup a tagged seed key in the open-addressed table.
    #[inline(always)]
    pub fn lookup(&self, key: u64) -> Option<SeedSlot> {
        if let Some(ref bf) = self.bloom {
            if !bf.may_contain(key) {
                return None;
            }
        }
        let mut idx = (hash64(key) as usize) & self.table_mask;
        loop {
            let slot = self.slots[idx];
            if slot.is_empty() {
                return None;
            }
            if slot.key() == key {
                return Some(slot);
            }
            idx = (idx + 1) & self.table_mask;
        }
    }

    /// Return the slice of stored postings for a matched slot.
    #[inline(always)]
    pub fn slot_postings(&self, slot: SeedSlot) -> &[u64] {
        let raw = slot.posting_count_raw();
        if raw == 0 {
            return &[];
        }
        let count = if raw >= SATURATED_COUNT {
            self.max_occ as usize
        } else {
            (raw as usize).min(self.max_occ as usize)
        };
        let off = slot.posting_offset();
        let end = (off + count).min(self.postings.len());
        &self.postings[off..end]
    }

    /// Save the index to a compact binary `.rrnaidx` file.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
        w.write_all(MAGIC)?;
        w.write_all(&VERSION.to_le_bytes())?;
        w.write_all(&[
            self.k,
            self.window,
            if self.spaced { 1 } else { 0 },
            if self.store_seqs { 1 } else { 0 },
            self.rrna_type_present_mask,
        ])?;
        w.write_all(&self.max_occ.to_le_bytes())?;
        w.write_all(&(self.seqs.len() as u32).to_le_bytes())?;
        w.write_all(&(self.slots.len() as u64).to_le_bytes())?;
        w.write_all(&(self.n_keys as u64).to_le_bytes())?;
        w.write_all(&(self.postings.len() as u64).to_le_bytes())?;
        w.write_all(&(self.packed_seqs.len() as u64).to_le_bytes())?;

        self.taxonomy.write_binary(&mut w)?;

        for meta in &self.seqs {
            let ab = meta.accession.as_bytes();
            w.write_all(&(ab.len() as u16).to_le_bytes())?;
            w.write_all(ab)?;
            w.write_all(&meta.tax_id.to_le_bytes())?;
            w.write_all(&meta.length.to_le_bytes())?;
            w.write_all(&[meta.rrna_type as u8, meta.kingdom as u8])?;
            w.write_all(&meta.seq_byte_offset.to_le_bytes())?;
        }

        if !self.packed_seqs.is_empty() {
            w.write_all(&self.packed_seqs)?;
        }

        // Write slots (word0, word1 little-endian)
        let mut buf = Vec::with_capacity(64 * 1024);
        for s in &self.slots {
            buf.extend_from_slice(&s.word0.to_le_bytes());
            buf.extend_from_slice(&s.word1.to_le_bytes());
            if buf.len() >= 64 * 1024 {
                w.write_all(&buf)?;
                buf.clear();
            }
        }
        if !buf.is_empty() {
            w.write_all(&buf)?;
            buf.clear();
        }

        for &p in &self.postings {
            buf.extend_from_slice(&p.to_le_bytes());
            if buf.len() >= 64 * 1024 {
                w.write_all(&buf)?;
                buf.clear();
            }
        }
        if !buf.is_empty() {
            w.write_all(&buf)?;
        }
        w.flush()
    }

    /// Load a binary `.rrnaidx` index from disk.
    pub fn load<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let mut r = BufReader::with_capacity(256 * 1024, File::open(path)?);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .rrnaidx magic header",
            ));
        }
        let ver = read_u32(&mut r)?;
        if ver != VERSION {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported .rrnaidx version {ver}"),
            ));
        }
        let mut flags = [0u8; 5];
        r.read_exact(&mut flags)?;
        let k = flags[0];
        let window = flags[1];
        let spaced = flags[2] != 0;
        let store_seqs = flags[3] != 0;
        let rrna_type_present_mask = flags[4];

        let max_occ = read_u16(&mut r)?;
        let n_seqs = read_u32(&mut r)? as usize;
        let n_slots = read_u64(&mut r)? as usize;
        let n_keys = read_u64(&mut r)? as usize;
        let n_postings = read_u64(&mut r)? as usize;
        let packed_len = read_u64(&mut r)? as usize;

        if n_slots == 0 || !n_slots.is_power_of_two() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "corrupted slot table length in .rrnaidx",
            ));
        }

        let taxonomy = TaxonomyTree::read_binary(&mut r)?;

        let mut seqs = Vec::with_capacity(n_seqs);
        for _ in 0..n_seqs {
            let alen = read_u16(&mut r)? as usize;
            let mut ab = vec![0u8; alen];
            r.read_exact(&mut ab)?;
            let accession = String::from_utf8(ab)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            let tax_id = read_u32(&mut r)?;
            let length = read_u32(&mut r)?;
            let mut tk = [0u8; 2];
            r.read_exact(&mut tk)?;
            let seq_byte_offset = read_u64(&mut r)?;
            seqs.push(RefSeqMeta {
                accession,
                tax_id,
                length,
                rrna_type: RrnaType::from_u8(tk[0]),
                kingdom: Kingdom::from_u8(tk[1]),
                seq_byte_offset,
            });
        }

        let mut packed_seqs = vec![0u8; packed_len];
        if packed_len > 0 {
            r.read_exact(&mut packed_seqs)?;
        }

        let mut slots = Vec::with_capacity(n_slots);
        let mut raw_buf = vec![0u8; 64 * 1024];
        let mut remaining = n_slots;
        while remaining > 0 {
            let batch = remaining.min(raw_buf.len() / 16);
            let bytes = batch * 16;
            r.read_exact(&mut raw_buf[..bytes])?;
            for chunk in raw_buf[..bytes].chunks_exact(16) {
                let w0 = u64::from_le_bytes(chunk[0..8].try_into().unwrap());
                let w1 = u64::from_le_bytes(chunk[8..16].try_into().unwrap());
                slots.push(SeedSlot { word0: w0, word1: w1 });
            }
            remaining -= batch;
        }

        let mut postings = Vec::with_capacity(n_postings);
        let mut rem_p = n_postings;
        while rem_p > 0 {
            let batch = rem_p.min(raw_buf.len() / 8);
            let bytes = batch * 8;
            r.read_exact(&mut raw_buf[..bytes])?;
            for chunk in raw_buf[..bytes].chunks_exact(8) {
                postings.push(u64::from_le_bytes(chunk.try_into().unwrap()));
            }
            rem_p -= batch;
        }

        let shapes = SpacedShape::spaced_pair(k as usize);
        let bloom = BloomFilter::build(&slots, n_keys);
        Ok(Self {
            k,
            window,
            spaced,
            max_occ,
            store_seqs,
            taxonomy,
            seqs,
            packed_seqs,
            slots,
            table_mask: n_slots - 1,
            n_keys,
            postings,
            shapes,
            bloom,
            rrna_type_present_mask,
        })
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn insert_seed_pass1(
    slots: &mut Vec<SeedSlot>,
    cap: &mut usize,
    n_keys: &mut usize,
    key: u64,
    rrna_bit: u8,
    king_bit: u8,
    tax_id: u32,
    pos: usize,
    strand: u8,
    max_occ: u16,
    taxonomy: &TaxonomyTree,
) {
    // Rehash at 65% load factor
    if (*n_keys + 1) * 100 >= (*cap) * 65 {
        rehash_slots(slots, cap);
    }
    let mask = *cap - 1;
    let mut idx = (hash64(key) as usize) & mask;
    loop {
        let cur = slots[idx];
        if cur.is_empty() {
            slots[idx] = SeedSlot::pack(
                key,
                rrna_bit,
                king_bit,
                1,
                tax_id,
                pos.min(16383) as u16,
                strand,
                0,
            );
            *n_keys += 1;
            return;
        }
        if cur.key() == key {
            let new_rrna = cur.rrna_type_mask() | rrna_bit;
            let new_king = cur.kingdom_mask() | king_bit;
            let old_c = cur.posting_count_raw();
            let new_c = if old_c >= SATURATED_COUNT || old_c >= max_occ {
                SATURATED_COUNT
            } else {
                old_c + 1
            };
            let new_lca = taxonomy.lca(cur.lca_tax_id(), tax_id);
            slots[idx] = SeedSlot::pack(
                key,
                new_rrna,
                new_king,
                new_c,
                new_lca,
                cur.rep_pos(),
                cur.rep_strand(),
                0,
            );
            return;
        }
        idx = (idx + 1) & mask;
    }
}

fn rehash_slots(slots: &mut Vec<SeedSlot>, cap: &mut usize) {
    let new_cap = (*cap) * 2;
    let new_mask = new_cap - 1;
    let mut new_slots = vec![SeedSlot::empty(); new_cap];
    for s in slots.iter() {
        if !s.is_empty() {
            let mut idx = (hash64(s.key()) as usize) & new_mask;
            while !new_slots[idx].is_empty() {
                idx = (idx + 1) & new_mask;
            }
            new_slots[idx] = *s;
        }
    }
    *slots = new_slots;
    *cap = new_cap;
}

#[allow(clippy::too_many_arguments)]
fn fill_postings_for_seq(
    seq: &[u8],
    seq_id: u32,
    k: usize,
    w: usize,
    spaced: bool,
    shapes: &[SpacedShape; 2],
    max_occ: u16,
    slots: &[SeedSlot],
    mask: usize,
    written: &mut [u16],
    postings: &mut [u64],
) {
    let mut add = |pos: usize, key: u64, strand: u8| {
        let mut idx = (hash64(key) as usize) & mask;
        loop {
            let s = slots[idx];
            if s.is_empty() {
                return;
            }
            if s.key() == key {
                let cap = if s.is_saturated() {
                    max_occ
                } else {
                    s.posting_count_raw().min(max_occ)
                };
                let cur_w = written[idx];
                if cur_w < cap {
                    let off = s.posting_offset() + (cur_w as usize);
                    if off < postings.len() {
                        postings[off] = pack_posting(seq_id, pos as u32, strand);
                        written[idx] = cur_w + 1;
                    }
                }
                return;
            }
            idx = (idx + 1) & mask;
        }
    };

    for_each_contiguous_minimizer(seq, k, w, &mut add);
    if spaced {
        for sh in shapes {
            for_each_spaced_minimizer(seq, sh, w, &mut add);
        }
    }
}

fn read_u16<R: Read>(r: &mut R) -> io::Result<u16> {
    let mut b = [0u8; 2];
    r.read_exact(&mut b)?;
    Ok(u16::from_le_bytes(b))
}

fn read_u32<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}
