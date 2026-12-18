//! Flat cache-friendly sorted CSR `.pdbidx` binary index.
//!
//! Layout on disk:
//! - Fixed header (`magic`, `version`, `num_seqs`, `total_residues`, `num_shapes`, `prefix_bits`, `max_seed_freq`)
//! - Shape descriptors (`weight`, `span`, `offsets[16]`, `file_offset`, `num_entries`)
//! - Concatenated reference sequences (`seq_offsets`, `seq_data`)
//! - Reference IDs (`id_offsets`, `id_bytes`) and full headers (`title_offsets`, `title_bytes`)
//! - Per-shape CSR tables (`bucket_offsets[2^P + 1]`, `entries[num_entries]`), each sorted within
//!   its bucket by `(rem, seq_id, pos)`.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::fasta::ProteinRecord;
use crate::seeds::{split_seed_key, SpacedSeed, MAX_SEED_WEIGHT, REDUCED_AA};

const MAGIC: &[u8; 8] = b"PDBIDX01";
const FORMAT_VERSION: u32 = 1;

/// Minimum prefix bit width guaranteeing `34 - prefix_bits <= 16` (exact `u16` remainder, zero collisions).
/// Capped at 20 (1M buckets = 4 MB) so the radix directory remains L3-cache resident.
const MIN_PREFIX_BITS: u32 = 18;
const MAX_PREFIX_BITS: u32 = 20;

/// Compact 8-byte CSR posting entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(C)]
pub struct SeedEntry {
    pub seq_id: u32,
    pub pos: u16,
    pub rem: u16,
}

impl SeedEntry {
    #[inline(always)]
    fn sort_key(&self) -> u64 {
        ((self.rem as u64) << 48) | ((self.seq_id as u64) << 16) | (self.pos as u64)
    }
}

/// Metadata for a single shape CSR table stored inside `.pdbidx`.
#[derive(Debug, Clone, Copy)]
pub struct ShapeDiskInfo {
    pub shape: SpacedSeed,
    pub file_offset: u64,
    pub num_entries: u64,
}

/// In-memory reference database metadata and concatenated sequences (without the large CSR tables).
#[derive(Debug)]
pub struct PdbIndexMeta {
    pub num_seqs: u32,
    pub total_residues: u64,
    pub prefix_bits: u32,
    pub max_seed_freq: u32,
    pub shapes: Vec<ShapeDiskInfo>,
    pub seq_offsets: Vec<u64>,
    pub seq_data: Vec<u8>,
    pub id_offsets: Vec<u64>,
    pub id_bytes: Vec<u8>,
    pub title_offsets: Vec<u64>,
    pub title_bytes: Vec<u8>,
}

impl PdbIndexMeta {
    #[inline]
    pub fn seq(&self, seq_id: u32) -> &[u8] {
        let i = seq_id as usize;
        &self.seq_data[self.seq_offsets[i] as usize..self.seq_offsets[i + 1] as usize]
    }

    #[inline]
    pub fn id(&self, seq_id: u32) -> &str {
        let i = seq_id as usize;
        let slice = &self.id_bytes[self.id_offsets[i] as usize..self.id_offsets[i + 1] as usize];
        std::str::from_utf8(slice).unwrap_or_default()
    }

    #[inline]
    pub fn title(&self, seq_id: u32) -> &str {
        let i = seq_id as usize;
        let slice =
            &self.title_bytes[self.title_offsets[i] as usize..self.title_offsets[i + 1] as usize];
        std::str::from_utf8(slice).unwrap_or_default()
    }

    /// Reads the `.pdbidx` header and reference sequence tables into memory.
    pub fn open(path: &Path) -> io::Result<Self> {
        let mut r = BufReader::with_capacity(512 * 1024, File::open(path)?);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .pdbidx magic bytes",
            ));
        }
        let version = read_u32(&mut r)?;
        if version != FORMAT_VERSION {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported .pdbidx version {}", version),
            ));
        }
        let num_seqs = read_u32(&mut r)?;
        let total_residues = read_u64(&mut r)?;
        let num_shapes = read_u32(&mut r)? as usize;
        let prefix_bits = read_u32(&mut r)?;
        let max_seed_freq = read_u32(&mut r)?;

        let mut shapes = Vec::with_capacity(num_shapes);
        for _ in 0..num_shapes {
            let mut hdr = [0u8; 2 + MAX_SEED_WEIGHT];
            r.read_exact(&mut hdr)?;
            let weight = hdr[0];
            let span = hdr[1];
            let mut offsets = [0u8; MAX_SEED_WEIGHT];
            offsets.copy_from_slice(&hdr[2..]);
            let file_offset = read_u64(&mut r)?;
            let num_entries = read_u64(&mut r)?;
            shapes.push(ShapeDiskInfo {
                shape: SpacedSeed {
                    weight,
                    span,
                    offsets,
                },
                file_offset,
                num_entries,
            });
        }

        let seq_offsets = read_u64_vec(&mut r, num_seqs as usize + 1)?;
        let mut seq_data = vec![0u8; total_residues as usize];
        r.read_exact(&mut seq_data)?;

        let id_offsets = read_u64_vec(&mut r, num_seqs as usize + 1)?;
        let id_len = *id_offsets.last().unwrap_or(&0) as usize;
        let mut id_bytes = vec![0u8; id_len];
        r.read_exact(&mut id_bytes)?;

        let title_offsets = read_u64_vec(&mut r, num_seqs as usize + 1)?;
        let title_len = *title_offsets.last().unwrap_or(&0) as usize;
        let mut title_bytes = vec![0u8; title_len];
        r.read_exact(&mut title_bytes)?;

        Ok(Self {
            num_seqs,
            total_residues,
            prefix_bits,
            max_seed_freq,
            shapes,
            seq_offsets,
            seq_data,
            id_offsets,
            id_bytes,
            title_offsets,
            title_bytes,
        })
    }

    /// Loads a single shape's CSR table from disk, keeping peak search memory bounded to one shape.
    pub fn read_shape(&self, path: &Path, shape_idx: usize) -> io::Result<ShapeTable> {
        let mut f = File::open(path)?;
        let mut table = ShapeTable::empty(self.prefix_bits);
        self.read_shape_into(&mut f, shape_idx, &mut table)?;
        Ok(table)
    }

    /// Loads a single shape's CSR table from an open file handle into a reusable `ShapeTable`,
    /// avoiding repeated large allocations and zero-fill page faults across shapes.
    pub fn read_shape_into(
        &self,
        file: &mut File,
        shape_idx: usize,
        table: &mut ShapeTable,
    ) -> io::Result<()> {
        let info = self.shapes[shape_idx];
        file.seek(SeekFrom::Start(info.file_offset))?;
        let num_buckets = 1usize << self.prefix_bits;
        let num_entries = info.num_entries as usize;
        table.prefix_bits = self.prefix_bits;
        read_u32_vec_into(file, num_buckets + 1, &mut table.bucket_offsets)?;
        read_entries_into(file, num_entries, &mut table.entries)?;
        Ok(())
    }
}

/// Loaded CSR lookup table for one spaced-seed shape.
pub struct ShapeTable {
    pub prefix_bits: u32,
    pub bucket_offsets: Vec<u32>,
    pub entries: Vec<SeedEntry>,
}

impl ShapeTable {
    /// Creates an empty reusable `ShapeTable` shell.
    pub fn empty(prefix_bits: u32) -> Self {
        Self {
            prefix_bits,
            bucket_offsets: Vec::new(),
            entries: Vec::new(),
        }
    }

    /// Returns the exact slice of `SeedEntry` hits matching `key` (zero false positives).
    #[inline]
    pub fn lookup(&self, key: u64) -> &[SeedEntry] {
        let (bucket, rem) = split_seed_key(key, self.prefix_bits);
        let start = self.bucket_offsets[bucket] as usize;
        let end = self.bucket_offsets[bucket + 1] as usize;
        self.lookup_range(start, end, rem)
    }

    /// Searches a pre-fetched `[start..end)` bucket slice in `entries` for exact remainder `rem`.
    #[inline]
    pub fn lookup_range(&self, start: usize, end: usize, rem: u16) -> &[SeedEntry] {
        let slice = &self.entries[start..end];
        if slice.is_empty() {
            return slice;
        }
        // Linear scan for small buckets avoids branch misprediction; binary search handles large buckets.
        if slice.len() <= 16 {
            let mut lo = 0;
            while lo < slice.len() && slice[lo].rem < rem {
                lo += 1;
            }
            if lo == slice.len() || slice[lo].rem != rem {
                return &[];
            }
            let mut hi = lo + 1;
            while hi < slice.len() && slice[hi].rem == rem {
                hi += 1;
            }
            &slice[lo..hi]
        } else {
            let lo = slice.partition_point(|e| e.rem < rem);
            if lo == slice.len() || slice[lo].rem != rem {
                return &[];
            }
            let mut hi = lo + 1;
            while hi < slice.len() && slice[hi].rem == rem {
                hi += 1;
            }
            &slice[lo..hi]
        }
    }
}

/// Moves `keep` of the postings of one over-frequent seed to the front of `run`, in index order.
///
/// Dropping the seed instead would hide the most conserved families of a redundant database, since
/// all their seeds are frequent. Ranking by a hash of the sequence keeps the same sequences for
/// every seed of a family, so a query meets few distinct candidates, each with many seeds.
fn thin_run(run: &mut [SeedEntry], keep: usize) {
    run.select_nth_unstable_by_key(keep, |e| {
        let x = (e.seq_id as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        ((x ^ (x >> 32)).wrapping_mul(0xbf58_476d_1ce4_e5b9) >> 16, e.seq_id, e.pos)
    });
    run[..keep].sort_unstable_by_key(|e| e.sort_key());
}

/// Chooses `prefix_bits` in `[18, 22]` so average bucket occupancy stays ~2–6 entries.
fn choose_prefix_bits(total_residues: u64) -> u32 {
    let target = (total_residues / 4).max(1);
    let bits = (64 - target.leading_zeros()).saturating_sub(1);
    bits.clamp(MIN_PREFIX_BITS, MAX_PREFIX_BITS)
}

/// Builds a `.pdbidx` index file using a memory-efficient 2-pass radix CSR builder per shape.
pub fn build_index(
    records: &[ProteinRecord],
    shapes: &[SpacedSeed],
    max_seed_freq: u32,
    out_path: &Path,
) -> io::Result<(u64, u64)> {
    build_index_parallel(records, shapes, max_seed_freq, 2, out_path)
}

/// Builds a `.pdbidx` index file using `threads` worker threads for counting and bucket sorting.
pub fn build_index_parallel(
    records: &[ProteinRecord],
    shapes: &[SpacedSeed],
    max_seed_freq: u32,
    threads: usize,
    out_path: &Path,
) -> io::Result<(u64, u64)> {
    let threads = threads.max(1);
    let num_seqs = records.len() as u32;
    let total_residues: u64 = records.iter().map(|r| r.seq.len() as u64).sum();
    let prefix_bits = choose_prefix_bits(total_residues);
    let num_buckets = 1usize << prefix_bits;

    let file = File::create(out_path)?;
    let mut w = BufWriter::with_capacity(1024 * 1024, file);

    // Header
    w.write_all(MAGIC)?;
    write_u32(&mut w, FORMAT_VERSION)?;
    write_u32(&mut w, num_seqs)?;
    write_u64(&mut w, total_residues)?;
    write_u32(&mut w, shapes.len() as u32)?;
    write_u32(&mut w, prefix_bits)?;
    write_u32(&mut w, max_seed_freq)?;

    // Placeholder shape descriptors (patched after writing each shape block)
    let shape_desc_start = w.stream_position()?;
    for shape in shapes {
        w.write_all(&[shape.weight, shape.span])?;
        w.write_all(&shape.offsets)?;
        write_u64(&mut w, 0)?; // file_offset placeholder
        write_u64(&mut w, 0)?; // num_entries placeholder
    }

    // Sequence offsets & concatenated raw AA bytes
    let mut seq_offsets = Vec::with_capacity(records.len() + 1);
    let mut acc = 0u64;
    seq_offsets.push(0);
    for rec in records {
        acc += rec.seq.len() as u64;
        seq_offsets.push(acc);
    }
    write_u64_slice(&mut w, &seq_offsets)?;
    for rec in records {
        w.write_all(&rec.seq)?;
    }

    // Sequence IDs
    let mut id_offsets = Vec::with_capacity(records.len() + 1);
    let mut id_acc = 0u64;
    id_offsets.push(0);
    for rec in records {
        id_acc += rec.id.len() as u64;
        id_offsets.push(id_acc);
    }
    write_u64_slice(&mut w, &id_offsets)?;
    for rec in records {
        w.write_all(rec.id.as_bytes())?;
    }

    // Sequence full headers (`stitle`)
    let mut title_offsets = Vec::with_capacity(records.len() + 1);
    let mut title_acc = 0u64;
    title_offsets.push(0);
    for rec in records {
        title_acc += rec.title.len() as u64;
        title_offsets.push(title_acc);
    }
    write_u64_slice(&mut w, &title_offsets)?;
    for rec in records {
        w.write_all(rec.title.as_bytes())?;
    }

    // Precompute reduced sequences once in a flat buffer (1 byte per residue).
    let mut reduced_data = Vec::with_capacity(total_residues as usize);
    for rec in records {
        for &aa in &rec.seq {
            reduced_data.push(REDUCED_AA[aa as usize]);
        }
    }

    // Build and write one shape CSR table at a time using a cache-friendly 256-super-bucket
    // parallel radix pipeline (single seed extraction pass + L2-resident fine scatter/sort/compact).
    const SUPER_BITS: u32 = 8;
    const NUM_SUPER: usize = 1 << SUPER_BITS;
    let fine_bits = prefix_bits - SUPER_BITS;
    let num_fine = 1usize << fine_bits;
    let fine_mask = num_fine - 1;
    let freq_cap = if max_seed_freq == 0 {
        usize::MAX
    } else {
        max_seed_freq as usize
    };

    #[derive(Clone, Copy)]
    struct RawSeed {
        seq_id: u32,
        pos: u16,
        rem: u16,
        fine_bucket: u16,
    }

    let mut shape_infos = Vec::with_capacity(shapes.len());
    let mut total_indexed_seeds = 0u64;
    let n_rec = records.len();
    let mut bucket_offsets = vec![0u32; num_buckets + 1];

    for shape in shapes {
        let span = shape.span as usize;
        let shape_copy = *shape;
        let active_threads = if n_rec >= 256 { threads } else { 1 };
        let est_per_sb = ((total_residues as usize) / (active_threads * NUM_SUPER)).max(16);

        // Pass 1 (parallel): extract seeds once into 256 L1-resident super-bucket buffers per thread.
        let mut per_thread_sbs: Vec<Vec<Vec<RawSeed>>> = if active_threads > 1 {
            let chunk = (n_rec + active_threads - 1) / active_threads;
            std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(active_threads);
                let red_ref = &reduced_data;
                let off_ref = &seq_offsets;
                for t in 0..active_threads {
                    let lo = t * chunk;
                    if lo >= n_rec {
                        break;
                    }
                    let hi = (lo + chunk).min(n_rec);
                    handles.push(s.spawn(move || {
                        let mut sbs: Vec<Vec<RawSeed>> = (0..NUM_SUPER)
                            .map(|_| Vec::with_capacity(est_per_sb))
                            .collect();
                        for seq_idx in lo..hi {
                            let s0 = off_ref[seq_idx] as usize;
                            let s1 = off_ref[seq_idx + 1] as usize;
                            let red = &red_ref[s0..s1];
                            if red.len() < span {
                                continue;
                            }
                            let max_pos = (red.len() - span).min(u16::MAX as usize);
                            let sid = seq_idx as u32;
                            for pos in 0..=max_pos {
                                if let Some(key) = shape_copy.extract(red, pos) {
                                    let (bucket, rem) = split_seed_key(key, prefix_bits);
                                    let sb = bucket >> fine_bits;
                                    let fb = (bucket & fine_mask) as u16;
                                    sbs[sb].push(RawSeed {
                                        seq_id: sid,
                                        pos: pos as u16,
                                        rem,
                                        fine_bucket: fb,
                                    });
                                }
                            }
                        }
                        sbs
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            })
        } else {
            let mut sbs: Vec<Vec<RawSeed>> = (0..NUM_SUPER)
                .map(|_| Vec::with_capacity(est_per_sb))
                .collect();
            for seq_idx in 0..n_rec {
                let s0 = seq_offsets[seq_idx] as usize;
                let s1 = seq_offsets[seq_idx + 1] as usize;
                let red = &reduced_data[s0..s1];
                if red.len() < span {
                    continue;
                }
                let max_pos = (red.len() - span).min(u16::MAX as usize);
                let sid = seq_idx as u32;
                for pos in 0..=max_pos {
                    if let Some(key) = shape_copy.extract(red, pos) {
                        let (bucket, rem) = split_seed_key(key, prefix_bits);
                        let sb = bucket >> fine_bits;
                        let fb = (bucket & fine_mask) as u16;
                        sbs[sb].push(RawSeed {
                            seq_id: sid,
                            pos: pos as u16,
                            rem,
                            fine_bucket: fb,
                        });
                    }
                }
            }
            vec![sbs]
        };

        // Regroup by super-bucket so workers can drop raw staging buffers as they finish each super-bucket.
        let mut sb_inputs: Vec<Vec<Vec<RawSeed>>> = (0..NUM_SUPER)
            .map(|_| Vec::with_capacity(per_thread_sbs.len()))
            .collect();
        for mut tsbs in per_thread_sbs.drain(..) {
            for sb in (0..NUM_SUPER).rev() {
                sb_inputs[sb].push(tsbs.pop().unwrap());
            }
        }
        // Restore thread order (not required for correctness because every fine bucket is sorted,
        // but keeps scatter order deterministic before sorting).
        for inputs in &mut sb_inputs {
            inputs.reverse();
        }

        // Pass 2 (parallel): L2-resident fine counting, scatter, sort, and frequency compaction per super-bucket.
        let process_sb = |inputs: Vec<Vec<RawSeed>>,
                          counts: &mut Vec<u32>,
                          cursor: &mut Vec<u32>|
         -> (Vec<SeedEntry>, Vec<u32>) {
            let total_sb: usize = inputs.iter().map(|v| v.len()).sum();
            let mut local_off = vec![0u32; num_fine + 1];
            if total_sb == 0 {
                return (Vec::new(), local_off);
            }
            counts.fill(0);
            for part in &inputs {
                for r in part {
                    counts[r.fine_bucket as usize] += 1;
                }
            }
            let mut run = 0u32;
            for fb in 0..num_fine {
                local_off[fb] = run;
                cursor[fb] = run;
                run += counts[fb];
            }
            local_off[num_fine] = run;

            let mut entries = vec![
                SeedEntry {
                    seq_id: 0,
                    pos: 0,
                    rem: 0,
                };
                total_sb
            ];
            for part in inputs {
                for r in part {
                    let fb = r.fine_bucket as usize;
                    let idx = cursor[fb] as usize;
                    cursor[fb] += 1;
                    entries[idx] = SeedEntry {
                        seq_id: r.seq_id,
                        pos: r.pos,
                        rem: r.rem,
                    };
                }
            }

            // Sort each fine bucket by (rem, seq_id, pos) and thin runs > freq_cap in-place.
            let mut write_idx = 0usize;
            for fb in 0..num_fine {
                let f0 = local_off[fb] as usize;
                let f1 = local_off[fb + 1] as usize;
                local_off[fb] = write_idx as u32;
                let len = f1 - f0;
                if len == 0 {
                    continue;
                }
                if len > 1 {
                    entries[f0..f1].sort_unstable_by_key(|e| e.sort_key());
                }
                let mut i = f0;
                while i < f1 {
                    let rem_val = entries[i].rem;
                    let mut j = i + 1;
                    while j < f1 && entries[j].rem == rem_val {
                        j += 1;
                    }
                    let run_len = j - i;
                    let keep = run_len.min(freq_cap);
                    if keep < run_len {
                        thin_run(&mut entries[i..j], keep);
                    }
                    if write_idx != i {
                        entries.copy_within(i..i + keep, write_idx);
                    }
                    write_idx += keep;
                    i = j;
                }
            }
            local_off[num_fine] = write_idx as u32;
            entries.truncate(write_idx);
            (entries, local_off)
        };

        let mut sb_outputs: Vec<(Vec<SeedEntry>, Vec<u32>)> = (0..NUM_SUPER)
            .map(|_| (Vec::new(), Vec::new()))
            .collect();

        if active_threads > 1 {
            let next_sb = AtomicUsize::new(0);
            let sb_in_slots: Vec<std::sync::Mutex<Vec<Vec<RawSeed>>>> =
                sb_inputs.into_iter().map(std::sync::Mutex::new).collect();
            let thread_out: Vec<Vec<(usize, Vec<SeedEntry>, Vec<u32>)>> = std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(active_threads);
                for _ in 0..active_threads {
                    let next_ref = &next_sb;
                    let in_ref = &sb_in_slots;
                    handles.push(s.spawn(move || {
                        let mut counts = vec![0u32; num_fine];
                        let mut cursor = vec![0u32; num_fine];
                        let mut local = Vec::new();
                        loop {
                            let sb = next_ref.fetch_add(1, Ordering::Relaxed);
                            if sb >= NUM_SUPER {
                                break;
                            }
                            let inputs = std::mem::take(&mut *in_ref[sb].lock().unwrap());
                            let (entries, loff) = process_sb(inputs, &mut counts, &mut cursor);
                            local.push((sb, entries, loff));
                        }
                        local
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            for part in thread_out {
                for (sb, entries, loff) in part {
                    sb_outputs[sb] = (entries, loff);
                }
            }
        } else {
            let mut counts = vec![0u32; num_fine];
            let mut cursor = vec![0u32; num_fine];
            for (sb, inputs) in sb_inputs.into_iter().enumerate() {
                sb_outputs[sb] = process_sb(inputs, &mut counts, &mut cursor);
            }
        }

        // Assemble global bucket_offsets and stream compacted super-buckets straight to disk.
        let mut running = 0u64;
        for sb in 0..NUM_SUPER {
            let base_b = sb << fine_bits;
            let (ref entries, ref loff) = sb_outputs[sb];
            let base_off = running as u32;
            for fb in 0..num_fine {
                bucket_offsets[base_b + fb] = base_off + loff[fb];
            }
            running += entries.len() as u64;
            assert!(
                running <= u32::MAX as u64,
                "single shape exceeds u32::MAX seed entries"
            );
        }
        bucket_offsets[num_buckets] = running as u32;

        let file_offset = w.stream_position()?;
        write_u32_slice(&mut w, &bucket_offsets)?;
        for (entries, _) in &sb_outputs {
            if !entries.is_empty() {
                write_entries(&mut w, entries)?;
            }
        }
        total_indexed_seeds += running;
        shape_infos.push((file_offset, running));
    }

    // Patch shape offsets and entry counts in the header.
    let end_pos = w.stream_position()?;
    w.seek(SeekFrom::Start(shape_desc_start))?;
    for (idx, shape) in shapes.iter().enumerate() {
        let (file_offset, num_entries) = shape_infos[idx];
        w.write_all(&[shape.weight, shape.span])?;
        w.write_all(&shape.offsets)?;
        write_u64(&mut w, file_offset)?;
        write_u64(&mut w, num_entries)?;
    }
    w.seek(SeekFrom::Start(end_pos))?;
    w.flush()?;

    Ok((total_residues, total_indexed_seeds))
}

#[inline]
fn write_u32<W: Write>(w: &mut W, v: u32) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

#[inline]
fn write_u64<W: Write>(w: &mut W, v: u64) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

#[inline]
fn read_u32<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

#[inline]
fn read_u64<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn write_u32_slice<W: Write>(w: &mut W, data: &[u32]) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, data.len() * std::mem::size_of::<u32>())
        };
        return w.write_all(bytes);
    }
    #[cfg(not(target_endian = "little"))]
    {
        let mut buf = Vec::with_capacity(65536);
        for chunk in data.chunks(16384) {
            buf.clear();
            for &v in chunk {
                buf.extend_from_slice(&v.to_le_bytes());
            }
            w.write_all(&buf)?;
        }
        Ok(())
    }
}

fn write_u64_slice<W: Write>(w: &mut W, data: &[u64]) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, data.len() * std::mem::size_of::<u64>())
        };
        return w.write_all(bytes);
    }
    #[cfg(not(target_endian = "little"))]
    {
        let mut buf = Vec::with_capacity(65536);
        for chunk in data.chunks(8192) {
            buf.clear();
            for &v in chunk {
                buf.extend_from_slice(&v.to_le_bytes());
            }
            w.write_all(&buf)?;
        }
        Ok(())
    }
}

fn read_u32_vec_into<R: Read>(r: &mut R, len: usize, out: &mut Vec<u32>) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        if out.len() < len {
            out.resize(len, 0);
        } else {
            out.truncate(len);
        }
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut u8, len * std::mem::size_of::<u32>())
        };
        return r.read_exact(bytes);
    }
    #[cfg(not(target_endian = "little"))]
    {
        let mut bytes = vec![0u8; len * 4];
        r.read_exact(&mut bytes)?;
        out.clear();
        out.reserve(len);
        for c in bytes.chunks_exact(4) {
            out.push(u32::from_le_bytes([c[0], c[1], c[2], c[3]]));
        }
        Ok(())
    }
}

fn read_u64_vec<R: Read>(r: &mut R, len: usize) -> io::Result<Vec<u64>> {
    #[cfg(target_endian = "little")]
    {
        let mut out = vec![0u64; len];
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut u8, len * std::mem::size_of::<u64>())
        };
        r.read_exact(bytes)?;
        return Ok(out);
    }
    #[cfg(not(target_endian = "little"))]
    {
        let mut bytes = vec![0u8; len * 8];
        r.read_exact(&mut bytes)?;
        let mut out = Vec::with_capacity(len);
        for c in bytes.chunks_exact(8) {
            out.push(u64::from_le_bytes([
                c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7],
            ]));
        }
        Ok(out)
    }
}

fn write_entries<W: Write>(w: &mut W, entries: &[SeedEntry]) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        const _: () = assert!(std::mem::size_of::<SeedEntry>() == 8);
        let bytes = unsafe {
            std::slice::from_raw_parts(entries.as_ptr() as *const u8, entries.len() * 8)
        };
        return w.write_all(bytes);
    }
    #[cfg(not(target_endian = "little"))]
    {
        let mut buf = Vec::with_capacity(65536);
        for chunk in entries.chunks(8192) {
            buf.clear();
            for e in chunk {
                buf.extend_from_slice(&e.seq_id.to_le_bytes());
                buf.extend_from_slice(&e.pos.to_le_bytes());
                buf.extend_from_slice(&e.rem.to_le_bytes());
            }
            w.write_all(&buf)?;
        }
        Ok(())
    }
}

fn read_entries_into<R: Read>(r: &mut R, len: usize, out: &mut Vec<SeedEntry>) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        const _: () = assert!(std::mem::size_of::<SeedEntry>() == 8);
        if out.len() < len {
            out.resize(
                len,
                SeedEntry {
                    seq_id: 0,
                    pos: 0,
                    rem: 0,
                },
            );
        } else {
            out.truncate(len);
        }
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut u8, len * 8)
        };
        return r.read_exact(bytes);
    }
    #[cfg(not(target_endian = "little"))]
    {
        out.clear();
        out.reserve(len);
        let mut buf = vec![0u8; 65536];
        let mut remaining = len;
        while remaining > 0 {
            let take = remaining.min(8192);
            let nbytes = take * 8;
            r.read_exact(&mut buf[..nbytes])?;
            for c in buf[..nbytes].chunks_exact(8) {
                out.push(SeedEntry {
                    seq_id: u32::from_le_bytes([c[0], c[1], c[2], c[3]]),
                    pos: u16::from_le_bytes([c[4], c[5]]),
                    rem: u16::from_le_bytes([c[6], c[7]]),
                });
            }
            remaining -= take;
        }
        Ok(())
    }
}
