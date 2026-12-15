//! Compact binary `.sqi` k-mer index supporting fast parallel partitioned construction,
//! repeat-kmer capping, bulk save/load, and O(1) prefix-bucket lookup.

use crate::io::{extract_cds_with_contigs_from_assembly_gff, FastaReader, FastaRecord};
use crate::kmer::{extract_minimizers, gc_fraction, Minimizer, MinimizerScratch};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::thread;

const SQI_MAGIC: &[u8; 8] = b"SQI1\0\0\0\0";
const SQI_VERSION: u32 = 2;
const NUM_SHARDS: usize = 64;
const SHARD_SHIFT: u32 = 58; // Top 6 bits of 64-bit bijective hash select shard 0..64.
const MULTI_FLAG: u64 = 1u64 << 63;
const MULTI_OFFSET_MASK: u64 = (1u64 << 38) - 1;

/// Packs `(tx_id, pos, is_rc)` into a 63-bit posting (`bit 63 == 0`).
#[inline]
pub fn pack_posting(tx_id: u32, pos: u32, is_rc: bool) -> u64 {
    debug_assert!(tx_id < (1u32 << 31));
    debug_assert!(pos < (1u32 << 31));
    ((tx_id as u64) << 32) | ((pos as u64) << 1) | (is_rc as u64)
}

/// Unpacks a posting into `(tx_id, pos, is_rc)`.
#[inline]
pub fn unpack_posting(p: u64) -> (u32, u32, bool) {
    let tx_id = ((p >> 32) & 0x7fff_ffff) as u32;
    let pos = ((p & 0xffff_ffff) >> 1) as u32;
    let is_rc = (p & 1) != 0;
    (tx_id, pos, is_rc)
}

/// Packs a multi-posting slice `(offset, len)` into a `payload` with `bit 63 == 1`.
#[inline]
fn pack_multi(offset: u64, len: u32) -> u64 {
    MULTI_FLAG | ((len as u64) << 38) | (offset & MULTI_OFFSET_MASK)
}

/// Index entry associating a bijective k-mer hash with either an inline posting or a posting slice.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IndexEntry {
    pub hash: u64,
    pub payload: u64,
}

/// Configuration for building a `.sqi` transcript index.
#[derive(Clone, Debug)]
pub struct IndexConfig {
    pub k: usize,
    pub w: usize,
    pub max_occ: u32,
    pub threads: usize,
}

impl Default for IndexConfig {
    fn default() -> Self {
        Self {
            k: 31,
            w: 5,
            max_occ: 200,
            threads: 2,
        }
    }
}

/// Summary statistics returned by index construction.
#[derive(Clone, Debug)]
pub struct IndexBuildStats {
    pub n_transcripts: usize,
    pub total_bases: u64,
    pub n_unique_kmers: usize,
    pub n_inline_kmers: usize,
    pub n_multi_kmers: usize,
    pub n_postings: usize,
    pub n_capped_kmers: u64,
    pub prefix_bits: u32,
}

/// In-memory representation of a `.sqi` transcript k-mer index.
pub struct SqiIndex {
    pub k: usize,
    pub w: usize,
    pub max_occ: u32,
    pub prefix_bits: u32,
    pub n_capped_kmers: u64,
    pub tx_names: Vec<String>,
    pub tx_contigs: Vec<String>,
    pub tx_lengths: Vec<u32>,
    pub tx_gc: Vec<f32>,
    pub bucket_offsets: Vec<u32>,
    pub entries: Vec<IndexEntry>,
    pub postings: Vec<u64>,
}

/// Result of looking up a canonical k-mer hash in the index.
pub enum PostingHit<'a> {
    Single(u64),
    Slice(&'a [u64]),
}

impl SqiIndex {
    #[inline(always)]
    fn decode_payload(&self, payload: u64) -> PostingHit<'_> {
        if (payload & MULTI_FLAG) == 0 {
            PostingHit::Single(payload)
        } else {
            let off = (payload & MULTI_OFFSET_MASK) as usize;
            let len = ((payload & !MULTI_FLAG) >> 38) as usize;
            PostingHit::Slice(&self.postings[off..off + len])
        }
    }

    /// Looks up a bijective k-mer hash in O(1) expected time via the prefix directory.
    #[inline]
    pub fn lookup(&self, hash: u64) -> Option<PostingHit<'_>> {
        if self.entries.is_empty() {
            return None;
        }
        let shift = 64 - self.prefix_bits;
        let bucket = (hash >> shift) as usize;
        let start = self.bucket_offsets[bucket] as usize;
        let end = self.bucket_offsets[bucket + 1] as usize;
        let slice = &self.entries[start..end];
        // Buckets average 3-6 entries, so linear scan stays in one cache line; binary search handles larger buckets.
        if slice.len() <= 16 {
            for e in slice {
                if e.hash >= hash {
                    if e.hash == hash {
                        return Some(self.decode_payload(e.payload));
                    }
                    return None;
                }
            }
            None
        } else {
            let idx = slice.binary_search_by_key(&hash, |e| e.hash).ok()?;
            Some(self.decode_payload(slice[idx].payload))
        }
    }

    /// Number of indexed transcripts.
    #[inline]
    pub fn num_transcripts(&self) -> usize {
        self.tx_names.len()
    }

    /// Builds a `.sqi` index from a transcript/CDS FASTA file (plain or `.gz`), or from an
    /// assembly FASTA paired with a GFF3 annotation when `gff_path` is provided.
    pub fn build_from_fasta<P: AsRef<Path>>(
        fasta_path: P,
        gff_path: Option<&Path>,
        feature_type: &str,
        cfg: &IndexConfig,
    ) -> Result<(Self, IndexBuildStats), String> {
        if !(21..=31).contains(&cfg.k) {
            return Err(format!("k must be in 21..=31, got {}", cfg.k));
        }
        if cfg.w == 0 || cfg.w > 31 {
            return Err(format!("minimizer window w must be in 1..=31, got {}", cfg.w));
        }

        let (records, contigs): (Vec<FastaRecord>, Vec<String>) = if let Some(gff) = gff_path {
            extract_cds_with_contigs_from_assembly_gff(fasta_path.as_ref(), gff, feature_type)?
                .into_iter()
                .unzip()
        } else {
            let mut reader = FastaReader::open(fasta_path.as_ref())?;
            let mut recs = Vec::with_capacity(16384);
            while let Some(rec) = reader.next_record()? {
                recs.push(rec);
            }
            let empty_contigs = vec![String::new(); recs.len()];
            (recs, empty_contigs)
        };

        Self::build_from_records_with_contigs(records, contigs, cfg)
    }

    /// Builds a `.sqi` index directly from in-memory transcript records.
    pub fn build_from_records(
        records: Vec<FastaRecord>,
        cfg: &IndexConfig,
    ) -> Result<(Self, IndexBuildStats), String> {
        let contigs = vec![String::new(); records.len()];
        Self::build_from_records_with_contigs(records, contigs, cfg)
    }

    /// Builds a `.sqi` index directly from in-memory transcript records paired with optional source contigs.
    pub fn build_from_records_with_contigs(
        records: Vec<FastaRecord>,
        tx_contigs: Vec<String>,
        cfg: &IndexConfig,
    ) -> Result<(Self, IndexBuildStats), String> {
        if tx_contigs.len() != records.len() {
            return Err(format!(
                "Contig metadata count ({}) does not match transcript count ({})",
                tx_contigs.len(),
                records.len()
            ));
        }
        if !(21..=31).contains(&cfg.k) {
            return Err(format!("k must be in 21..=31, got {}", cfg.k));
        }
        if records.is_empty() {
            return Err("No transcript records found to index".to_string());
        }
        if records.len() >= (1usize << 31) {
            return Err("Transcript count exceeds 31-bit index limit".to_string());
        }

        let n_tx = records.len();
        let mut tx_names = Vec::with_capacity(n_tx);
        let mut tx_lengths = Vec::with_capacity(n_tx);
        let mut tx_gc = Vec::with_capacity(n_tx);
        let mut seen_names = crate::io::fx_hashmap_with_capacity::<&str, usize>(n_tx);
        let mut total_bases = 0u64;

        for (i, rec) in records.iter().enumerate() {
            if let Some(prev) = seen_names.insert(rec.name.as_str(), i) {
                return Err(format!(
                    "Duplicate transcript name '{}' at records {} and {}",
                    rec.name,
                    prev + 1,
                    i + 1
                ));
            }
            tx_names.push(rec.name.clone());
            tx_lengths.push(rec.seq.len() as u32);
            tx_gc.push(gc_fraction(&rec.seq));
            total_bases += rec.seq.len() as u64;
        }

        let threads = cfg.threads.max(1);
        let k = cfg.k;
        let w = cfg.w.max(1);
        let max_occ = if cfg.max_occ == 0 { u32::MAX } else { cfg.max_occ };

        // Step 1: Extract minimizers in parallel into 64 hash-partitioned shards.
        let mut shards: Vec<Vec<(u64, u64)>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
        let chunk_size = (n_tx / threads).max(1);

        let per_thread_shards: Vec<Vec<Vec<(u64, u64)>>> = thread::scope(|scope| {
            let mut handles = Vec::new();
            for t in 0..threads {
                let start = t * chunk_size;
                if start >= n_tx {
                    break;
                }
                let end = if t + 1 == threads {
                    n_tx
                } else {
                    ((t + 1) * chunk_size).min(n_tx)
                };
                let slice = &records[start..end];
                handles.push(scope.spawn(move || {
                    let mut local: Vec<Vec<(u64, u64)>> =
                        (0..NUM_SHARDS).map(|_| Vec::new()).collect();
                    let mut scratch = MinimizerScratch::new();
                    let mut mins: Vec<Minimizer> = Vec::with_capacity(512);
                    for (offset, rec) in slice.iter().enumerate() {
                        let tx_id = (start + offset) as u32;
                        extract_minimizers(&rec.seq, k, w, &mut scratch, &mut mins);
                        for m in &mins {
                            let shard_id = (m.hash >> SHARD_SHIFT) as usize;
                            let posting = pack_posting(tx_id, m.pos, m.is_rc);
                            local[shard_id].push((m.hash, posting));
                        }
                    }
                    local
                }));
            }
            handles
                .into_iter()
                .map(|h| h.join().expect("index extraction worker panicked"))
                .collect()
        });

        drop(records);

        for mut local in per_thread_shards {
            for s in 0..NUM_SHARDS {
                let src = std::mem::take(&mut local[s]);
                if shards[s].is_empty() {
                    shards[s] = src;
                } else {
                    shards[s].extend(src);
                }
            }
        }

        // Step 2: Sort and compact each shard in parallel (deterministic order across threads).
        struct CompactShard {
            entries: Vec<IndexEntry>,
            postings: Vec<u64>,
            n_inline: usize,
            n_multi: usize,
            n_capped: u64,
        }

        let shard_chunks = NUM_SHARDS.div_ceil(threads);
        let mut shard_slots: Vec<Option<Vec<(u64, u64)>>> = shards.into_iter().map(Some).collect();
        let mut compacted: Vec<Option<CompactShard>> = (0..NUM_SHARDS).map(|_| None).collect();

        thread::scope(|scope| {
            let mut handles = Vec::new();
            for t in 0..threads {
                let s_start = t * shard_chunks;
                if s_start >= NUM_SHARDS {
                    break;
                }
                let s_end = ((t + 1) * shard_chunks).min(NUM_SHARDS);
                let mut my_shards = Vec::with_capacity(s_end - s_start);
                for s in s_start..s_end {
                    my_shards.push((s, shard_slots[s].take().unwrap()));
                }
                handles.push(scope.spawn(move || {
                    let mut out = Vec::with_capacity(my_shards.len());
                    for (s_idx, mut pairs) in my_shards {
                        pairs.sort_unstable_by_key(|&(h, p)| (h, p));
                        pairs.dedup();

                        let mut entries = Vec::with_capacity(pairs.len());
                        let mut postings = Vec::new();
                        let mut n_inline = 0usize;
                        let mut n_multi = 0usize;
                        let mut n_capped = 0u64;

                        let mut i = 0;
                        while i < pairs.len() {
                            let h = pairs[i].0;
                            let mut j = i + 1;
                            while j < pairs.len() && pairs[j].0 == h {
                                j += 1;
                            }
                            let count = j - i;
                            if count > max_occ as usize {
                                n_capped += 1;
                            } else if count == 1 {
                                entries.push(IndexEntry {
                                    hash: h,
                                    payload: pairs[i].1,
                                });
                                n_inline += 1;
                            } else {
                                let off = postings.len() as u64;
                                for &(_, p) in &pairs[i..j] {
                                    postings.push(p);
                                }
                                entries.push(IndexEntry {
                                    hash: h,
                                    payload: pack_multi(off, count as u32),
                                });
                                n_multi += 1;
                            }
                            i = j;
                        }
                        drop(pairs);
                        out.push((
                            s_idx,
                            CompactShard {
                                entries,
                                postings,
                                n_inline,
                                n_multi,
                                n_capped,
                            },
                        ));
                    }
                    out
                }));
            }
            for h in handles {
                for (s_idx, cs) in h.join().expect("index sort worker panicked") {
                    compacted[s_idx] = Some(cs);
                }
            }
        });

        // Step 3: Concatenate compacted shards into flat global arrays and build prefix directory.
        let total_entries: usize = compacted
            .iter()
            .map(|c| c.as_ref().unwrap().entries.len())
            .sum();
        let total_postings: usize = compacted
            .iter()
            .map(|c| c.as_ref().unwrap().postings.len())
            .sum();

        if total_entries > u32::MAX as usize {
            return Err("Total unique k-mers exceed 32-bit bucket directory capacity".to_string());
        }

        let mut entries = Vec::with_capacity(total_entries);
        let mut postings = Vec::with_capacity(total_postings);
        let mut n_inline_kmers = 0usize;
        let mut n_multi_kmers = 0usize;
        let mut n_capped_kmers = 0u64;

        for slot in compacted {
            let cs = slot.unwrap();
            let posting_base = postings.len() as u64;
            postings.extend_from_slice(&cs.postings);
            for mut e in cs.entries {
                if (e.payload & MULTI_FLAG) != 0 {
                    let local_off = e.payload & MULTI_OFFSET_MASK;
                    let len = ((e.payload & !MULTI_FLAG) >> 38) as u32;
                    e.payload = pack_multi(posting_base + local_off, len);
                }
                entries.push(e);
            }
            n_inline_kmers += cs.n_inline;
            n_multi_kmers += cs.n_multi;
            n_capped_kmers += cs.n_capped;
        }

        // Choose prefix directory bit width so each bucket averages ~4 entries (clamped to 10..=22 bits).
        let target_buckets = (total_entries / 4).max(1024);
        let prefix_bits = (usize::BITS - (target_buckets - 1).leading_zeros()).clamp(10, 22);
        let n_buckets = 1usize << prefix_bits;
        let shift = 64 - prefix_bits;

        let mut bucket_offsets = vec![0u32; n_buckets + 1];
        for e in &entries {
            let b = (e.hash >> shift) as usize;
            bucket_offsets[b + 1] += 1;
        }
        for b in 0..n_buckets {
            bucket_offsets[b + 1] += bucket_offsets[b];
        }

        let stats = IndexBuildStats {
            n_transcripts: n_tx,
            total_bases,
            n_unique_kmers: entries.len(),
            n_inline_kmers,
            n_multi_kmers,
            n_postings: postings.len(),
            n_capped_kmers,
            prefix_bits,
        };

        let index = Self {
            k,
            w,
            max_occ,
            prefix_bits,
            n_capped_kmers,
            tx_names,
            tx_contigs,
            tx_lengths,
            tx_gc,
            bucket_offsets,
            entries,
            postings,
        };
        Ok((index, stats))
    }

    /// Serializes the index to a compact little-endian `.sqi` binary file.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        let p = path.as_ref();
        if let Some(parent) = p.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)
                    .map_err(|e| format!("Cannot create directory {}: {e}", parent.display()))?;
            }
        }
        let file =
            File::create(p).map_err(|e| format!("Cannot create index {}: {e}", p.display()))?;
        let mut w = BufWriter::with_capacity(512 * 1024, file);

        let write_err = |e: std::io::Error| format!("Index write error: {e}");
        w.write_all(SQI_MAGIC).map_err(write_err)?;
        w.write_all(&SQI_VERSION.to_le_bytes()).map_err(write_err)?;
        w.write_all(&(self.k as u32).to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&(self.w as u32).to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&self.max_occ.to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&self.prefix_bits.to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&(self.tx_names.len() as u32).to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&(self.entries.len() as u64).to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&(self.postings.len() as u64).to_le_bytes())
            .map_err(write_err)?;
        w.write_all(&self.n_capped_kmers.to_le_bytes())
            .map_err(write_err)?;

        // Transcript metadata: lengths, GC fractions, and length-prefixed names.
        for &len in &self.tx_lengths {
            w.write_all(&len.to_le_bytes()).map_err(write_err)?;
        }
        for &gc in &self.tx_gc {
            w.write_all(&gc.to_le_bytes()).map_err(write_err)?;
        }
        for name in &self.tx_names {
            let bytes = name.as_bytes();
            w.write_all(&(bytes.len() as u32).to_le_bytes())
                .map_err(write_err)?;
            w.write_all(bytes).map_err(write_err)?;
        }
        for i in 0..self.tx_names.len() {
            let contig = self.tx_contigs.get(i).map(|s| s.as_str()).unwrap_or("");
            let bytes = contig.as_bytes();
            w.write_all(&(bytes.len() as u32).to_le_bytes())
                .map_err(write_err)?;
            w.write_all(bytes).map_err(write_err)?;
        }

        // Bulk-write flat arrays (little-endian native on x86_64/aarch64; portable fallback otherwise).
        write_u32_slice(&mut w, &self.bucket_offsets).map_err(write_err)?;
        write_entries_slice(&mut w, &self.entries).map_err(write_err)?;
        write_u64_slice(&mut w, &self.postings).map_err(write_err)?;
        w.flush().map_err(write_err)?;
        Ok(())
    }

    /// Loads a `.sqi` binary index from disk.
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let p = path.as_ref();
        let file = File::open(p).map_err(|e| format!("Cannot open index {}: {e}", p.display()))?;
        let mut r = BufReader::with_capacity(512 * 1024, file);
        let read_err = |e: std::io::Error| format!("Index read error in {}: {e}", p.display());

        let mut magic = [0u8; 8];
        r.read_exact(&mut magic).map_err(read_err)?;
        if &magic != SQI_MAGIC {
            return Err(format!("Invalid .sqi magic header in {}", p.display()));
        }

        let version = read_u32(&mut r).map_err(read_err)?;
        if version != 1 && version != SQI_VERSION {
            return Err(format!("Unsupported .sqi version {version}"));
        }
        let k = read_u32(&mut r).map_err(read_err)? as usize;
        let w = read_u32(&mut r).map_err(read_err)? as usize;
        let max_occ = read_u32(&mut r).map_err(read_err)?;
        let prefix_bits = read_u32(&mut r).map_err(read_err)?;
        let n_tx = read_u32(&mut r).map_err(read_err)? as usize;
        let n_entries = read_u64(&mut r).map_err(read_err)? as usize;
        let n_postings = read_u64(&mut r).map_err(read_err)? as usize;
        let n_capped_kmers = read_u64(&mut r).map_err(read_err)?;

        if !(21..=31).contains(&k) || !(10..=24).contains(&prefix_bits) {
            return Err(format!(
                "Corrupt .sqi header parameters (k={k}, prefix_bits={prefix_bits})"
            ));
        }

        let mut tx_lengths = vec![0u32; n_tx];
        read_u32_slice(&mut r, &mut tx_lengths).map_err(read_err)?;

        let mut tx_gc = vec![0.0f32; n_tx];
        let mut f_buf = [0u8; 4];
        for gc in &mut tx_gc {
            r.read_exact(&mut f_buf).map_err(read_err)?;
            *gc = f32::from_le_bytes(f_buf);
        }

        let mut tx_names = Vec::with_capacity(n_tx);
        for _ in 0..n_tx {
            let nlen = read_u32(&mut r).map_err(read_err)? as usize;
            let mut nbuf = vec![0u8; nlen];
            r.read_exact(&mut nbuf).map_err(read_err)?;
            let name = String::from_utf8(nbuf)
                .map_err(|e| format!("Invalid UTF-8 transcript name in .sqi: {e}"))?;
            tx_names.push(name);
        }

        let tx_contigs = if version >= 2 {
            let mut contigs = Vec::with_capacity(n_tx);
            for _ in 0..n_tx {
                let clen = read_u32(&mut r).map_err(read_err)? as usize;
                let mut cbuf = vec![0u8; clen];
                r.read_exact(&mut cbuf).map_err(read_err)?;
                let contig = String::from_utf8(cbuf)
                    .map_err(|e| format!("Invalid UTF-8 transcript contig in .sqi: {e}"))?;
                contigs.push(contig);
            }
            contigs
        } else {
            vec![String::new(); n_tx]
        };

        let n_buckets = (1usize << prefix_bits) + 1;
        let mut bucket_offsets = vec![0u32; n_buckets];
        read_u32_slice(&mut r, &mut bucket_offsets).map_err(read_err)?;

        let mut entries = vec![
            IndexEntry {
                hash: 0,
                payload: 0
            };
            n_entries
        ];
        read_entries_slice(&mut r, &mut entries).map_err(read_err)?;

        let mut postings = vec![0u64; n_postings];
        read_u64_slice(&mut r, &mut postings).map_err(read_err)?;

        Ok(Self {
            k,
            w,
            max_occ,
            prefix_bits,
            n_capped_kmers,
            tx_names,
            tx_contigs,
            tx_lengths,
            tx_gc,
            bucket_offsets,
            entries,
            postings,
        })
    }
}

fn read_u32<R: Read>(r: &mut R) -> std::io::Result<u32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf))
}

fn read_u64<R: Read>(r: &mut R) -> std::io::Result<u64> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(u64::from_le_bytes(buf))
}

fn write_u32_slice<W: Write>(w: &mut W, data: &[u32]) -> std::io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, std::mem::size_of_val(data))
        };
        w.write_all(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for &v in data {
            w.write_all(&v.to_le_bytes())?;
        }
        Ok(())
    }
}

fn read_u32_slice<R: Read>(r: &mut R, data: &mut [u32]) -> std::io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(
                data.as_mut_ptr() as *mut u8,
                std::mem::size_of_val(data),
            )
        };
        r.read_exact(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for v in data.iter_mut() {
            *v = read_u32(r)?;
        }
        Ok(())
    }
}

fn write_u64_slice<W: Write>(w: &mut W, data: &[u64]) -> std::io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, std::mem::size_of_val(data))
        };
        w.write_all(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for &v in data {
            w.write_all(&v.to_le_bytes())?;
        }
        Ok(())
    }
}

fn read_u64_slice<R: Read>(r: &mut R, data: &mut [u64]) -> std::io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(
                data.as_mut_ptr() as *mut u8,
                std::mem::size_of_val(data),
            )
        };
        r.read_exact(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for v in data.iter_mut() {
            *v = read_u64(r)?;
        }
        Ok(())
    }
}

fn write_entries_slice<W: Write>(w: &mut W, data: &[IndexEntry]) -> std::io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, std::mem::size_of_val(data))
        };
        w.write_all(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for e in data {
            w.write_all(&e.hash.to_le_bytes())?;
            w.write_all(&e.payload.to_le_bytes())?;
        }
        Ok(())
    }
}

fn read_entries_slice<R: Read>(r: &mut R, data: &mut [IndexEntry]) -> std::io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(
                data.as_mut_ptr() as *mut u8,
                std::mem::size_of_val(data),
            )
        };
        r.read_exact(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for e in data.iter_mut() {
            e.hash = read_u64(r)?;
            e.payload = read_u64(r)?;
        }
        Ok(())
    }
}
