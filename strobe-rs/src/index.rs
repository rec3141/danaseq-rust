//! Compact flat sorted CSR hash table index (`.stridx`) for randstrobe seeds.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::seq::RefContig;
use crate::strobe::{
    extract_randstrobes, Randstrobe, StrobeParams, Syncmer, MAIN_LO_MASK, MAX_STROBE_SPAN,
};

const STRIDX_MAGIC: &[u8; 8] = b"STRIDX01";

/// Maximum number of contigs addressable in the 23-bit `ref_id` field.
pub const MAX_REF_CONTIGS: usize = (1 << 23) - 1;

/// Compact 12-byte randstrobe occurrence stored in the flat sorted CSR array.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StrobeEntry {
    /// Lower 32 bits of the 64-bit randstrobe hash (combined with top `bucket_bits` gives 42..56 bits).
    pub hash_lo: u32,
    /// 0-based start coordinate of strobe 1 on the reference contig.
    pub pos1: u32,
    /// Packed metadata: bits 0..23 = `ref_id`, bits 23..31 = `pos2 - pos1` (0..255), bit 31 = `strand`.
    pub ref_span_strand: u32,
}

impl StrobeEntry {
    #[inline(always)]
    pub fn new(hash_lo: u32, ref_id: u32, pos1: u32, pos2: u32, strand: u8) -> Self {
        debug_assert!((ref_id as usize) <= MAX_REF_CONTIGS);
        let span = pos2.saturating_sub(pos1).min(MAX_STROBE_SPAN);
        let packed = (ref_id & 0x007f_ffff) | ((span & 0xff) << 23) | (((strand & 1) as u32) << 31);
        Self {
            hash_lo,
            pos1,
            ref_span_strand: packed,
        }
    }

    #[inline(always)]
    pub fn ref_id(self) -> u32 {
        self.ref_span_strand & 0x007f_ffff
    }

    #[inline(always)]
    pub fn span(self) -> u32 {
        (self.ref_span_strand >> 23) & 0xff
    }

    #[inline(always)]
    pub fn pos1(self) -> u32 {
        self.pos1
    }

    #[inline(always)]
    pub fn pos2(self) -> u32 {
        self.pos1 + self.span()
    }

    #[inline(always)]
    pub fn strand(self) -> u8 {
        ((self.ref_span_strand >> 31) & 1) as u8
    }
}

/// Reference contig metadata stored in the index.
#[derive(Clone, Debug)]
pub struct RefMeta {
    pub name: String,
    pub len: u32,
    pub seq_offset: usize,
}

/// Flat sorted CSR randstrobe index with contiguous reference sequence storage.
pub struct StrobeIndex {
    pub params: StrobeParams,
    pub bucket_bits: u8,
    pub filter_cutoff: u32,
    pub refs: Vec<RefMeta>,
    /// CSR bucket offsets of length `(1 << bucket_bits) + 1`.
    pub offsets: Vec<u32>,
    /// Flat array of `StrobeEntry` sorted by `hash_lo` within each bucket.
    pub entries: Vec<StrobeEntry>,
    /// Concatenated uppercase reference sequences (empty when loaded with `load_seqs = false`).
    pub seq_data: Vec<u8>,
}

/// Validates that a reference contig length fits within `u32::MAX`.
pub fn validate_contig_len(name: &str, len: usize) -> io::Result<u32> {
    u32::try_from(len).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "reference contig '{}' length {} exceeds maximum supported length ({})",
                name,
                len,
                u32::MAX
            ),
        )
    })
}

impl StrobeIndex {
    /// Builds a `StrobeIndex` in parallel across `threads` worker threads.
    pub fn build(
        contigs: Vec<RefContig>,
        params: StrobeParams,
        threads: usize,
    ) -> io::Result<Self> {
        params
            .validate()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        if contigs.is_empty() || contigs.iter().all(|c| c.seq.is_empty()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "reference contains 0 non-empty sequences",
            ));
        }
        if contigs.len() > MAX_REF_CONTIGS {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "too many reference contigs ({} > {})",
                    contigs.len(),
                    MAX_REF_CONTIGS
                ),
            ));
        }

        let threads = threads.max(1);
        let mut total_bp: usize = 0;
        for c in &contigs {
            validate_contig_len(&c.name, c.seq.len())?;
            total_bp = total_bp.checked_add(c.seq.len()).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "total reference length overflow")
            })?;
        }

        // Build contiguous reference buffer and metadata.
        let mut refs = Vec::with_capacity(contigs.len());
        let mut seq_data = Vec::with_capacity(total_bp);
        for c in contigs {
            let seq_offset = seq_data.len();
            let len = validate_contig_len(&c.name, c.seq.len())?;
            seq_data.extend_from_slice(&c.seq);
            refs.push(RefMeta {
                name: c.name,
                len,
                seq_offset,
            });
        }

        // Partition contigs into balanced byte ranges across threads.
        let n_refs = refs.len();
        let target_bp_per_thread = (total_bp / threads).max(1);
        let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(threads);
        let mut cur_start = 0usize;
        let mut acc_bp = 0usize;
        for (i, r) in refs.iter().enumerate() {
            acc_bp += r.len as usize;
            if acc_bp >= target_bp_per_thread && ranges.len() + 1 < threads {
                ranges.push((cur_start, i + 1));
                cur_start = i + 1;
                acc_bp = 0;
            }
        }
        if cur_start < n_refs {
            ranges.push((cur_start, n_refs));
        }

        // Step 1: Parallel open syncmer + randstrobe extraction.
        let refs_slice = &refs;
        let seq_slice = &seq_data;
        let thread_strobes: Vec<Vec<(u64, StrobeEntry)>> = std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(ranges.len());
            for &(start, end) in &ranges {
                handles.push(scope.spawn(move || {
                    let est_bp: usize = refs_slice[start..end]
                        .iter()
                        .map(|r| r.len as usize)
                        .sum();
                    let mut local: Vec<(u64, StrobeEntry)> = Vec::with_capacity(est_bp / 4 + 16);
                    let mut sync_buf: Vec<Syncmer> = Vec::with_capacity(8192);
                    let mut strobe_buf: Vec<Randstrobe> = Vec::with_capacity(8192);

                    for ref_id in start..end {
                        let meta = &refs_slice[ref_id];
                        let seq = &seq_slice[meta.seq_offset..meta.seq_offset + meta.len as usize];
                        extract_randstrobes(seq, &params, &mut sync_buf, &mut strobe_buf);
                        for st in &strobe_buf {
                            local.push((
                                st.hash,
                                StrobeEntry::new(
                                    st.hash as u32,
                                    ref_id as u32,
                                    st.pos1,
                                    st.pos2,
                                    0,
                                ),
                            ));
                        }
                    }
                    local
                }));
            }
            handles
                .into_iter()
                .map(|h| h.join().expect("index worker panicked"))
                .collect()
        });

        let total_entries: usize = thread_strobes.iter().map(|v| v.len()).sum();
        if total_entries > u32::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "index exceeds u32 entry capacity",
            ));
        }

        let bucket_bits = choose_bucket_bits(total_entries);
        let n_buckets = 1usize << bucket_bits;
        let shift = 64 - bucket_bits as u32;

        // Step 2: Counting pass for CSR bucket offsets.
        let mut offsets = vec![0u32; n_buckets + 1];
        for chunk in &thread_strobes {
            for &(h, _) in chunk {
                let b = (h >> shift) as usize;
                offsets[b + 1] += 1;
            }
        }
        for i in 1..=n_buckets {
            offsets[i] += offsets[i - 1];
        }

        // Step 3: Scatter into flat entries array.
        let mut entries = vec![
            StrobeEntry {
                hash_lo: 0,
                pos1: 0,
                ref_span_strand: 0,
            };
            total_entries
        ];
        let mut write_pos = offsets[..n_buckets].to_vec();
        for chunk in thread_strobes {
            for (h, entry) in chunk {
                let b = (h >> shift) as usize;
                let idx = write_pos[b] as usize;
                entries[idx] = entry;
                write_pos[b] += 1;
            }
        }
        drop(write_pos);

        // Step 4: Sort each bucket by (hash_lo, ref_id, pos1) in parallel and collect multiplicity stats.
        let entries_len = entries.len();
        let mut high_occ_samples: Vec<u32> = Vec::new();
        if entries_len > 0 {
            let chunk_buckets = (n_buckets + threads - 1) / threads;
            let entries_ptr = entries.as_mut_ptr() as usize;
            let offsets_slice = &offsets;

            let per_thread_counts: Vec<Vec<u32>> = std::thread::scope(|scope| {
                let mut handles = Vec::with_capacity(threads);
                for tid in 0..threads {
                    let b_start = tid * chunk_buckets;
                    if b_start >= n_buckets {
                        break;
                    }
                    let b_end = ((tid + 1) * chunk_buckets).min(n_buckets);
                    handles.push(scope.spawn(move || {
                        let mut mults: Vec<u32> = Vec::new();
                        for b in b_start..b_end {
                            let lo = offsets_slice[b] as usize;
                            let hi = offsets_slice[b + 1] as usize;
                            let len = hi - lo;
                            if len == 0 {
                                continue;
                            }
                            let slice = unsafe {
                                std::slice::from_raw_parts_mut(
                                    (entries_ptr as *mut StrobeEntry).add(lo),
                                    len,
                                )
                            };
                            if len > 1 {
                                sort_bucket(slice);
                            }
                            // Track non-singleton seed multiplicities for filter cutoff estimation.
                            let mut i = 0;
                            while i < len {
                                let key = slice[i].hash_lo;
                                let mut j = i + 1;
                                while j < len && slice[j].hash_lo == key {
                                    j += 1;
                                }
                                let cnt = (j - i) as u32;
                                if cnt >= 2 {
                                    mults.push(cnt);
                                }
                                i = j;
                            }
                        }
                        mults
                    }));
                }
                handles
                    .into_iter()
                    .map(|h| h.join().expect("bucket sort worker panicked"))
                    .collect()
            });

            for v in per_thread_counts {
                high_occ_samples.extend_from_slice(&v);
            }
        }

        let filter_cutoff = compute_filter_cutoff(&mut high_occ_samples);

        Ok(Self {
            params,
            bucket_bits,
            filter_cutoff,
            refs,
            offsets,
            entries,
            seq_data,
        })
    }

    /// Queries the flat sorted CSR hash table for all exact occurrences of `hash`.
    #[inline]
    pub fn query(&self, hash: u64) -> &[StrobeEntry] {
        let (full, _) = self.query_full_and_main(hash);
        full
    }

    /// Queries the flat sorted CSR hash table in a single bucket lookup, returning both:
    /// - `full`: entries matching all bits (both strobe 1 and strobe 2), and
    /// - `main`: all contiguous entries sharing the same strobe-1 main hash (partial hits).
    #[inline]
    pub fn query_full_and_main(&self, hash: u64) -> (&[StrobeEntry], &[StrobeEntry]) {
        let shift = 64 - self.bucket_bits as u32;
        let b = (hash >> shift) as usize;
        let lo = self.offsets[b] as usize;
        let hi = self.offsets[b + 1] as usize;
        let bucket = &self.entries[lo..hi];
        if bucket.is_empty() {
            return (&[], &[]);
        }
        let key = hash as u32;
        let main_key = key & MAIN_LO_MASK;

        let main_start = if bucket.len() <= 16 {
            let mut s = 0;
            while s < bucket.len() && (bucket[s].hash_lo & MAIN_LO_MASK) < main_key {
                s += 1;
            }
            s
        } else {
            bucket.partition_point(|e| (e.hash_lo & MAIN_LO_MASK) < main_key)
        };
        if main_start == bucket.len() || (bucket[main_start].hash_lo & MAIN_LO_MASK) != main_key {
            return (&[], &[]);
        }

        let mut main_end = main_start + 1;
        while main_end < bucket.len() && (bucket[main_end].hash_lo & MAIN_LO_MASK) == main_key {
            main_end += 1;
        }
        let main_slice = &bucket[main_start..main_end];

        // Find exact full-randstrobe matches within the already-narrow main_slice.
        let full_start = if main_slice.len() <= 16 {
            let mut s = 0;
            while s < main_slice.len() && main_slice[s].hash_lo < key {
                s += 1;
            }
            s
        } else {
            main_slice.partition_point(|e| e.hash_lo < key)
        };
        if full_start == main_slice.len() || main_slice[full_start].hash_lo != key {
            return (&[], main_slice);
        }
        let mut full_end = full_start + 1;
        while full_end < main_slice.len() && main_slice[full_end].hash_lo == key {
            full_end += 1;
        }
        (&main_slice[full_start..full_end], main_slice)
    }

    /// Queries all entries sharing strobe-1 hash `h1` (for partial syncmer matching).
    #[inline]
    pub fn query_main(&self, h1: u64) -> &[StrobeEntry] {
        let shift = 64 - self.bucket_bits as u32;
        let b = (h1 >> shift) as usize;
        let lo = self.offsets[b] as usize;
        let hi = self.offsets[b + 1] as usize;
        let bucket = &self.entries[lo..hi];
        if bucket.is_empty() {
            return &[];
        }
        let main_key = (h1 as u32) & MAIN_LO_MASK;
        let start = if bucket.len() <= 16 {
            let mut s = 0;
            while s < bucket.len() && (bucket[s].hash_lo & MAIN_LO_MASK) < main_key {
                s += 1;
            }
            s
        } else {
            bucket.partition_point(|e| (e.hash_lo & MAIN_LO_MASK) < main_key)
        };
        if start == bucket.len() || (bucket[start].hash_lo & MAIN_LO_MASK) != main_key {
            return &[];
        }
        let mut end = start + 1;
        while end < bucket.len() && (bucket[end].hash_lo & MAIN_LO_MASK) == main_key {
            end += 1;
        }
        &bucket[start..end]
    }

    /// Returns the uppercase reference sequence slice for `ref_id`.
    #[inline]
    pub fn ref_seq(&self, ref_id: u32) -> &[u8] {
        let meta = &self.refs[ref_id as usize];
        &self.seq_data[meta.seq_offset..meta.seq_offset + meta.len as usize]
    }

    /// Returns total reference length in base pairs.
    pub fn total_ref_bp(&self) -> usize {
        self.refs.iter().map(|r| r.len as usize).sum()
    }

    /// Serializes the index to a binary `.stridx` file.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);

        w.write_all(STRIDX_MAGIC)?;
        w.write_all(&(self.params.k as u32).to_le_bytes())?;
        w.write_all(&(self.params.s as u32).to_le_bytes())?;
        w.write_all(&(self.params.t as u32).to_le_bytes())?;
        w.write_all(&(self.params.w_min as u32).to_le_bytes())?;
        w.write_all(&(self.params.w_max as u32).to_le_bytes())?;
        w.write_all(&[self.bucket_bits, 0, 0, 0])?;
        w.write_all(&self.filter_cutoff.to_le_bytes())?;
        w.write_all(&(self.refs.len() as u32).to_le_bytes())?;
        w.write_all(&(self.entries.len() as u64).to_le_bytes())?;
        w.write_all(&(self.seq_data.len() as u64).to_le_bytes())?;

        // Contig metadata.
        for r in &self.refs {
            let name_bytes = r.name.as_bytes();
            w.write_all(&(name_bytes.len() as u32).to_le_bytes())?;
            w.write_all(name_bytes)?;
            w.write_all(&r.len.to_le_bytes())?;
        }

        // CSR offsets.
        write_u32_slice(&mut w, &self.offsets)?;

        // Flat StrobeEntry table.
        write_entries(&mut w, &self.entries)?;

        // Reference sequence bytes (stored last so `--aemb` can skip reading them).
        w.write_all(&self.seq_data)?;
        w.flush()?;
        Ok(())
    }

    /// Loads a `.stridx` file from disk. When `load_seqs` is false (e.g. `--aemb` mode),
    /// skips reading the trailing reference sequence block.
    pub fn load<P: AsRef<Path>>(path: P, load_seqs: bool) -> io::Result<Self> {
        let f = File::open(path)?;
        let mut r = BufReader::with_capacity(256 * 1024, f);

        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != STRIDX_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .stridx magic header",
            ));
        }

        let k = read_u32(&mut r)? as usize;
        let s = read_u32(&mut r)? as usize;
        let t = read_u32(&mut r)? as usize;
        let w_min = read_u32(&mut r)? as usize;
        let w_max = read_u32(&mut r)? as usize;
        let mut bb = [0u8; 4];
        r.read_exact(&mut bb)?;
        let bucket_bits = bb[0];
        let filter_cutoff = read_u32(&mut r)?;
        let n_refs = read_u32(&mut r)? as usize;
        let n_entries = read_u64(&mut r)? as usize;
        let total_seq_bytes = read_u64(&mut r)? as usize;

        let params = StrobeParams {
            k,
            s,
            t,
            w_min,
            w_max,
        };
        params
            .validate()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        let mut refs = Vec::with_capacity(n_refs);
        let mut seq_offset = 0usize;
        for _ in 0..n_refs {
            let name_len = read_u32(&mut r)? as usize;
            let mut name_buf = vec![0u8; name_len];
            r.read_exact(&mut name_buf)?;
            let name = String::from_utf8(name_buf).map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid UTF-8 contig name")
            })?;
            let len = read_u32(&mut r)?;
            refs.push(RefMeta {
                name,
                len,
                seq_offset,
            });
            seq_offset += len as usize;
        }

        let n_offsets = (1usize << bucket_bits) + 1;
        let offsets = read_u32_vec(&mut r, n_offsets)?;
        let entries = read_entries_vec(&mut r, n_entries)?;

        let seq_data = if load_seqs {
            let mut buf = vec![0u8; total_seq_bytes];
            r.read_exact(&mut buf)?;
            buf
        } else {
            Vec::new()
        };

        Ok(Self {
            params,
            bucket_bits,
            filter_cutoff,
            refs,
            offsets,
            entries,
            seq_data,
        })
    }

    /// Checks whether `path` begins with the `.stridx` binary magic header.
    pub fn is_stridx_file<P: AsRef<Path>>(path: P) -> bool {
        let Ok(mut f) = File::open(path) else {
            return false;
        };
        let mut magic = [0u8; 8];
        f.read_exact(&mut magic).is_ok() && &magic == STRIDX_MAGIC
    }
}

fn choose_bucket_bits(n_entries: usize) -> u8 {
    let target = (n_entries / 3).max(1024).next_power_of_two();
    (target.trailing_zeros() as u8).clamp(10, 24)
}

#[inline]
fn entry_key(e: &StrobeEntry) -> (u32, u32, u32) {
    (e.hash_lo, e.ref_id(), e.pos1)
}

fn sort_bucket(slice: &mut [StrobeEntry]) {
    if slice.len() <= 24 {
        for i in 1..slice.len() {
            let x = slice[i];
            let xk = entry_key(&x);
            let mut j = i;
            while j > 0 && entry_key(&slice[j - 1]) > xk {
                slice[j] = slice[j - 1];
                j -= 1;
            }
            slice[j] = x;
        }
    } else {
        slice.sort_unstable_by_key(entry_key);
    }
}

fn compute_filter_cutoff(mults: &mut Vec<u32>) -> u32 {
    if mults.is_empty() {
        return 100;
    }
    mults.sort_unstable();
    let idx = ((mults.len() as f64) * 0.998) as usize;
    let p998 = mults[idx.min(mults.len() - 1)];
    p998.clamp(50, 500)
}

fn read_u32<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf))
}

fn read_u64<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(u64::from_le_bytes(buf))
}

fn write_u32_slice<W: Write>(w: &mut W, data: &[u32]) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, data.len() * 4)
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

fn read_u32_vec<R: Read>(r: &mut R, len: usize) -> io::Result<Vec<u32>> {
    let mut out = vec![0u32; len];
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut u8, len * 4)
        };
        r.read_exact(bytes)?;
    }
    #[cfg(not(target_endian = "little"))]
    {
        for slot in &mut out {
            *slot = read_u32(r)?;
        }
    }
    Ok(out)
}

fn write_entries<W: Write>(w: &mut W, entries: &[StrobeEntry]) -> io::Result<()> {
    #[cfg(target_endian = "little")]
    {
        assert_eq!(std::mem::size_of::<StrobeEntry>(), 12);
        let bytes = unsafe {
            std::slice::from_raw_parts(entries.as_ptr() as *const u8, entries.len() * 12)
        };
        w.write_all(bytes)
    }
    #[cfg(not(target_endian = "little"))]
    {
        for e in entries {
            w.write_all(&e.hash_lo.to_le_bytes())?;
            w.write_all(&e.pos1.to_le_bytes())?;
            w.write_all(&e.ref_span_strand.to_le_bytes())?;
        }
        Ok(())
    }
}

fn read_entries_vec<R: Read>(r: &mut R, len: usize) -> io::Result<Vec<StrobeEntry>> {
    let mut out = vec![
        StrobeEntry {
            hash_lo: 0,
            pos1: 0,
            ref_span_strand: 0,
        };
        len
    ];
    #[cfg(target_endian = "little")]
    {
        assert_eq!(std::mem::size_of::<StrobeEntry>(), 12);
        let bytes = unsafe {
            std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut u8, len * 12)
        };
        r.read_exact(bytes)?;
    }
    #[cfg(not(target_endian = "little"))]
    {
        for e in &mut out {
            e.hash_lo = read_u32(r)?;
            e.pos1 = read_u32(r)?;
            e.ref_span_strand = read_u32(r)?;
        }
    }
    Ok(out)
}
