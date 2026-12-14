//! Compact flat sorted CSR minimizer hash index with `.lridx` binary serialization.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::gz::open_buf_read;
use crate::minimizer::{extract_minimizers, Minimizer};
use crate::seq::{pack_4bit, SeqReader};

const LRIDX_MAGIC: &[u8; 8] = b"LRIDX001";
const MIN_MID_OCC: u32 = 10;

/// Metadata for a single indexed reference sequence.
#[derive(Clone, Debug)]
pub struct RefSeq {
    pub name: String,
    pub len: u32,
    /// Base-space offset inside `MinimizerIndex::ref_4bit`.
    pub offset: u64,
}

/// Flat sorted CSR hash table mapping canonical minimizer hashes to reference postings.
#[derive(Clone, Debug)]
pub struct MinimizerIndex {
    pub k: usize,
    pub w: usize,
    pub mid_occ: u32,
    pub bucket_bits: u32,
    pub refs: Vec<RefSeq>,
    pub ref_4bit: Vec<u8>,
    pub total_ref_bp: u64,
    /// CSR offsets into `keys` indexed by top `bucket_bits` of the `2*k`-bit hash.
    pub buckets: Vec<u32>,
    /// Unique kept minimizer hashes, sorted ascending globally and within each bucket.
    pub keys: Vec<u64>,
    /// CSR offsets into `postings` (`offsets.len() == keys.len() + 1`).
    pub offsets: Vec<u32>,
    /// Packed reference hits: `(ref_id << 33) | (pos << 1) | strand`.
    pub postings: Vec<u64>,
}

/// Packs `(ref_id, pos, strand)` into a single 64-bit posting word.
#[inline(always)]
pub fn pack_posting(ref_id: u32, pos: u32, strand: u8) -> u64 {
    ((ref_id as u64) << 33) | ((pos as u64) << 1) | ((strand & 1) as u64)
}

/// Unpacks `(ref_id, pos, strand)` from a 64-bit posting word.
#[inline(always)]
pub fn unpack_posting(word: u64) -> (u32, u32, u8) {
    let ref_id = (word >> 33) as u32;
    let pos = ((word >> 1) & 0xffff_ffff) as u32;
    let strand = (word & 1) as u8;
    (ref_id, pos, strand)
}

/// Checks if a file begins with the `.lridx` magic header.
pub fn is_lridx_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 8];
    let n = f.read(&mut magic)?;
    Ok(n == 8 && &magic == LRIDX_MAGIC)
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

impl MinimizerIndex {
    /// Builds a minimizer index from a FASTA/FASTQ reference file (plain or gzipped).
    pub fn build_from_fasta<P: AsRef<Path>>(
        path: P,
        k: usize,
        w: usize,
        max_occ_frac: f64,
        threads: usize,
    ) -> io::Result<Self> {
        let reader = open_buf_read(path)?;
        let mut seq_reader = SeqReader::new(reader);
        let mut raw_seqs: Vec<(String, Vec<u8>)> = Vec::new();
        while let Some(rec) = seq_reader.next_record()? {
            if !rec.seq.is_empty() {
                validate_contig_len(&rec.name, rec.seq.len())?;
                raw_seqs.push((rec.name, rec.seq));
            }
        }
        if raw_seqs.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "reference contains 0 non-empty sequences",
            ));
        }
        Self::try_build_from_records(&raw_seqs, k, w, max_occ_frac, threads)
    }

    /// Builds a minimizer index from in-memory `(name, seq)` reference records,
    /// returning an error if any contig exceeds `u32::MAX` bases.
    pub fn try_build_from_records(
        records: &[(String, Vec<u8>)],
        k: usize,
        w: usize,
        max_occ_frac: f64,
        threads: usize,
    ) -> io::Result<Self> {
        for (name, seq) in records {
            validate_contig_len(name, seq.len())?;
        }
        Ok(Self::build_from_records_validated(
            records,
            k,
            w,
            max_occ_frac,
            threads,
        ))
    }

    /// Builds a minimizer index from in-memory `(name, seq)` reference records.
    pub fn build_from_records(
        records: &[(String, Vec<u8>)],
        k: usize,
        w: usize,
        max_occ_frac: f64,
        threads: usize,
    ) -> Self {
        Self::try_build_from_records(records, k, w, max_occ_frac, threads)
            .expect("reference contig length exceeds u32::MAX")
    }

    fn build_from_records_validated(
        records: &[(String, Vec<u8>)],
        k: usize,
        w: usize,
        max_occ_frac: f64,
        threads: usize,
    ) -> Self {
        let threads = threads.max(1);
        let hash_bits = 2 * k;
        let part_bits = hash_bits.min(12);
        let n_parts = 1usize << part_bits;
        let part_shift = hash_bits - part_bits;

        let mut refs = Vec::with_capacity(records.len());
        let total_bp_est: usize = records.iter().map(|(_, s)| s.len()).sum();
        let mut ref_4bit = Vec::with_capacity((total_bp_est + 1) / 2);
        let mut total_ref_bp: u64 = 0;

        for (name, seq) in records {
            let len = seq.len() as u32;
            let offset = pack_4bit(seq, &mut ref_4bit, &mut total_ref_bp);
            refs.push(RefSeq {
                name: name.clone(),
                len,
                offset,
            });
        }

        // Partition extracted minimizers by top `part_bits` of the `2*k`-bit hash.
        // Sorting each partition by `(hash, posting)` yields global ascending hash order.
        let mut partitions: Vec<Vec<(u64, u64)>> = (0..n_parts).map(|_| Vec::new()).collect();
        let mut min_buf: Vec<Minimizer> = Vec::new();
        for (ref_id, (_, seq)) in records.iter().enumerate() {
            extract_minimizers(seq, k, w, &mut min_buf);
            let rid = ref_id as u32;
            for m in &min_buf {
                let p_idx = (m.hash >> part_shift) as usize;
                partitions[p_idx].push((m.hash, pack_posting(rid, m.pos, m.strand)));
            }
        }

        // Sort partitions in parallel and build per-partition frequency histograms.
        let mut part_unique_counts = vec![0usize; n_parts];
        let mut part_hists: Vec<(Vec<u64>, Vec<u32>)> = Vec::new();
        let next_part = AtomicUsize::new(0);

        let worker_results: Vec<(Vec<u64>, Vec<u32>)> = std::thread::scope(|scope| {
            let part_ptrs: usize = partitions.as_mut_ptr() as usize;
            let uniq_ptrs: usize = part_unique_counts.as_mut_ptr() as usize;
            let next_part_ref = &next_part;
            let mut handles = Vec::with_capacity(threads);

            for _ in 0..threads {
                handles.push(scope.spawn(move || {
                    let mut local_hist = vec![0u64; 65536];
                    let mut local_overflow: Vec<u32> = Vec::new();
                    loop {
                        let idx = next_part_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= n_parts {
                            break;
                        }
                        // Each partition index is claimed exclusively by a single thread.
                        let bucket: &mut Vec<(u64, u64)> =
                            unsafe { &mut *(part_ptrs as *mut Vec<(u64, u64)>).add(idx) };
                        bucket.sort_unstable();

                        let mut uniq = 0usize;
                        let mut i = 0usize;
                        while i < bucket.len() {
                            let h = bucket[i].0;
                            let mut j = i + 1;
                            while j < bucket.len() && bucket[j].0 == h {
                                j += 1;
                            }
                            let cnt = (j - i) as u32;
                            uniq += 1;
                            if (cnt as usize) < local_hist.len() {
                                local_hist[cnt as usize] += 1;
                            } else {
                                local_overflow.push(cnt);
                            }
                            i = j;
                        }
                        unsafe {
                            *(uniq_ptrs as *mut usize).add(idx) = uniq;
                        }
                    }
                    (local_hist, local_overflow)
                }));
            }

            handles
                .into_iter()
                .map(|h| h.join().expect("index worker panicked"))
                .collect()
        });

        part_hists.extend(worker_results);

        // Merge frequency histograms and compute the `(1 - max_occ_frac)` quantile.
        let mut hist = vec![0u64; 65536];
        let mut overflow: Vec<u32> = Vec::new();
        for (lh, lo) in part_hists {
            for (c, &v) in lh.iter().enumerate() {
                hist[c] += v;
            }
            overflow.extend(lo);
        }
        let total_unique: u64 = part_unique_counts.iter().map(|&x| x as u64).sum();

        let mid_occ: u32 = if max_occ_frac <= 0.0 || total_unique == 0 {
            u32::MAX
        } else {
            let target_rank = ((total_unique as f64) * (1.0 - max_occ_frac))
                .ceil()
                .max(1.0) as u64;
            let mut cum = 0u64;
            let mut found = None;
            for (c, &n) in hist.iter().enumerate().skip(1) {
                cum += n;
                if cum >= target_rank {
                    found = Some(c as u32);
                    break;
                }
            }
            let q = match found {
                Some(v) => v,
                None => {
                    overflow.sort_unstable();
                    let rem = target_rank.saturating_sub(cum) as usize;
                    let idx = rem.saturating_sub(1).min(overflow.len().saturating_sub(1));
                    overflow.get(idx).copied().unwrap_or(u32::MAX)
                }
            };
            q.max(MIN_MID_OCC)
        };

        // Compact kept minimizers into flat CSR arrays (`keys`, `offsets`, `postings`).
        let mut keys: Vec<u64> = Vec::with_capacity(total_unique as usize);
        let mut offsets: Vec<u32> = Vec::with_capacity(total_unique as usize + 1);
        let est_postings: usize = partitions.iter().map(|p| p.len()).sum();
        let mut postings: Vec<u64> = Vec::with_capacity(est_postings);
        offsets.push(0);

        for bucket in &mut partitions {
            let mut i = 0usize;
            while i < bucket.len() {
                let h = bucket[i].0;
                let mut j = i + 1;
                while j < bucket.len() && bucket[j].0 == h {
                    j += 1;
                }
                let cnt = (j - i) as u32;
                if cnt <= mid_occ {
                    keys.push(h);
                    for &(_, post) in &bucket[i..j] {
                        postings.push(post);
                    }
                    offsets.push(postings.len() as u32);
                }
                i = j;
            }
            // Release partition memory immediately to minimize peak RSS.
            *bucket = Vec::new();
        }
        keys.shrink_to_fit();
        offsets.shrink_to_fit();
        postings.shrink_to_fit();

        // Choose CSR hash bucket bit-width targeting ~1-2 keys per bucket.
        let target_bits = if keys.len() <= 1 {
            part_bits
        } else {
            ((keys.len() / 2).max(1).next_power_of_two().trailing_zeros() as usize)
                .clamp(part_bits, hash_bits.min(24))
        };
        let bucket_bits = target_bits as u32;
        let n_buckets = 1usize << bucket_bits;
        let b_shift = hash_bits - (bucket_bits as usize);

        let mut buckets = vec![0u32; n_buckets + 1];
        for &key in &keys {
            let b = (key >> b_shift) as usize;
            buckets[b + 1] += 1;
        }
        for b in 0..n_buckets {
            buckets[b + 1] += buckets[b];
        }

        Self {
            k,
            w,
            mid_occ,
            bucket_bits,
            refs,
            ref_4bit,
            total_ref_bp,
            buckets,
            keys,
            offsets,
            postings,
        }
    }

    /// Looks up all reference postings matching canonical minimizer `hash`.
    #[inline]
    pub fn lookup(&self, hash: u64) -> &[u64] {
        let shift = (2 * self.k) - (self.bucket_bits as usize);
        let b = (hash >> shift) as usize;
        let lo = self.buckets[b] as usize;
        let hi = self.buckets[b + 1] as usize;
        if lo == hi {
            return &[];
        }
        let slice = &self.keys[lo..hi];
        let key_idx = if slice.len() <= 8 {
            match slice.iter().position(|&k| k == hash) {
                Some(off) => lo + off,
                None => return &[],
            }
        } else {
            match slice.binary_search(&hash) {
                Ok(off) => lo + off,
                Err(_) => return &[],
            }
        };
        let p_lo = self.offsets[key_idx] as usize;
        let p_hi = self.offsets[key_idx + 1] as usize;
        &self.postings[p_lo..p_hi]
    }

    /// Serializes this index in `.lridx` binary format.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        w.write_all(LRIDX_MAGIC)?;
        write_u32(&mut w, self.k as u32)?;
        write_u32(&mut w, self.w as u32)?;
        write_u32(&mut w, self.mid_occ)?;
        write_u32(&mut w, self.bucket_bits)?;
        write_u32(&mut w, self.refs.len() as u32)?;
        write_u64(&mut w, self.total_ref_bp)?;
        write_u64(&mut w, self.ref_4bit.len() as u64)?;
        write_u64(&mut w, self.keys.len() as u64)?;
        write_u64(&mut w, self.postings.len() as u64)?;

        for r in &self.refs {
            let nb = r.name.as_bytes();
            write_u32(&mut w, nb.len() as u32)?;
            w.write_all(nb)?;
            write_u32(&mut w, r.len)?;
            write_u64(&mut w, r.offset)?;
        }

        w.write_all(&self.ref_4bit)?;
        write_u32_slice(&mut w, &self.buckets)?;
        write_u64_slice(&mut w, &self.keys)?;
        write_u32_slice(&mut w, &self.offsets)?;
        write_u64_slice(&mut w, &self.postings)?;
        w.flush()?;
        Ok(())
    }

    /// Loads a `.lridx` binary index from disk.
    pub fn load<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let f = File::open(path)?;
        let mut r = BufReader::with_capacity(256 * 1024, f);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != LRIDX_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .lridx magic header",
            ));
        }

        let k = read_u32(&mut r)? as usize;
        let w = read_u32(&mut r)? as usize;
        let mid_occ = read_u32(&mut r)?;
        let bucket_bits = read_u32(&mut r)?;
        let n_refs = read_u32(&mut r)? as usize;
        let total_ref_bp = read_u64(&mut r)?;
        let ref_4bit_len = read_u64(&mut r)? as usize;
        let n_keys = read_u64(&mut r)? as usize;
        let n_postings = read_u64(&mut r)? as usize;

        let mut refs = Vec::with_capacity(n_refs);
        for _ in 0..n_refs {
            let name_len = read_u32(&mut r)? as usize;
            let mut nb = vec![0u8; name_len];
            r.read_exact(&mut nb)?;
            let name = String::from_utf8(nb).map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "non-UTF-8 reference name")
            })?;
            let len = read_u32(&mut r)?;
            let offset = read_u64(&mut r)?;
            refs.push(RefSeq { name, len, offset });
        }

        let mut ref_4bit = vec![0u8; ref_4bit_len];
        r.read_exact(&mut ref_4bit)?;

        let n_buckets = (1usize << bucket_bits) + 1;
        let buckets = read_u32_vec(&mut r, n_buckets)?;
        let keys = read_u64_vec(&mut r, n_keys)?;
        let offsets = read_u32_vec(&mut r, n_keys + 1)?;
        let postings = read_u64_vec(&mut r, n_postings)?;

        Ok(Self {
            k,
            w,
            mid_occ,
            bucket_bits,
            refs,
            ref_4bit,
            total_ref_bp,
            buckets,
            keys,
            offsets,
            postings,
        })
    }
}

fn write_u32<W: Write>(w: &mut W, v: u32) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_u64<W: Write>(w: &mut W, v: u64) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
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

fn write_u32_slice<W: Write>(w: &mut W, data: &[u32]) -> io::Result<()> {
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

fn write_u64_slice<W: Write>(w: &mut W, data: &[u64]) -> io::Result<()> {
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

fn read_u32_vec<R: Read>(r: &mut R, len: usize) -> io::Result<Vec<u32>> {
    let mut out = vec![0u32; len];
    let mut buf = vec![0u8; 65536];
    let mut pos = 0usize;
    while pos < len {
        let take = (len - pos).min(16384);
        let bytes = take * 4;
        r.read_exact(&mut buf[..bytes])?;
        for i in 0..take {
            let off = i * 4;
            out[pos + i] = u32::from_le_bytes([buf[off], buf[off + 1], buf[off + 2], buf[off + 3]]);
        }
        pos += take;
    }
    Ok(out)
}

fn read_u64_vec<R: Read>(r: &mut R, len: usize) -> io::Result<Vec<u64>> {
    let mut out = vec![0u64; len];
    let mut buf = vec![0u8; 65536];
    let mut pos = 0usize;
    while pos < len {
        let take = (len - pos).min(8192);
        let bytes = take * 8;
        r.read_exact(&mut buf[..bytes])?;
        for i in 0..take {
            let off = i * 8;
            out[pos + i] = u64::from_le_bytes([
                buf[off],
                buf[off + 1],
                buf[off + 2],
                buf[off + 3],
                buf[off + 4],
                buf[off + 5],
                buf[off + 6],
                buf[off + 7],
            ]);
        }
        pos += take;
    }
    Ok(out)
}
