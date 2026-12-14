//! Compact flat sorted CSR minimizer index with multi-species reference tracking.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::minimizer::{extract_minimizers, Minimizer};
use crate::seq::{pack_4bit, read_fasta_file, stem_label};

/// Metadata for a single species (one reference file in metaQUAST mode).
#[derive(Clone, Debug)]
pub struct SpeciesInfo {
    pub id: u32,
    pub name: String,
    pub total_len: u64,
    pub gc_bases: u64,
    pub acgt_bases: u64,
    pub ref_ids: Vec<u32>,
}

/// Metadata for a single indexed reference sequence (chromosome or contig).
#[derive(Clone, Debug)]
pub struct RefSeq {
    pub id: u32,
    pub species_id: u32,
    pub name: String,
    pub len: u32,
    /// Base-space offset into `RefIndex::ref_4bit`.
    pub offset: u64,
}

/// Flat sorted CSR hash table mapping canonical minimizer hashes to reference postings.
#[derive(Clone, Debug)]
pub struct RefIndex {
    pub k: usize,
    pub w: usize,
    pub max_occ: u32,
    pub bucket_bits: u32,
    pub species: Vec<SpeciesInfo>,
    pub refs: Vec<RefSeq>,
    pub ref_4bit: Vec<u8>,
    pub total_ref_bp: u64,
    pub total_gc_bases: u64,
    pub total_acgt_bases: u64,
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

/// Checks if a filename has a supported FASTA extension (plain or `.gz`).
fn is_fasta_path(path: &Path) -> bool {
    let name = match path.file_name().and_then(|s| s.to_str()) {
        Some(n) => n.to_ascii_lowercase(),
        None => return false,
    };
    let base = name.strip_suffix(".gz").unwrap_or(&name);
    base.ends_with(".fa") || base.ends_with(".fna") || base.ends_with(".fasta") || base.ends_with(".fas")
}

/// Collects reference files deterministically from explicit `-r` paths and/or `--refs-dir`.
pub fn collect_reference_files(
    explicit_refs: &[PathBuf],
    refs_dir: Option<&Path>,
) -> io::Result<Vec<(String, PathBuf)>> {
    let mut files: Vec<PathBuf> = explicit_refs.to_vec();
    if let Some(dir) = refs_dir {
        let mut dir_files: Vec<PathBuf> = Vec::new();
        for entry in fs::read_dir(dir)? {
            let entry = entry?;
            let path = entry.path();
            if path.is_file() && is_fasta_path(&path) {
                dir_files.push(path);
            }
        }
        dir_files.sort();
        files.extend(dir_files);
    }

    let mut labeled: Vec<(String, PathBuf)> = Vec::with_capacity(files.len());
    let mut seen: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for p in files {
        let mut name = stem_label(&p);
        let cnt = seen.entry(name.clone()).or_insert(0);
        *cnt += 1;
        if *cnt > 1 {
            name.push_str(&format!("_{}", cnt));
        }
        labeled.push((name, p));
    }
    Ok(labeled)
}

/// Raw reference input grouped by species: `(species_name, Vec<(seq_name, seq_bytes)>)`.
pub type SpeciesRecords = Vec<(String, Vec<(String, Vec<u8>)>)>;

impl RefIndex {
    /// Builds a reference index from species-labeled FASTA files.
    pub fn build_from_files(
        files: &[(String, PathBuf)],
        k: usize,
        w: usize,
        threads: usize,
    ) -> io::Result<Self> {
        let mut species_records: SpeciesRecords = Vec::with_capacity(files.len());
        for (sp_name, path) in files {
            let recs = read_fasta_file(path)?;
            let seqs: Vec<(String, Vec<u8>)> = recs
                .into_iter()
                .filter(|r| !r.seq.is_empty())
                .map(|r| (r.name, r.seq))
                .collect();
            if !seqs.is_empty() {
                species_records.push((sp_name.clone(), seqs));
            }
        }
        if species_records.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "reference contains 0 non-empty sequences",
            ));
        }
        Ok(Self::build_from_species_records(&species_records, k, w, threads))
    }

    /// Builds a deterministic flat CSR minimizer index from in-memory species records.
    pub fn build_from_species_records(
        species_records: &SpeciesRecords,
        k: usize,
        w: usize,
        threads: usize,
    ) -> Self {
        let threads = threads.max(1);
        let hash_bits = 2 * k;
        let part_bits = hash_bits.min(12);
        let n_parts = 1usize << part_bits;
        let part_shift = hash_bits - part_bits;

        let total_seqs: usize = species_records.iter().map(|(_, v)| v.len()).sum();
        let total_bp_est: usize = species_records
            .iter()
            .flat_map(|(_, v)| v.iter())
            .map(|(_, s)| s.len())
            .sum();

        let mut species: Vec<SpeciesInfo> = Vec::with_capacity(species_records.len());
        let mut refs: Vec<RefSeq> = Vec::with_capacity(total_seqs);
        let mut ref_4bit: Vec<u8> = Vec::with_capacity((total_bp_est + 1) / 2);
        let mut total_ref_bp: u64 = 0;
        let mut total_gc_bases: u64 = 0;
        let mut total_acgt_bases: u64 = 0;

        let mut flat_seqs: Vec<&[u8]> = Vec::with_capacity(total_seqs);

        for (sp_idx, (sp_name, seqs)) in species_records.iter().enumerate() {
            let sp_id = sp_idx as u32;
            let mut sp_len: u64 = 0;
            let mut sp_gc: u64 = 0;
            let mut sp_acgt: u64 = 0;
            let mut sp_ref_ids = Vec::with_capacity(seqs.len());

            for (seq_name, seq) in seqs {
                let len = seq.len().min(u32::MAX as usize) as u32;
                let slice = &seq[..len as usize];
                let offset = pack_4bit(slice, &mut ref_4bit, &mut total_ref_bp);

                for &b in slice {
                    match b.to_ascii_uppercase() {
                        b'G' | b'C' => {
                            sp_gc += 1;
                            sp_acgt += 1;
                        }
                        b'A' | b'T' | b'U' => {
                            sp_acgt += 1;
                        }
                        _ => {}
                    }
                }

                let ref_id = refs.len() as u32;
                refs.push(RefSeq {
                    id: ref_id,
                    species_id: sp_id,
                    name: seq_name.clone(),
                    len,
                    offset,
                });
                sp_ref_ids.push(ref_id);
                sp_len += len as u64;
                flat_seqs.push(slice);
            }

            total_gc_bases += sp_gc;
            total_acgt_bases += sp_acgt;
            species.push(SpeciesInfo {
                id: sp_id,
                name: sp_name.clone(),
                total_len: sp_len,
                gc_bases: sp_gc,
                acgt_bases: sp_acgt,
                ref_ids: sp_ref_ids,
            });
        }

        // Partition extracted minimizers by top `part_bits` of the `2*k`-bit hash.
        let mut partitions: Vec<Vec<(u64, u64)>> = (0..n_parts).map(|_| Vec::new()).collect();
        let mut min_buf: Vec<Minimizer> = Vec::new();
        for (ref_id, seq) in flat_seqs.iter().enumerate() {
            extract_minimizers(seq, k, w, &mut min_buf);
            let rid = ref_id as u32;
            for m in &min_buf {
                let p_idx = (m.hash >> part_shift) as usize;
                partitions[p_idx].push((m.hash, pack_posting(rid, m.pos, m.strand)));
            }
        }

        // Sort partitions in parallel and build frequency histograms.
        let next_part = AtomicUsize::new(0);
        let worker_hists: Vec<(Vec<u64>, Vec<u32>)> = std::thread::scope(|scope| {
            let part_base: usize = partitions.as_mut_ptr() as usize;
            let next_ref = &next_part;
            let mut handles = Vec::with_capacity(threads);

            for _ in 0..threads {
                handles.push(scope.spawn(move || {
                    let mut local_hist = vec![0u64; 4096];
                    let mut local_overflow: Vec<u32> = Vec::new();
                    loop {
                        let p = next_ref.fetch_add(1, Ordering::Relaxed);
                        if p >= n_parts {
                            break;
                        }
                        // Safety: each partition index `p` is claimed by at most one thread.
                        let vec_ref: &mut Vec<(u64, u64)> =
                            unsafe { &mut *(part_base as *mut Vec<(u64, u64)>).add(p) };
                        vec_ref.sort_unstable();
                        let mut i = 0usize;
                        while i < vec_ref.len() {
                            let h = vec_ref[i].0;
                            let mut j = i + 1;
                            while j < vec_ref.len() && vec_ref[j].0 == h {
                                j += 1;
                            }
                            let occ = (j - i) as u32;
                            if (occ as usize) < local_hist.len() {
                                local_hist[occ as usize] += 1;
                            } else {
                                local_overflow.push(occ);
                            }
                            i = j;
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

        let mut hist = vec![0u64; 4096];
        let mut overflow: Vec<u32> = Vec::new();
        for (lh, lo) in worker_hists {
            for (i, &c) in lh.iter().enumerate() {
                hist[i] += c;
            }
            overflow.extend(lo);
        }
        overflow.sort_unstable();

        let total_unique: u64 = hist.iter().sum::<u64>() + (overflow.len() as u64);
        let max_occ = compute_max_occ(&hist, &overflow, total_unique);

        let bucket_bits = (hash_bits.min(18)) as u32;
        let n_buckets = 1usize << bucket_bits;
        let bucket_shift = (hash_bits as u32) - bucket_bits;

        let mut keys: Vec<u64> = Vec::with_capacity(total_unique as usize);
        let mut offsets: Vec<u32> = Vec::with_capacity(total_unique as usize + 1);
        let mut postings: Vec<u64> = Vec::new();
        offsets.push(0);

        for part in partitions {
            let mut i = 0usize;
            while i < part.len() {
                let h = part[i].0;
                let mut j = i + 1;
                while j < part.len() && part[j].0 == h {
                    j += 1;
                }
                let occ = (j - i) as u32;
                if occ <= max_occ {
                    keys.push(h);
                    for &(_, post) in &part[i..j] {
                        postings.push(post);
                    }
                    offsets.push(postings.len() as u32);
                }
                i = j;
            }
        }

        let mut buckets = vec![0u32; n_buckets + 1];
        for &h in &keys {
            let b = (h >> bucket_shift) as usize;
            buckets[b + 1] += 1;
        }
        for b in 0..n_buckets {
            buckets[b + 1] += buckets[b];
        }

        Self {
            k,
            w,
            max_occ,
            bucket_bits,
            species,
            refs,
            ref_4bit,
            total_ref_bp,
            total_gc_bases,
            total_acgt_bases,
            buckets,
            keys,
            offsets,
            postings,
        }
    }

    /// Reference GC percentage across all ACGT bases.
    pub fn ref_gc_percent(&self) -> f64 {
        if self.total_acgt_bases > 0 {
            100.0 * (self.total_gc_bases as f64) / (self.total_acgt_bases as f64)
        } else {
            0.0
        }
    }

    /// Returns whether this index represents a multi-species metaQUAST reference set.
    pub fn is_metaquast(&self) -> bool {
        self.species.len() > 1
    }

    /// Looks up the posting slice for a canonical minimizer hash.
    #[inline(always)]
    pub fn get_postings(&self, hash: u64) -> &[u64] {
        let bucket_shift = (2 * self.k) as u32 - self.bucket_bits;
        let b = (hash >> bucket_shift) as usize;
        let lo = self.buckets[b] as usize;
        let hi = self.buckets[b + 1] as usize;
        if lo == hi {
            return &[];
        }
        match self.keys[lo..hi].binary_search(&hash) {
            Ok(rel) => {
                let idx = lo + rel;
                let s = self.offsets[idx] as usize;
                let e = self.offsets[idx + 1] as usize;
                &self.postings[s..e]
            }
            Err(_) => &[],
        }
    }
}

/// Selects a repeat occurrence cap keeping multi-strain & multi-copy rRNA seeds (`[256..=1024]`).
fn compute_max_occ(hist: &[u64], overflow: &[u32], total_unique: u64) -> u32 {
    if total_unique == 0 {
        return 512;
    }
    let drop_n = ((total_unique as f64) * 0.0002).ceil() as u64;
    let mut seen_high: u64 = 0;

    for &occ in overflow.iter().rev() {
        seen_high += 1;
        if seen_high > drop_n {
            return occ.clamp(256, 1024);
        }
    }
    for occ in (1..hist.len()).rev() {
        seen_high += hist[occ];
        if seen_high > drop_n {
            return (occ as u32).clamp(256, 1024);
        }
    }
    512
}
