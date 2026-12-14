use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::io::AnyReader;
use crate::kmer::{Sketch, SketchMode};
use crate::taxonomy::Lineage;

const MAGIC: &[u8; 8] = b"SKDB0001";
const FORMAT_VERSION: u32 = 1;
const NUM_BUCKETS: usize = 1 << 16;

/// Metadata for a single indexed genome (or contig/window) inside a `.skdb` database.
#[derive(Clone, Debug)]
pub struct GenomeMeta {
    pub id: String,
    pub name: String,
    pub lineage: Lineage,
    pub seq_len: u64,
    pub sketch_len: u32,
    pub max_hash: u64,
}

/// Compact CSR inverted-index sketch database with prefix-bucketed binary search.
pub struct SketchDb {
    pub k: u8,
    pub mode: SketchMode,
    pub global_max_hash: u64,
    pub genomes: Vec<GenomeMeta>,
    pub unique_hashes: Vec<u64>,
    pub offsets: Vec<u64>,
    pub postings: Vec<u32>,
    bucket_offsets: Vec<usize>,
}

impl SketchDb {
    /// Builds a CSR inverted index from completed genome sketches and metadata.
    pub fn build(k: u8, mode: SketchMode, entries: Vec<(GenomeMeta, Sketch)>) -> Self {
        let mut genomes = Vec::with_capacity(entries.len());
        let total_pairs: usize = entries.iter().map(|(_, s)| s.hashes.len()).sum();
        let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(total_pairs);
        let mut global_max_hash: u64 = match mode {
            SketchMode::FracMinHash { scaled } => SketchMode::frac_threshold(scaled),
            SketchMode::BottomK { .. } => 0,
        };

        for (idx, (mut meta, sketch)) in entries.into_iter().enumerate() {
            let gid = idx as u32;
            meta.seq_len = sketch.seq_len;
            meta.sketch_len = sketch.hashes.len() as u32;
            meta.max_hash = sketch.max_hash;
            if let SketchMode::BottomK { .. } = mode {
                if sketch.max_hash > global_max_hash {
                    global_max_hash = sketch.max_hash;
                }
            }
            for h in sketch.hashes {
                pairs.push((h, gid));
            }
            genomes.push(meta);
        }

        if let SketchMode::BottomK { .. } = mode {
            if global_max_hash == 0 {
                global_max_hash = u64::MAX;
            }
        }

        pairs.sort_unstable();

        let mut unique_hashes = Vec::new();
        let mut offsets = Vec::new();
        let mut postings = Vec::with_capacity(pairs.len());

        let mut i = 0usize;
        while i < pairs.len() {
            let h = pairs[i].0;
            offsets.push(postings.len() as u64);
            unique_hashes.push(h);
            let mut prev_g = u32::MAX;
            while i < pairs.len() && pairs[i].0 == h {
                let g = pairs[i].1;
                if g != prev_g {
                    postings.push(g);
                    prev_g = g;
                }
                i += 1;
            }
        }
        offsets.push(postings.len() as u64);

        let bucket_offsets = build_buckets(&unique_hashes, global_max_hash);

        Self {
            k,
            mode,
            global_max_hash,
            genomes,
            unique_hashes,
            offsets,
            postings,
            bucket_offsets,
        }
    }

    /// Returns the sorted slice of genome IDs containing hash `h`, or an empty slice if absent.
    #[inline]
    pub fn lookup(&self, h: u64) -> &[u32] {
        if self.unique_hashes.is_empty() || h > self.global_max_hash {
            return &[];
        }
        let b = bucket_for(h, self.global_max_hash);
        let lo = self.bucket_offsets[b];
        let hi = self.bucket_offsets[b + 1];
        if lo == hi {
            return &[];
        }
        match self.unique_hashes[lo..hi].binary_search(&h) {
            Ok(rel) => {
                let idx = lo + rel;
                let p_lo = self.offsets[idx] as usize;
                let p_hi = self.offsets[idx + 1] as usize;
                &self.postings[p_lo..p_hi]
            }
            Err(_) => &[],
        }
    }

    /// Serializes the database to a compact little-endian `.skdb` binary file.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        let f = File::create(path)
            .map_err(|e| format!("Failed to create DB {}: {}", path.display(), e))?;
        let mut w = BufWriter::with_capacity(1 << 20, f);

        write_all(&mut w, MAGIC)?;
        write_u32(&mut w, FORMAT_VERSION)?;
        write_u8(&mut w, self.k)?;
        write_u8(&mut w, self.mode.mode_byte())?;
        write_u64(&mut w, self.mode.param())?;
        write_u64(&mut w, self.global_max_hash)?;
        write_u32(&mut w, self.genomes.len() as u32)?;
        write_u64(&mut w, self.unique_hashes.len() as u64)?;
        write_u64(&mut w, self.postings.len() as u64)?;

        for g in &self.genomes {
            write_str(&mut w, &g.id)?;
            write_str(&mut w, &g.name)?;
            let lin_str = if g.lineage.is_empty() {
                String::new()
            } else {
                g.lineage.format_gtdb()
            };
            write_str(&mut w, &lin_str)?;
            write_u64(&mut w, g.seq_len)?;
            write_u32(&mut w, g.sketch_len)?;
            write_u64(&mut w, g.max_hash)?;
        }

        // Write arrays in bulk chunks for high throughput
        for &h in &self.unique_hashes {
            write_u64(&mut w, h)?;
        }
        for &off in &self.offsets {
            write_u64(&mut w, off)?;
        }
        for &g in &self.postings {
            write_u32(&mut w, g)?;
        }

        w.flush()
            .map_err(|e| format!("Failed to flush DB {}: {}", path.display(), e))?;
        Ok(())
    }

    /// Loads a `.skdb` database (plain or gzipped) and constructs the in-memory bucket index.
    pub fn load(path: &Path) -> Result<Self, String> {
        let raw = AnyReader::open(path)
            .map_err(|e| format!("Failed to open DB {}: {}", path.display(), e))?;
        let mut r = BufReader::with_capacity(1 << 20, raw);

        let mut magic = [0u8; 8];
        read_exact(&mut r, &mut magic)?;
        if &magic != MAGIC {
            return Err(format!("Invalid .skdb magic header in {}", path.display()));
        }
        let version = read_u32(&mut r)?;
        if version != FORMAT_VERSION {
            return Err(format!("Unsupported .skdb version: {}", version));
        }
        let k = read_u8(&mut r)?;
        let mode_byte = read_u8(&mut r)?;
        let param = read_u64(&mut r)?;
        let mode = SketchMode::from_parts(mode_byte, param)?;
        let global_max_hash = read_u64(&mut r)?;
        let n_genomes = read_u32(&mut r)? as usize;
        let n_unique = read_u64(&mut r)? as usize;
        let n_postings = read_u64(&mut r)? as usize;

        let mut genomes = Vec::with_capacity(n_genomes);
        for _ in 0..n_genomes {
            let id = read_str(&mut r)?;
            let name = read_str(&mut r)?;
            let lin_str = read_str(&mut r)?;
            let seq_len = read_u64(&mut r)?;
            let sketch_len = read_u32(&mut r)?;
            let max_hash = read_u64(&mut r)?;
            genomes.push(GenomeMeta {
                id,
                name,
                lineage: Lineage::parse(&lin_str),
                seq_len,
                sketch_len,
                max_hash,
            });
        }

        let mut unique_hashes = vec![0u64; n_unique];
        read_u64_slice(&mut r, &mut unique_hashes)?;

        let mut offsets = vec![0u64; n_unique + 1];
        read_u64_slice(&mut r, &mut offsets)?;

        let mut postings = vec![0u32; n_postings];
        read_u32_slice(&mut r, &mut postings)?;

        let bucket_offsets = build_buckets(&unique_hashes, global_max_hash);

        Ok(Self {
            k,
            mode,
            global_max_hash,
            genomes,
            unique_hashes,
            offsets,
            postings,
            bucket_offsets,
        })
    }

    /// Reconstructs per-genome sorted sketches from the inverted index (used by `dist --db`).
    pub fn reconstruct_sketches(&self) -> Vec<Sketch> {
        let mut sketches: Vec<Sketch> = self
            .genomes
            .iter()
            .map(|g| Sketch {
                hashes: Vec::with_capacity(g.sketch_len as usize),
                max_hash: g.max_hash,
                seq_len: g.seq_len,
            })
            .collect();

        for (i, &h) in self.unique_hashes.iter().enumerate() {
            let lo = self.offsets[i] as usize;
            let hi = self.offsets[i + 1] as usize;
            for &gid in &self.postings[lo..hi] {
                sketches[gid as usize].hashes.push(h);
            }
        }
        sketches
    }
}

#[inline]
fn bucket_for(h: u64, global_max_hash: u64) -> usize {
    let denom = (global_max_hash as u128) + 1;
    let b = ((h as u128) * (NUM_BUCKETS as u128) / denom) as usize;
    if b >= NUM_BUCKETS {
        NUM_BUCKETS - 1
    } else {
        b
    }
}

fn build_buckets(unique_hashes: &[u64], global_max_hash: u64) -> Vec<usize> {
    let mut bucket_offsets = vec![0usize; NUM_BUCKETS + 1];
    if unique_hashes.is_empty() {
        return bucket_offsets;
    }
    let mut cur_bucket = 0usize;
    for (idx, &h) in unique_hashes.iter().enumerate() {
        let b = bucket_for(h, global_max_hash);
        while cur_bucket < b {
            cur_bucket += 1;
            bucket_offsets[cur_bucket] = idx;
        }
    }
    while cur_bucket < NUM_BUCKETS {
        cur_bucket += 1;
        bucket_offsets[cur_bucket] = unique_hashes.len();
    }
    bucket_offsets
}

fn write_all<W: Write>(w: &mut W, bytes: &[u8]) -> Result<(), String> {
    w.write_all(bytes).map_err(|e| format!("Write error: {}", e))
}

fn write_u8<W: Write>(w: &mut W, v: u8) -> Result<(), String> {
    write_all(w, &[v])
}

fn write_u32<W: Write>(w: &mut W, v: u32) -> Result<(), String> {
    write_all(w, &v.to_le_bytes())
}

fn write_u64<W: Write>(w: &mut W, v: u64) -> Result<(), String> {
    write_all(w, &v.to_le_bytes())
}

fn write_str<W: Write>(w: &mut W, s: &str) -> Result<(), String> {
    let bytes = s.as_bytes();
    write_u32(w, bytes.len() as u32)?;
    write_all(w, bytes)
}

fn read_exact<R: Read>(r: &mut R, buf: &mut [u8]) -> Result<(), String> {
    r.read_exact(buf).map_err(|e| format!("Read error: {}", e))
}

fn read_u8<R: Read>(r: &mut R) -> Result<u8, String> {
    let mut b = [0u8; 1];
    read_exact(r, &mut b)?;
    Ok(b[0])
}

fn read_u32<R: Read>(r: &mut R) -> Result<u32, String> {
    let mut b = [0u8; 4];
    read_exact(r, &mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64<R: Read>(r: &mut R) -> Result<u64, String> {
    let mut b = [0u8; 8];
    read_exact(r, &mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn read_str<R: Read>(r: &mut R) -> Result<String, String> {
    let len = read_u32(r)? as usize;
    let mut buf = vec![0u8; len];
    read_exact(r, &mut buf)?;
    String::from_utf8(buf).map_err(|e| format!("Invalid UTF-8 in .skdb: {}", e))
}

fn read_u64_slice<R: Read>(r: &mut R, out: &mut [u64]) -> Result<(), String> {
    let mut raw = vec![0u8; (out.len().min(65536)) * 8];
    let mut pos = 0usize;
    while pos < out.len() {
        let take = (out.len() - pos).min(65536);
        let bytes = &mut raw[..take * 8];
        read_exact(r, bytes)?;
        for i in 0..take {
            let chunk: [u8; 8] = bytes[i * 8..(i + 1) * 8].try_into().unwrap();
            out[pos + i] = u64::from_le_bytes(chunk);
        }
        pos += take;
    }
    Ok(())
}

fn read_u32_slice<R: Read>(r: &mut R, out: &mut [u32]) -> Result<(), String> {
    let mut raw = vec![0u8; (out.len().min(65536)) * 4];
    let mut pos = 0usize;
    while pos < out.len() {
        let take = (out.len() - pos).min(65536);
        let bytes = &mut raw[..take * 4];
        read_exact(r, bytes)?;
        for i in 0..take {
            let chunk: [u8; 4] = bytes[i * 4..(i + 1) * 4].try_into().unwrap();
            out[pos + i] = u32::from_le_bytes(chunk);
        }
        pos += take;
    }
    Ok(())
}
