//! Compact binary `.gtdb` reference database with CSR inverted FracMinHash indices
//! for DNA 31-mers, exact amino-acid 7-mers, and Murphy-10 reduced 10-mers.

use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::sketch::{DnaSketch, ProteinSketch};
use crate::taxonomy::{Domain, TaxLineage};

const MAGIC_HEADER: &[u8; 8] = b"GTDBPL01";
const MAGIC_FOOTER: &[u8; 8] = b"ENDGTDB1";
const FORMAT_VERSION: u32 = 1;

/// Metadata for a single reference genome stored inside a `.gtdb` database.
#[derive(Debug, Clone)]
pub struct GtdbRefEntry {
    pub genome_id: String,
    pub taxonomy: TaxLineage,
    pub domain: Domain,
    pub ani_radius: f32,
    pub genome_bp: u64,
    pub protein_aa: u64,
    pub dna_sketch_len: u32,
    pub aa_exact_len: u32,
    pub aa_red_len: u32,
}

/// CSR inverted index mapping sorted keys `K` to sorted slices of `ref_id: u32`.
#[derive(Debug, Clone)]
pub struct InvertedIndex<K> {
    pub keys: Vec<K>,
    pub offsets: Vec<u64>,
    pub postings: Vec<u32>,
}

impl<K: Ord + Copy> InvertedIndex<K> {
    pub fn empty() -> Self {
        Self {
            keys: Vec::new(),
            offsets: vec![0],
            postings: Vec::new(),
        }
    }

    /// Builds a compact CSR inverted index from `(key, ref_id)` pairs.
    pub fn from_pairs(mut pairs: Vec<(K, u32)>) -> Self {
        if pairs.is_empty() {
            return Self::empty();
        }
        pairs.sort_unstable();
        pairs.dedup();

        let mut keys = Vec::new();
        let mut offsets = Vec::new();
        let mut postings = Vec::with_capacity(pairs.len());

        let mut i = 0;
        while i < pairs.len() {
            let k = pairs[i].0;
            keys.push(k);
            offsets.push(postings.len() as u64);
            while i < pairs.len() && pairs[i].0 == k {
                postings.push(pairs[i].1);
                i += 1;
            }
        }
        offsets.push(postings.len() as u64);

        Self {
            keys,
            offsets,
            postings,
        }
    }

    #[inline]
    pub fn posting_slice(&self, key_idx: usize) -> &[u32] {
        let s = self.offsets[key_idx] as usize;
        let e = self.offsets[key_idx + 1] as usize;
        &self.postings[s..e]
    }

    /// Accumulates per-reference hit counts for a sorted slice of unique query keys,
    /// switching between binary search (sparse) and two-pointer merge (dense).
    pub fn accumulate_hits(&self, sorted_query: &[K], num_refs: usize) -> Vec<u32> {
        let mut counts = vec![0u32; num_refs];
        if sorted_query.is_empty() || self.keys.is_empty() {
            return counts;
        }
        if sorted_query.len().saturating_mul(16) < self.keys.len() {
            let mut lo = 0usize;
            for &qk in sorted_query {
                if let Ok(rel) = self.keys[lo..].binary_search(&qk) {
                    let idx = lo + rel;
                    for &rid in self.posting_slice(idx) {
                        counts[rid as usize] += 1;
                    }
                    lo = idx + 1;
                } else {
                    // Advance lower bound to keep search windows shrinking.
                    lo += self.keys[lo..].partition_point(|&dk| dk < qk);
                    if lo >= self.keys.len() {
                        break;
                    }
                }
            }
        } else {
            let mut qi = 0usize;
            let mut di = 0usize;
            while qi < sorted_query.len() && di < self.keys.len() {
                let qk = sorted_query[qi];
                let dk = self.keys[di];
                if qk == dk {
                    for &rid in self.posting_slice(di) {
                        counts[rid as usize] += 1;
                    }
                    qi += 1;
                    di += 1;
                } else if qk < dk {
                    qi += 1;
                } else {
                    di += 1;
                }
            }
        }
        counts
    }
}

/// Complete binary `.gtdb` database loaded in memory for multi-threaded classification.
#[derive(Debug, Clone)]
pub struct GtdbDatabase {
    pub dna_k: u32,
    pub dna_scale: u64,
    pub aa_exact_k: u32,
    pub aa_red_k: u32,
    pub aa_scale: u64,
    pub marker_mode: bool,
    pub refs: Vec<GtdbRefEntry>,
    pub dna_index: InvertedIndex<u64>,
    pub aa_exact_index: InvertedIndex<u32>,
    pub aa_red_index: InvertedIndex<u64>,
}

/// Pre-sketched reference genome ready to be indexed into a `GtdbDatabase`.
pub struct SketchedRef {
    pub genome_id: String,
    pub taxonomy: TaxLineage,
    pub ani_radius: f32,
    pub dna: DnaSketch,
    pub protein: ProteinSketch,
}

impl GtdbDatabase {
    /// Builds a `GtdbDatabase` from sketched reference genomes.
    pub fn build(
        dna_k: u32,
        dna_scale: u64,
        aa_scale: u64,
        sketched: Vec<SketchedRef>,
    ) -> Self {
        let mut refs = Vec::with_capacity(sketched.len());
        let mut dna_pairs: Vec<(u64, u32)> = Vec::new();
        let mut aa7_pairs: Vec<(u32, u32)> = Vec::new();
        let mut aar10_pairs: Vec<(u64, u32)> = Vec::new();
        let mut aa_totals: Vec<u64> = Vec::with_capacity(sketched.len());

        for (idx, item) in sketched.into_iter().enumerate() {
            let rid = idx as u32;
            let domain = item.taxonomy.domain();
            aa_totals.push(item.protein.total_aa);

            for h in &item.dna.hashes {
                dna_pairs.push((*h, rid));
            }
            for &c in &item.protein.exact7 {
                aa7_pairs.push((c, rid));
            }
            for &c in &item.protein.red10 {
                aar10_pairs.push((c, rid));
            }

            refs.push(GtdbRefEntry {
                genome_id: item.genome_id,
                taxonomy: item.taxonomy,
                domain,
                ani_radius: item.ani_radius,
                genome_bp: item.dna.total_bp,
                protein_aa: item.protein.total_aa,
                dna_sketch_len: item.dna.hashes.len() as u32,
                aa_exact_len: item.protein.exact7.len() as u32,
                aa_red_len: item.protein.red10.len() as u32,
            });
        }

        // Auto-detect marker-protein-only databases (< 80,000 median aa per genome).
        aa_totals.sort_unstable();
        let median_aa = if aa_totals.is_empty() {
            0
        } else {
            aa_totals[aa_totals.len() / 2]
        };
        let marker_mode = median_aa > 0 && median_aa < 80_000;

        Self {
            dna_k,
            dna_scale,
            aa_exact_k: 7,
            aa_red_k: 10,
            aa_scale,
            marker_mode,
            refs,
            dna_index: InvertedIndex::from_pairs(dna_pairs),
            aa_exact_index: InvertedIndex::from_pairs(aa7_pairs),
            aa_red_index: InvertedIndex::from_pairs(aar10_pairs),
        }
    }

    /// Serializes the database to a compact little-endian binary `.gtdb` file.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        let file = File::create(path)
            .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
        let mut w = BufWriter::with_capacity(512 * 1024, file);

        w.write_all(MAGIC_HEADER).map_err(io_err)?;
        write_u32(&mut w, FORMAT_VERSION)?;
        write_u32(&mut w, self.dna_k)?;
        write_u64(&mut w, self.dna_scale)?;
        write_u32(&mut w, self.aa_exact_k)?;
        write_u32(&mut w, self.aa_red_k)?;
        write_u64(&mut w, self.aa_scale)?;
        w.write_all(&[if self.marker_mode { 1u8 } else { 0u8 }])
            .map_err(io_err)?;
        write_u32(&mut w, self.refs.len() as u32)?;

        for r in &self.refs {
            write_str(&mut w, &r.genome_id)?;
            write_str(&mut w, &r.taxonomy.to_gtdb_string())?;
            w.write_all(&[r.domain.as_u8()]).map_err(io_err)?;
            write_f32(&mut w, r.ani_radius)?;
            write_u64(&mut w, r.genome_bp)?;
            write_u64(&mut w, r.protein_aa)?;
            write_u32(&mut w, r.dna_sketch_len)?;
            write_u32(&mut w, r.aa_exact_len)?;
            write_u32(&mut w, r.aa_red_len)?;
        }

        write_index_u64(&mut w, &self.dna_index)?;
        write_index_u32(&mut w, &self.aa_exact_index)?;
        write_index_u64(&mut w, &self.aa_red_index)?;
        w.write_all(MAGIC_FOOTER).map_err(io_err)?;
        w.flush().map_err(io_err)?;
        Ok(())
    }

    /// Loads a `.gtdb` binary database from disk.
    pub fn load(path: &Path) -> Result<Self, String> {
        let file =
            File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
        let mut r = BufReader::with_capacity(512 * 1024, file);

        let mut magic = [0u8; 8];
        r.read_exact(&mut magic).map_err(io_err)?;
        if &magic != MAGIC_HEADER {
            return Err(format!("invalid .gtdb magic header in {}", path.display()));
        }
        let version = read_u32(&mut r)?;
        if version != FORMAT_VERSION {
            return Err(format!("unsupported .gtdb format version {}", version));
        }

        let dna_k = read_u32(&mut r)?;
        let dna_scale = read_u64(&mut r)?;
        let aa_exact_k = read_u32(&mut r)?;
        let aa_red_k = read_u32(&mut r)?;
        let aa_scale = read_u64(&mut r)?;
        let mut mode_byte = [0u8; 1];
        r.read_exact(&mut mode_byte).map_err(io_err)?;
        let marker_mode = mode_byte[0] != 0;
        let num_refs = read_u32(&mut r)? as usize;

        let mut refs = Vec::with_capacity(num_refs);
        for _ in 0..num_refs {
            let genome_id = read_str(&mut r)?;
            let tax_raw = read_str(&mut r)?;
            let taxonomy = TaxLineage::parse(&tax_raw)?;
            let mut dom_b = [0u8; 1];
            r.read_exact(&mut dom_b).map_err(io_err)?;
            let domain = Domain::from_u8(dom_b[0]);
            let ani_radius = read_f32(&mut r)?;
            let genome_bp = read_u64(&mut r)?;
            let protein_aa = read_u64(&mut r)?;
            let dna_sketch_len = read_u32(&mut r)?;
            let aa_exact_len = read_u32(&mut r)?;
            let aa_red_len = read_u32(&mut r)?;
            refs.push(GtdbRefEntry {
                genome_id,
                taxonomy,
                domain,
                ani_radius,
                genome_bp,
                protein_aa,
                dna_sketch_len,
                aa_exact_len,
                aa_red_len,
            });
        }

        let dna_index = read_index_u64(&mut r)?;
        let aa_exact_index = read_index_u32(&mut r)?;
        let aa_red_index = read_index_u64(&mut r)?;

        let mut footer = [0u8; 8];
        r.read_exact(&mut footer).map_err(io_err)?;
        if &footer != MAGIC_FOOTER {
            return Err(format!("corrupt .gtdb footer in {}", path.display()));
        }

        Ok(Self {
            dna_k,
            dna_scale,
            aa_exact_k,
            aa_red_k,
            aa_scale,
            marker_mode,
            refs,
            dna_index,
            aa_exact_index,
            aa_red_index,
        })
    }
}

fn io_err(e: std::io::Error) -> String {
    format!("I/O error: {}", e)
}

fn write_u32<W: Write>(w: &mut W, v: u32) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(io_err)
}

fn write_u64<W: Write>(w: &mut W, v: u64) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(io_err)
}

fn write_f32<W: Write>(w: &mut W, v: f32) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(io_err)
}

fn write_str<W: Write>(w: &mut W, s: &str) -> Result<(), String> {
    let bytes = s.as_bytes();
    write_u32(w, bytes.len() as u32)?;
    w.write_all(bytes).map_err(io_err)
}

fn read_u32<R: Read>(r: &mut R) -> Result<u32, String> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf).map_err(io_err)?;
    Ok(u32::from_le_bytes(buf))
}

fn read_u64<R: Read>(r: &mut R) -> Result<u64, String> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf).map_err(io_err)?;
    Ok(u64::from_le_bytes(buf))
}

fn read_f32<R: Read>(r: &mut R) -> Result<f32, String> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf).map_err(io_err)?;
    Ok(f32::from_le_bytes(buf))
}

fn read_str<R: Read>(r: &mut R) -> Result<String, String> {
    let len = read_u32(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf).map_err(io_err)?;
    String::from_utf8(buf).map_err(|e| format!("invalid UTF-8 string in .gtdb: {}", e))
}

fn write_index_u64<W: Write>(w: &mut W, idx: &InvertedIndex<u64>) -> Result<(), String> {
    write_u64(w, idx.keys.len() as u64)?;
    write_u64(w, idx.postings.len() as u64)?;
    for &k in &idx.keys {
        write_u64(w, k)?;
    }
    for &off in &idx.offsets {
        write_u64(w, off)?;
    }
    for &p in &idx.postings {
        write_u32(w, p)?;
    }
    Ok(())
}

fn read_index_u64<R: Read>(r: &mut R) -> Result<InvertedIndex<u64>, String> {
    let n_keys = read_u64(r)? as usize;
    let n_post = read_u64(r)? as usize;
    let mut keys = Vec::with_capacity(n_keys);
    for _ in 0..n_keys {
        keys.push(read_u64(r)?);
    }
    let mut offsets = Vec::with_capacity(n_keys + 1);
    for _ in 0..=n_keys {
        offsets.push(read_u64(r)?);
    }
    let mut postings = Vec::with_capacity(n_post);
    for _ in 0..n_post {
        postings.push(read_u32(r)?);
    }
    Ok(InvertedIndex {
        keys,
        offsets,
        postings,
    })
}

fn write_index_u32<W: Write>(w: &mut W, idx: &InvertedIndex<u32>) -> Result<(), String> {
    write_u64(w, idx.keys.len() as u64)?;
    write_u64(w, idx.postings.len() as u64)?;
    for &k in &idx.keys {
        write_u32(w, k)?;
    }
    for &off in &idx.offsets {
        write_u64(w, off)?;
    }
    for &p in &idx.postings {
        write_u32(w, p)?;
    }
    Ok(())
}

fn read_index_u32<R: Read>(r: &mut R) -> Result<InvertedIndex<u32>, String> {
    let n_keys = read_u64(r)? as usize;
    let n_post = read_u64(r)? as usize;
    let mut keys = Vec::with_capacity(n_keys);
    for _ in 0..n_keys {
        keys.push(read_u32(r)?);
    }
    let mut offsets = Vec::with_capacity(n_keys + 1);
    for _ in 0..=n_keys {
        offsets.push(read_u64(r)?);
    }
    let mut postings = Vec::with_capacity(n_post);
    for _ in 0..n_post {
        postings.push(read_u32(r)?);
    }
    Ok(InvertedIndex {
        keys,
        offsets,
        postings,
    })
}
