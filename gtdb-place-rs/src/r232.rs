//! Scalable full-GTDB-r232 binary index (`.gtdb232`, format v2) and two-stage classifier:
//! - Stage 1: Lossless 42-bit 21-mer DNA ANI + heterogeneous-fragment ZTP-MLE AF screen
//!   indexed directly from GTDB-Tk `skani/database/markers.bin` across all 199,923 species reps.
//! - Stage 2: Domain-separated `bac120` + `ar53` marker-protein AAI (exact 7-mer + Murphy-10
//!   9-mer) and RED-calibrated top-k clade LCA placement for novel species and higher ranks.

use std::collections::HashMap;
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;
use std::time::Instant;

use crate::classify::{ClassifyConfig, PlacementResult, RED_AAI_WARNING};
use crate::db::GtdbRefEntry;
use crate::domain::score_domain_markers;
use crate::io::{read_fasta, read_metadata_red, read_radii_tsv, read_taxonomy_tsv, FastaRecord};
use crate::orf::{call_orfs, detect_translation_table};
use crate::sketch::{mix64, sketch_proteins_compact, sketch_ungapped_msa_into, AniEstimate};
use crate::taxonomy::{Domain, RankThresholds, TaxLineage, RANK_PREFIXES};

const MAGIC_V2_HEADER: &[u8; 8] = b"GTDBPL02";
const MAGIC_V2_FOOTER: &[u8; 8] = b"ENDGTDB2";
const FORMAT_V2_VERSION: u32 = 2;

/// Number of top-16-bit buckets partitioning the 42-bit canonical 21-mer key space.
const DNA_NUM_BUCKETS: usize = 1 << 16;
const DNA_LO_MASK: u64 = (1u64 << 26) - 1;

/// Fragment length in bp used for heterogeneous-fragment ZTP-MLE ANI/AF estimation.
const R232_FRAG_BP: usize = 15_000;

/// Effective 21-mer survival exponent accounting for prokaryotic codon-3 / rate-heterogeneity
/// mutation clustering (`E[a^21] > E[a]^21` by Jensen's inequality).
const K_EFF_DNA21: f64 = 18.2;

/// Effective bp-per-marker ratio observed in GTDB-Tk r232 `skani/database/markers.bin`.
const SKANI_NOMINAL_BP_PER_MARKER: f64 = 1015.0;

/// Bloom filter size in bits (2^29 bits = 64 MB) enabled for large (>100k keys) DNA indices.
const BLOOM_BITS: usize = 1 << 29;
const BLOOM_WORDS: usize = BLOOM_BITS / 64;
const BLOOM_MASK: usize = BLOOM_BITS - 1;
const BLOOM_MIN_KEYS: usize = 100_000;

/// Fixed byte length of the skani `SketchParams` header in `markers.bin` (v0.3.1).
const SKANI_MARKERS_HEADER_BYTES: usize = 626;
/// Fixed trailing bytes per `Sketch` entry after `marker_seeds` in `markers.bin`.
const SKANI_MARKERS_TAIL_BYTES: usize = 34;

/// Configuration for building a `.gtdb232` binary index from a GTDB-Tk r232 directory.
#[derive(Debug, Clone)]
pub struct BuildR232Config {
    pub dna_sub: u64,
    pub aa_scale_bac: u64,
    pub aa_scale_arc: u64,
    pub threads: usize,
}

impl Default for BuildR232Config {
    fn default() -> Self {
        Self {
            dna_sub: 3,
            aa_scale_bac: 50,
            aa_scale_arc: 12,
            threads: 2,
        }
    }
}

/// Checks whether a database file begins with the v2 `.gtdb232` magic header (`GTDBPL02`).
pub fn is_v2_database(path: &Path) -> Result<bool, String> {
    let mut f =
        File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
    let mut magic = [0u8; 8];
    f.read_exact(&mut magic)
        .map_err(|e| format!("failed to read magic header from {}: {}", path.display(), e))?;
    Ok(&magic == MAGIC_V2_HEADER)
}

/// Deterministic subsample predicate for 42-bit canonical 21-mers from `markers.bin`.
#[inline]
pub fn passes_dna_sub(kmer21: u64, dna_sub: u64) -> bool {
    if dna_sub <= 1 {
        return true;
    }
    mix64(kmer21) % dna_sub == 0
}

/// Lossless bucketed 42-bit canonical 21-mer CSR inverted index with optional 64 MB Bloom filter.
#[derive(Debug, Clone)]
pub struct BucketedDnaIndex {
    pub bucket_offsets: Vec<u32>,
    pub key_lo: Vec<u32>,
    pub posting_offsets: Vec<u32>,
    pub postings: Vec<u32>,
    pub bloom: Vec<u64>,
}

impl BucketedDnaIndex {
    pub fn empty() -> Self {
        Self {
            bucket_offsets: vec![0u32; DNA_NUM_BUCKETS + 1],
            key_lo: Vec::new(),
            posting_offsets: vec![0u32],
            postings: Vec::new(),
            bloom: Vec::new(),
        }
    }

    /// Builds a `BucketedDnaIndex` from bit-packed `u64` pairs `(kmer21 << 22) | rid`.
    pub fn from_packed_pairs(mut pairs: Vec<u64>) -> Self {
        if pairs.is_empty() {
            return Self::empty();
        }
        pairs.sort_unstable();
        pairs.dedup();

        // Count unique keys and bucket sizes in one linear scan.
        let mut bucket_counts = vec![0u32; DNA_NUM_BUCKETS];
        let mut n_unique = 0usize;
        let mut prev_k: u64 = u64::MAX;
        for &p in &pairs {
            let k = p >> 22;
            if k != prev_k {
                bucket_counts[(k >> 26) as usize] += 1;
                n_unique += 1;
                prev_k = k;
            }
        }

        let mut bucket_offsets = vec![0u32; DNA_NUM_BUCKETS + 1];
        for b in 0..DNA_NUM_BUCKETS {
            bucket_offsets[b + 1] = bucket_offsets[b] + bucket_counts[b];
        }

        let mut key_lo = Vec::with_capacity(n_unique);
        let mut posting_offsets = Vec::with_capacity(n_unique + 1);
        let mut postings = Vec::with_capacity(pairs.len());

        let mut i = 0usize;
        while i < pairs.len() {
            let k = pairs[i] >> 22;
            key_lo.push((k & DNA_LO_MASK) as u32);
            posting_offsets.push(postings.len() as u32);
            while i < pairs.len() && (pairs[i] >> 22) == k {
                postings.push((pairs[i] & 0x003f_ffff) as u32);
                i += 1;
            }
        }
        posting_offsets.push(postings.len() as u32);

        let mut idx = Self {
            bucket_offsets,
            key_lo,
            posting_offsets,
            postings,
            bloom: Vec::new(),
        };
        idx.rebuild_bloom();
        idx
    }

    /// Builds a 2-hash 64 MB Bloom filter over all indexed 42-bit 21-mers when large enough.
    pub fn rebuild_bloom(&mut self) {
        if self.key_lo.len() < BLOOM_MIN_KEYS {
            self.bloom.clear();
            return;
        }
        let mut bits = vec![0u64; BLOOM_WORDS];
        for b in 0..DNA_NUM_BUCKETS {
            let s = self.bucket_offsets[b] as usize;
            let e = self.bucket_offsets[b + 1] as usize;
            let hi = (b as u64) << 26;
            for &lo in &self.key_lo[s..e] {
                let kmer = hi | (lo as u64);
                let h = mix64(kmer);
                let b1 = ((h >> 3) as usize) & BLOOM_MASK;
                let b2 = ((h >> 33) as usize) & BLOOM_MASK;
                bits[b1 >> 6] |= 1u64 << (b1 & 63);
                bits[b2 >> 6] |= 1u64 << (b2 & 63);
            }
        }
        self.bloom = bits;
    }

    #[inline]
    pub fn posting_slice(&self, key_idx: usize) -> &[u32] {
        let s = self.posting_offsets[key_idx] as usize;
        let e = self.posting_offsets[key_idx + 1] as usize;
        &self.postings[s..e]
    }

    /// Looks up a 42-bit canonical 21-mer given its precomputed `h = mix64(kmer21)`.
    #[inline]
    pub fn find_key_with_hash(&self, kmer21: u64, h: u64) -> Option<u32> {
        if !self.bloom.is_empty() {
            let b1 = ((h >> 3) as usize) & BLOOM_MASK;
            if (self.bloom[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
                return None;
            }
            let b2 = ((h >> 33) as usize) & BLOOM_MASK;
            if (self.bloom[b2 >> 6] & (1u64 << (b2 & 63))) == 0 {
                return None;
            }
        }
        let b = (kmer21 >> 26) as usize;
        let s = self.bucket_offsets[b] as usize;
        let e = self.bucket_offsets[b + 1] as usize;
        if s == e {
            return None;
        }
        let lo = (kmer21 & DNA_LO_MASK) as u32;
        self.key_lo[s..e].binary_search(&lo).ok().map(|rel| (s + rel) as u32)
    }

    fn write_to<W: Write>(&self, w: &mut W) -> Result<(), String> {
        write_u32(w, DNA_NUM_BUCKETS as u32)?;
        write_u32(w, self.key_lo.len() as u32)?;
        write_u32(w, self.postings.len() as u32)?;
        write_u32_slice_bulk(w, &self.bucket_offsets)?;
        write_u32_slice_bulk(w, &self.key_lo)?;
        write_u32_slice_bulk(w, &self.posting_offsets)?;
        write_u32_slice_bulk(w, &self.postings)?;
        Ok(())
    }

    fn read_from<R: Read>(r: &mut R) -> Result<Self, String> {
        let nb = read_u32(r)? as usize;
        if nb != DNA_NUM_BUCKETS {
            return Err(format!("unexpected DNA bucket count {} (expected {})", nb, DNA_NUM_BUCKETS));
        }
        let n_keys = read_u32(r)? as usize;
        let n_post = read_u32(r)? as usize;
        let bucket_offsets = read_u32_vec_bulk(r, nb + 1)?;
        let key_lo = read_u32_vec_bulk(r, n_keys)?;
        let posting_offsets = read_u32_vec_bulk(r, n_keys + 1)?;
        let postings = read_u32_vec_bulk(r, n_post)?;
        let mut idx = Self {
            bucket_offsets,
            key_lo,
            posting_offsets,
            postings,
            bloom: Vec::new(),
        };
        idx.rebuild_bloom();
        Ok(idx)
    }
}

/// Compact CSR inverted index mapping sorted `u32` protein k-mer keys to `u32` domain-local ref IDs
/// using `u32` posting offsets (4 bytes/key).
#[derive(Debug, Clone)]
pub struct CompactU32Index {
    pub keys: Vec<u32>,
    pub offsets: Vec<u32>,
    pub postings: Vec<u32>,
}

impl CompactU32Index {
    pub fn empty() -> Self {
        Self {
            keys: Vec::new(),
            offsets: vec![0u32],
            postings: Vec::new(),
        }
    }

    /// Builds a `CompactU32Index` from bit-packed `u64` pairs `((key as u64) << 32) | rid`.
    pub fn from_packed_pairs(mut pairs: Vec<u64>) -> Self {
        if pairs.is_empty() {
            return Self::empty();
        }
        pairs.sort_unstable();
        pairs.dedup();

        let mut n_unique = 0usize;
        let mut prev_k: u64 = u64::MAX;
        for &p in &pairs {
            let k = p >> 32;
            if k != prev_k {
                n_unique += 1;
                prev_k = k;
            }
        }

        let mut keys = Vec::with_capacity(n_unique);
        let mut offsets = Vec::with_capacity(n_unique + 1);
        let mut postings = Vec::with_capacity(pairs.len());

        let mut i = 0usize;
        while i < pairs.len() {
            let k = (pairs[i] >> 32) as u32;
            keys.push(k);
            offsets.push(postings.len() as u32);
            while i < pairs.len() && (pairs[i] >> 32) as u32 == k {
                postings.push(pairs[i] as u32);
                i += 1;
            }
        }
        offsets.push(postings.len() as u32);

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

    /// Accumulates per-reference hit counts for a sorted unique slice of `u32` query keys.
    pub fn accumulate_hits(&self, sorted_query: &[u32], num_refs: usize) -> Vec<u32> {
        let mut counts = vec![0u32; num_refs];
        if sorted_query.is_empty() || self.keys.is_empty() || num_refs == 0 {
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

    fn write_to<W: Write>(&self, w: &mut W) -> Result<(), String> {
        write_u32(w, self.keys.len() as u32)?;
        write_u32(w, self.postings.len() as u32)?;
        write_u32_slice_bulk(w, &self.keys)?;
        write_u32_slice_bulk(w, &self.offsets)?;
        write_u32_slice_bulk(w, &self.postings)?;
        Ok(())
    }

    fn read_from<R: Read>(r: &mut R) -> Result<Self, String> {
        let n_keys = read_u32(r)? as usize;
        let n_post = read_u32(r)? as usize;
        let keys = read_u32_vec_bulk(r, n_keys)?;
        let offsets = read_u32_vec_bulk(r, n_keys + 1)?;
        let postings = read_u32_vec_bulk(r, n_post)?;
        Ok(Self {
            keys,
            offsets,
            postings,
        })
    }
}

/// Complete full-GTDB-r232 binary database loaded in memory (`< 4.5 GB` RSS for all 199,923 reps).
#[derive(Debug, Clone)]
pub struct GtdbR232Database {
    pub dna_k: u32,
    pub dna_base_scale: u64,
    pub dna_sub: u64,
    pub aa_scale_bac: u64,
    pub aa_scale_arc: u64,
    pub num_bac: usize,
    pub num_arc: usize,
    pub red_bac: [f64; 7],
    pub red_arc: [f64; 7],
    /// Reference metadata ordered with Bacteria in `0..num_bac` and Archaea in `num_bac..refs.len()`.
    pub refs: Vec<GtdbRefEntry>,
    pub dna_index: BucketedDnaIndex,
    pub bac7_index: CompactU32Index,
    pub bac9_index: CompactU32Index,
    pub arc7_index: CompactU32Index,
    pub arc9_index: CompactU32Index,
}

/// Summary statistics returned by `build_gtdb_r232`.
#[derive(Debug, Clone)]
pub struct BuildR232Stats {
    pub num_refs: usize,
    pub num_bac: usize,
    pub num_arc: usize,
    pub dna_keys: usize,
    pub dna_postings: usize,
    pub bac7_keys: usize,
    pub bac7_postings: usize,
    pub bac9_keys: usize,
    pub bac9_postings: usize,
    pub arc7_keys: usize,
    pub arc7_postings: usize,
    pub arc9_keys: usize,
    pub arc9_postings: usize,
    pub size_bytes: u64,
    pub elapsed_s: f64,
}

impl GtdbR232Database {
    /// Serializes an in-memory `GtdbR232Database` to disk in `.gtdb232` v2 binary format.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
            }
        }
        let mut file = File::create(path)
            .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
        {
            let mut w = BufWriter::with_capacity(2 * 1024 * 1024, &mut file);
            write_v2_header(
                &mut w,
                self.dna_k,
                self.dna_base_scale,
                self.dna_sub,
                self.aa_scale_bac,
                self.aa_scale_arc,
                self.num_bac as u32,
                self.num_arc as u32,
                &self.red_bac,
                &self.red_arc,
                0,
            )?;
            self.dna_index.write_to(&mut w)?;
            self.bac7_index.write_to(&mut w)?;
            self.bac9_index.write_to(&mut w)?;
            self.arc7_index.write_to(&mut w)?;
            self.arc9_index.write_to(&mut w)?;
            w.flush().map_err(io_err)?;
        }
        let meta_offset = file.stream_position().map_err(io_err)?;
        {
            let mut w = BufWriter::with_capacity(2 * 1024 * 1024, &mut file);
            write_ref_meta_table(&mut w, &self.refs)?;
            w.write_all(MAGIC_V2_FOOTER).map_err(io_err)?;
            w.flush().map_err(io_err)?;
        }
        file.seek(SeekFrom::Start(0)).map_err(io_err)?;
        write_v2_header(
            &mut file,
            self.dna_k,
            self.dna_base_scale,
            self.dna_sub,
            self.aa_scale_bac,
            self.aa_scale_arc,
            self.num_bac as u32,
            self.num_arc as u32,
            &self.red_bac,
            &self.red_arc,
            meta_offset,
        )?;
        file.flush().map_err(io_err)?;
        Ok(())
    }

    /// Loads a `.gtdb232` v2 binary database from disk using bulk little-endian reads.
    pub fn load(path: &Path) -> Result<Self, String> {
        let file =
            File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
        let mut r = BufReader::with_capacity(2 * 1024 * 1024, file);

        let mut magic = [0u8; 8];
        r.read_exact(&mut magic).map_err(io_err)?;
        if &magic != MAGIC_V2_HEADER {
            return Err(format!("invalid .gtdb232 magic header in {}", path.display()));
        }
        let version = read_u32(&mut r)?;
        if version != FORMAT_V2_VERSION {
            return Err(format!("unsupported .gtdb232 format version {}", version));
        }

        let dna_k = read_u32(&mut r)?;
        let dna_base_scale = read_u64(&mut r)?;
        let dna_sub = read_u64(&mut r)?;
        let aa_scale_bac = read_u64(&mut r)?;
        let aa_scale_arc = read_u64(&mut r)?;
        let num_bac = read_u32(&mut r)? as usize;
        let num_arc = read_u32(&mut r)? as usize;

        let mut red_bac = [0.0f64; 7];
        for v in &mut red_bac {
            *v = read_f64(&mut r)?;
        }
        let mut red_arc = [0.0f64; 7];
        for v in &mut red_arc {
            *v = read_f64(&mut r)?;
        }
        let _meta_offset = read_u64(&mut r)?;

        let dna_index = BucketedDnaIndex::read_from(&mut r)?;
        let bac7_index = CompactU32Index::read_from(&mut r)?;
        let bac9_index = CompactU32Index::read_from(&mut r)?;
        let arc7_index = CompactU32Index::read_from(&mut r)?;
        let arc9_index = CompactU32Index::read_from(&mut r)?;

        let refs = read_ref_meta_table(&mut r, num_bac + num_arc)?;

        let mut footer = [0u8; 8];
        r.read_exact(&mut footer).map_err(io_err)?;
        if &footer != MAGIC_V2_FOOTER {
            return Err(format!("corrupt .gtdb232 footer in {}", path.display()));
        }

        Ok(Self {
            dna_k,
            dna_base_scale,
            dna_sub,
            aa_scale_bac,
            aa_scale_arc,
            num_bac,
            num_arc,
            red_bac,
            red_arc,
            refs,
            dna_index,
            bac7_index,
            bac9_index,
            arc7_index,
            arc9_index,
        })
    }

    /// Interpolates RED in `[0.0, 1.0]` using the GTDB r232 rank RED medians stored in this DB.
    pub fn estimate_red(&self, aai: f64, domain: Domain, thresholds: &RankThresholds) -> f64 {
        let red_anchors = match domain {
            Domain::Archaea => &self.red_arc,
            _ => &self.red_bac,
        };
        let aai_anchors = [
            25.0,
            thresholds.phylum_aai,
            thresholds.class_aai,
            thresholds.order_aai,
            thresholds.family_aai,
            thresholds.genus_aai,
            98.5,
        ];
        if aai <= aai_anchors[0] {
            return 0.0;
        }
        if aai >= aai_anchors[6] {
            return 1.0;
        }
        for i in 0..6 {
            if aai >= aai_anchors[i] && aai <= aai_anchors[i + 1] {
                let span = (aai_anchors[i + 1] - aai_anchors[i]).max(1e-6);
                let frac = (aai - aai_anchors[i]) / span;
                return (red_anchors[i] + frac * (red_anchors[i + 1] - red_anchors[i]))
                    .clamp(0.0, 1.0);
            }
        }
        0.0
    }
}

/// Streams a GTDB-Tk r232 directory directly into a compact `.gtdb232` binary index while keeping
/// peak build RAM bounded (dropping each large index immediately after writing its section).
pub fn build_gtdb_r232(
    gtdbtk_db_dir: &Path,
    out_path: &Path,
    cfg: &BuildR232Config,
) -> Result<BuildR232Stats, String> {
    let t0 = Instant::now();
    let tax_path = gtdbtk_db_dir.join("taxonomy/gtdb_taxonomy.tsv");
    let radii_path = gtdbtk_db_dir.join("radii/gtdb_radii.tsv");
    let meta_path = gtdbtk_db_dir.join("metadata/metadata.txt");
    let markers_path = gtdbtk_db_dir.join("skani/database/markers.bin");
    let bac_msa_path = gtdbtk_db_dir.join("msa/gtdb_r232_bac120.faa");
    let arc_msa_path = gtdbtk_db_dir.join("msa/gtdb_r232_ar53.faa");

    eprintln!(
        "[INFO] Loading GTDB r232 taxonomy, radii, and RED metadata from {}...",
        gtdbtk_db_dir.display()
    );
    let tax_map = read_taxonomy_tsv(&tax_path)?;
    let (radii_by_genome, radii_by_species) = if radii_path.exists() {
        read_radii_tsv(&radii_path)?
    } else {
        (HashMap::new(), HashMap::new())
    };
    let (red_bac, red_arc) = if meta_path.exists() {
        read_metadata_red(&meta_path)?
    } else {
        (crate::taxonomy::RED_BAC_R232, crate::taxonomy::RED_ARC_R232)
    };

    // Partition references deterministically: Bacteria first (0..num_bac), Archaea second.
    let mut bac_entries: Vec<GtdbRefEntry> = Vec::new();
    let mut arc_entries: Vec<GtdbRefEntry> = Vec::new();
    for (gid, tax_str) in tax_map {
        let lineage = TaxLineage::parse(&tax_str)?;
        let domain = lineage.domain();
        let radius = radii_by_genome
            .get(&gid)
            .copied()
            .or_else(|| radii_by_species.get(&lineage.ranks[6]).copied())
            .unwrap_or(95.0);
        let entry = GtdbRefEntry {
            genome_id: gid,
            taxonomy: lineage,
            domain,
            ani_radius: radius,
            genome_bp: 0,
            protein_aa: 0,
            dna_sketch_len: 0,
            aa_exact_len: 0,
            aa_red_len: 0,
        };
        match domain {
            Domain::Bacteria => bac_entries.push(entry),
            Domain::Archaea => arc_entries.push(entry),
            _ => {}
        }
    }
    bac_entries.sort_unstable_by(|a, b| a.genome_id.cmp(&b.genome_id));
    arc_entries.sort_unstable_by(|a, b| a.genome_id.cmp(&b.genome_id));

    let num_bac = bac_entries.len();
    let num_arc = arc_entries.len();
    let mut refs = Vec::with_capacity(num_bac + num_arc);
    refs.extend(bac_entries);
    refs.extend(arc_entries);
    let num_refs = refs.len();
    if num_refs == 0 {
        return Err("no Bacteria or Archaea entries found in gtdb_taxonomy.tsv".to_string());
    }

    let mut id_to_rid: HashMap<String, usize> = HashMap::with_capacity(num_refs * 2);
    for (rid, entry) in refs.iter().enumerate() {
        id_to_rid.insert(entry.genome_id.clone(), rid);
    }
    eprintln!(
        "[INFO] Parsed {} GTDB r232 references ({} Bacteria, {} Archaea) in {:.2}s",
        num_refs,
        num_bac,
        num_arc,
        t0.elapsed().as_secs_f64()
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
        }
    }

    let mut out_file = OpenOptions::new()
        .create(true)
        .truncate(true)
        .write(true)
        .open(out_path)
        .map_err(|e| format!("failed to create {}: {}", out_path.display(), e))?;

    // Write placeholder header (meta_offset will be patched at the end).
    write_v2_header(
        &mut out_file,
        21,
        1000,
        cfg.dna_sub,
        cfg.aa_scale_bac,
        cfg.aa_scale_arc,
        num_bac as u32,
        num_arc as u32,
        &red_bac,
        &red_arc,
        0,
    )?;

    // Phase 1: Stream DNA 21-mer markers from skani markers.bin, write DNA index, drop immediately.
    let t_dna = Instant::now();
    let (dna_keys, dna_postings) = {
        let dna_pairs = read_skani_markers_bin(&markers_path, &id_to_rid, &mut refs, cfg.dna_sub)?;
        eprintln!(
            "[INFO] Loaded {} subsampled DNA 21-mer pairs (sub={}) in {:.2}s; sorting...",
            dna_pairs.len(),
            cfg.dna_sub,
            t_dna.elapsed().as_secs_f64()
        );
        let dna_idx = BucketedDnaIndex::from_packed_pairs(dna_pairs);
        let nk = dna_idx.key_lo.len();
        let np = dna_idx.postings.len();
        let mut w = BufWriter::with_capacity(4 * 1024 * 1024, &mut out_file);
        dna_idx.write_to(&mut w)?;
        w.flush().map_err(io_err)?;
        eprintln!(
            "[INFO] Wrote DNA index: {} unique 21-mers, {} postings ({:.2}s)",
            nk,
            np,
            t_dna.elapsed().as_secs_f64()
        );
        (nk, np)
    };

    // Phase 2: Stream bac120 marker alignment, build & write bac7 and bac9 indices, drop immediately.
    let t_bac = Instant::now();
    let (bac7_keys, bac7_postings, bac9_keys, bac9_postings) = {
        let (bac7_pairs, bac9_pairs) = read_msa_marker_pairs(
            &bac_msa_path,
            &id_to_rid,
            0,
            num_bac,
            &mut refs,
            cfg.aa_scale_bac,
            cfg.threads,
        )?;
        eprintln!(
            "[INFO] Sketched bac120 MSA: {} exact7 pairs, {} red9 pairs in {:.2}s",
            bac7_pairs.len(),
            bac9_pairs.len(),
            t_bac.elapsed().as_secs_f64()
        );
        let (k7, p7) = {
            let idx7 = CompactU32Index::from_packed_pairs(bac7_pairs);
            let nk = idx7.keys.len();
            let np = idx7.postings.len();
            let mut w = BufWriter::with_capacity(4 * 1024 * 1024, &mut out_file);
            idx7.write_to(&mut w)?;
            w.flush().map_err(io_err)?;
            (nk, np)
        };
        let (k9, p9) = {
            let idx9 = CompactU32Index::from_packed_pairs(bac9_pairs);
            let nk = idx9.keys.len();
            let np = idx9.postings.len();
            let mut w = BufWriter::with_capacity(4 * 1024 * 1024, &mut out_file);
            idx9.write_to(&mut w)?;
            w.flush().map_err(io_err)?;
            (nk, np)
        };
        eprintln!(
            "[INFO] Wrote bac120 indices: bac7=({} keys, {} post), bac9=({} keys, {} post) in {:.2}s",
            k7,
            p7,
            k9,
            p9,
            t_bac.elapsed().as_secs_f64()
        );
        (k7, p7, k9, p9)
    };

    // Phase 3: Stream ar53 marker alignment, build & write arc7 and arc9 indices, drop immediately.
    let t_arc = Instant::now();
    let (arc7_keys, arc7_postings, arc9_keys, arc9_postings) = {
        let (arc7_pairs, arc9_pairs) = read_msa_marker_pairs(
            &arc_msa_path,
            &id_to_rid,
            num_bac,
            num_refs,
            &mut refs,
            cfg.aa_scale_arc,
            cfg.threads,
        )?;
        let (k7, p7) = {
            let idx7 = CompactU32Index::from_packed_pairs(arc7_pairs);
            let nk = idx7.keys.len();
            let np = idx7.postings.len();
            let mut w = BufWriter::with_capacity(2 * 1024 * 1024, &mut out_file);
            idx7.write_to(&mut w)?;
            w.flush().map_err(io_err)?;
            (nk, np)
        };
        let (k9, p9) = {
            let idx9 = CompactU32Index::from_packed_pairs(arc9_pairs);
            let nk = idx9.keys.len();
            let np = idx9.postings.len();
            let mut w = BufWriter::with_capacity(2 * 1024 * 1024, &mut out_file);
            idx9.write_to(&mut w)?;
            w.flush().map_err(io_err)?;
            (nk, np)
        };
        eprintln!(
            "[INFO] Wrote ar53 indices: arc7=({} keys, {} post), arc9=({} keys, {} post) in {:.2}s",
            k7,
            p7,
            k9,
            p9,
            t_arc.elapsed().as_secs_f64()
        );
        (k7, p7, k9, p9)
    };

    // Phase 4: Write reference metadata table + footer, then patch meta_offset in header.
    let meta_offset = out_file.stream_position().map_err(io_err)?;
    {
        let mut w = BufWriter::with_capacity(2 * 1024 * 1024, &mut out_file);
        write_ref_meta_table(&mut w, &refs)?;
        w.write_all(MAGIC_V2_FOOTER).map_err(io_err)?;
        w.flush().map_err(io_err)?;
    }
    out_file.seek(SeekFrom::Start(0)).map_err(io_err)?;
    write_v2_header(
        &mut out_file,
        21,
        1000,
        cfg.dna_sub,
        cfg.aa_scale_bac,
        cfg.aa_scale_arc,
        num_bac as u32,
        num_arc as u32,
        &red_bac,
        &red_arc,
        meta_offset,
    )?;
    out_file.flush().map_err(io_err)?;

    let size_bytes = fs::metadata(out_path).map(|m| m.len()).unwrap_or(0);
    let elapsed_s = t0.elapsed().as_secs_f64();
    Ok(BuildR232Stats {
        num_refs,
        num_bac,
        num_arc,
        dna_keys,
        dna_postings,
        bac7_keys,
        bac7_postings,
        bac9_keys,
        bac9_postings,
        arc7_keys,
        arc7_postings,
        arc9_keys,
        arc9_postings,
        size_bytes,
        elapsed_s,
    })
}

/// Converts a `skani/database/markers.bin` genome path into its GTDB genome ID
/// (`GCF_...` -> `RS_GCF_...`, `GCA_...` -> `GB_GCA_...`).
pub fn skani_path_to_gtdb_id(path_str: &str) -> String {
    let base = path_str.rsplit('/').next().unwrap_or(path_str);
    let acc = base.split("_genomic").next().unwrap_or(base);
    if acc.starts_with("RS_") || acc.starts_with("GB_") {
        acc.to_string()
    } else if acc.starts_with("GCF_") {
        format!("RS_{}", acc)
    } else if acc.starts_with("GCA_") {
        format!("GB_{}", acc)
    } else {
        acc.to_string()
    }
}

/// Streams canonical 42-bit 21-mer markers from GTDB-Tk `skani/database/markers.bin` (v0.3.1).
fn read_skani_markers_bin(
    markers_path: &Path,
    id_to_rid: &HashMap<String, usize>,
    refs: &mut [GtdbRefEntry],
    dna_sub: u64,
) -> Result<Vec<u64>, String> {
    let file = File::open(markers_path)
        .map_err(|e| format!("failed to open {}: {}", markers_path.display(), e))?;
    let mut r = BufReader::with_capacity(4 * 1024 * 1024, file);

    skip_bytes(&mut r, SKANI_MARKERS_HEADER_BYTES)?;
    let n_vec = read_u64(&mut r)? as usize;

    let est_pairs = (n_vec * 3400) / dna_sub.max(1) as usize;
    let mut pairs: Vec<u64> = Vec::with_capacity(est_pairs.min(400_000_000));
    let mut fname_buf: Vec<u8> = Vec::with_capacity(256);
    let mut raw_markers: Vec<u8> = Vec::with_capacity(64 * 1024);
    let mut genome_kmers: Vec<u64> = Vec::with_capacity(4096);
    let mut matched = 0usize;

    for entry_idx in 0..n_vec {
        let slen = read_u64(&mut r)? as usize;
        fname_buf.resize(slen, 0);
        r.read_exact(&mut fname_buf).map_err(io_err)?;
        let fname = std::str::from_utf8(&fname_buf)
            .map_err(|e| format!("invalid UTF-8 in markers.bin entry {}: {}", entry_idx, e))?;
        let gid = skani_path_to_gtdb_id(fname);
        let rid_opt = id_to_rid.get(&gid).copied();

        let mut opt_kmer = [0u8; 1];
        r.read_exact(&mut opt_kmer).map_err(io_err)?;
        if opt_kmer[0] != 0 {
            return Err(format!(
                "unsupported non-empty kmer_seeds_k ({}) in markers.bin entry {}",
                opt_kmer[0], entry_idx
            ));
        }
        let _u1 = read_u64(&mut r)?;
        let n_contigs = read_u64(&mut r)? as usize;
        for _ in 0..n_contigs {
            let clen = read_u64(&mut r)? as usize;
            skip_bytes(&mut r, clen)?;
        }
        let tot_bp = read_u64(&mut r)?;
        let _z1 = read_u64(&mut r)?;
        let _z2 = read_u64(&mut r)?;
        let n_markers = read_u64(&mut r)? as usize;

        let byte_len = n_markers * 8;
        if let Some(rid) = rid_opt {
            raw_markers.resize(byte_len, 0);
            r.read_exact(&mut raw_markers).map_err(io_err)?;
            genome_kmers.clear();
            for chunk in raw_markers.chunks_exact(8) {
                let kmer = u64::from_le_bytes([
                    chunk[0], chunk[1], chunk[2], chunk[3], chunk[4], chunk[5], chunk[6], chunk[7],
                ]);
                if kmer < (1u64 << 42) && passes_dna_sub(kmer, dna_sub) {
                    genome_kmers.push(kmer);
                }
            }
            genome_kmers.sort_unstable();
            genome_kmers.dedup();

            refs[rid].genome_bp = tot_bp;
            refs[rid].dna_sketch_len = genome_kmers.len() as u32;
            let rid_u64 = rid as u64;
            for &kmer in &genome_kmers {
                pairs.push((kmer << 22) | rid_u64);
            }
            matched += 1;
        } else {
            skip_bytes(&mut r, byte_len)?;
        }

        skip_bytes(&mut r, SKANI_MARKERS_TAIL_BYTES)?;
    }

    eprintln!(
        "[INFO] Matched {}/{} entries from markers.bin",
        matched, n_vec
    );
    Ok(pairs)
}

/// Streams a GTDB r232 concatenated marker MSA (`.faa`), sketching ungapped sequences in parallel
/// batches into bit-packed `((code as u64) << 32) | local_rid` pairs for `exact7` and `red9`.
fn read_msa_marker_pairs(
    msa_path: &Path,
    id_to_rid: &HashMap<String, usize>,
    rid_start: usize,
    rid_end: usize,
    refs: &mut [GtdbRefEntry],
    aa_scale: u64,
    threads: usize,
) -> Result<(Vec<u64>, Vec<u64>), String> {
    let file = File::open(msa_path)
        .map_err(|e| format!("failed to open {}: {}", msa_path.display(), e))?;
    let mut reader = BufReader::with_capacity(4 * 1024 * 1024, file);

    let dom_count = rid_end.saturating_sub(rid_start);
    let est_per_genome = (35_000usize / aa_scale.max(1) as usize).max(64);
    let mut exact7_pairs: Vec<u64> = Vec::with_capacity((dom_count * est_per_genome).min(250_000_000));
    let mut red9_pairs: Vec<u64> = Vec::with_capacity((dom_count * est_per_genome).min(250_000_000));

    let batch_cap = 2048usize;
    let mut batch: Vec<(usize, Vec<u8>)> = Vec::with_capacity(batch_cap);
    let mut line = Vec::with_capacity(48 * 1024);
    let mut cur_rid: Option<usize> = None;
    let mut cur_ungapped: Vec<u8> = Vec::with_capacity(42 * 1024);
    let n_workers = threads.max(1);

    let flush_batch = |batch: &mut Vec<(usize, Vec<u8>)>,
                       refs: &mut [GtdbRefEntry],
                       exact7_pairs: &mut Vec<u64>,
                       red9_pairs: &mut Vec<u64>| {
        if batch.is_empty() {
            return;
        }
        let n = batch.len();
        let workers = n_workers.min(n).max(1);
        let next = AtomicUsize::new(0);
        let mut results: Vec<(usize, u64, Vec<u32>, Vec<u32>)> =
            vec![(0, 0, Vec::new(), Vec::new()); n];
        let res_ptr = results.as_mut_ptr() as usize;

        thread::scope(|s| {
            for _ in 0..workers {
                s.spawn(|| {
                    let mut e7 = Vec::with_capacity(1024);
                    let mut r9 = Vec::with_capacity(1024);
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= n {
                            break;
                        }
                        let (rid, ref seq) = batch[i];
                        sketch_ungapped_msa_into(seq, aa_scale, &mut e7, &mut r9);
                        // Each index `i` is owned exclusively by this worker.
                        unsafe {
                            let slot = (res_ptr as *mut (usize, u64, Vec<u32>, Vec<u32>)).add(i);
                            (*slot).0 = rid;
                            (*slot).1 = seq.len() as u64;
                            (*slot).2 = e7.clone();
                            (*slot).3 = r9.clone();
                        }
                    }
                });
            }
        });

        for (rid, prot_aa, e7, r9) in results {
            let local_rid = (rid - rid_start) as u64;
            refs[rid].protein_aa = prot_aa;
            refs[rid].aa_exact_len = e7.len() as u32;
            refs[rid].aa_red_len = r9.len() as u32;
            for c in e7 {
                exact7_pairs.push(((c as u64) << 32) | local_rid);
            }
            for c in r9 {
                red9_pairs.push(((c as u64) << 32) | local_rid);
            }
        }
        batch.clear();
    };

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line).map_err(io_err)?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(rid) = cur_rid.take() {
                batch.push((rid, std::mem::take(&mut cur_ungapped)));
                if batch.len() >= batch_cap {
                    flush_batch(&mut batch, refs, &mut exact7_pairs, &mut red9_pairs);
                }
            }
            let hdr = &line[1..];
            let end = hdr
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(hdr.len());
            let id = String::from_utf8_lossy(&hdr[..end]);
            cur_rid = id_to_rid
                .get(id.as_ref())
                .copied()
                .filter(|&rid| rid >= rid_start && rid < rid_end);
            cur_ungapped.clear();
        } else if cur_rid.is_some() {
            for &b in &line {
                if b != b'-' && !b.is_ascii_whitespace() {
                    cur_ungapped.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(rid) = cur_rid.take() {
        batch.push((rid, cur_ungapped));
    }
    flush_batch(&mut batch, refs, &mut exact7_pairs, &mut red9_pairs);

    Ok((exact7_pairs, red9_pairs))
}

#[inline]
fn dna_2bit_acgt(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Scans a query segment for canonical 21-mers present in `dna_index`, pushing `(key_idx, frag_id)`.
fn scan_query_segment_r232(
    seg: &[u8],
    dna_index: &BucketedDnaIndex,
    dna_sub: u64,
    fid: u32,
    out: &mut Vec<(u32, u32)>,
) {
    const MASK21: u64 = (1u64 << 42) - 1;
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid: usize = 0;
    for &b in seg {
        if let Some(c) = dna_2bit_acgt(b) {
            fwd = ((fwd << 2) | c) & MASK21;
            rev = (rev >> 2) | ((3 - c) << 40);
            valid += 1;
            if valid >= 21 {
                let canon = fwd.min(rev);
                let h = mix64(canon);
                if dna_sub <= 1 || (h % dna_sub == 0) {
                    if let Some(key_idx) = dna_index.find_key_with_hash(canon, h) {
                        out.push((key_idx, fid));
                    }
                }
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

/// Exact heterogeneous-fragment Zero-Truncated Poisson MLE for 21-mer ANI and AF.
///
/// For hit fragments `i` with expected marker count `m_i = L_i * density`, the exact score
/// equation `sum_i X_i = sum_i (p * m_i) / (1 - exp(-p * m_i))` is strictly monotonic in `p`,
/// eliminating fragment-length Jensen bias.
pub fn estimate_ani_af_ztp_mle(
    shared_unique: u32,
    ref_dna_sketch_len: u32,
    ref_genome_bp: u64,
    dna_sub: u64,
    frag_hits: &[u32],
    frag_bp: &[u32],
    total_query_bp: u64,
) -> AniEstimate {
    if shared_unique < 3 || ref_dna_sketch_len == 0 || total_query_bp == 0 {
        return AniEstimate {
            ani: 0.0,
            af: 0.0,
            af_query: 0.0,
            af_ref: 0.0,
            shared_hashes: shared_unique,
        };
    }

    let nom_density = 1.0 / (SKANI_NOMINAL_BP_PER_MARKER * dna_sub.max(1) as f64);
    let ref_density = if ref_genome_bp > 0 {
        (ref_dna_sketch_len as f64 / ref_genome_bp as f64).clamp(nom_density * 0.75, nom_density * 1.15)
    } else {
        nom_density
    };
    let density = 0.5 * nom_density + 0.5 * ref_density;

    let mut hit_frags = 0usize;
    let mut total_hits: u64 = 0;
    let mut hit_bp: u64 = 0;
    let mut hit_m: Vec<(f64, f64)> = Vec::new();
    for i in 0..frag_hits.len() {
        if frag_hits[i] > 0 {
            let bp = frag_bp[i] as f64;
            let eff_len = (frag_bp[i].saturating_sub(20)) as f64;
            let m_i = (eff_len * density).max(0.25);
            hit_frags += 1;
            total_hits += frag_hits[i] as u64;
            hit_bp += frag_bp[i] as u64;
            hit_m.push((m_i, bp));
        }
    }

    let expected_q_markers = (total_query_bp as f64 * density).max(1.0);

    let (p_surv, af_q) = if hit_frags > 0 && (total_hits as f64) > (hit_frags as f64) * 1.05 {
        let target = total_hits as f64;
        // Evaluate RHS at p = 1.0 first.
        let rhs_at = |p: f64| -> f64 {
            let mut sum = 0.0;
            for &(m_i, _) in &hit_m {
                let lam = p * m_i;
                let denom = (1.0 - (-lam).exp()).max(1e-12);
                sum += lam / denom;
            }
            sum
        };
        let p = if rhs_at(1.0) <= target {
            1.0
        } else {
            let mut lo = 1e-6_f64;
            let mut hi = 1.0_f64;
            for _ in 0..32 {
                let mid = 0.5 * (lo + hi);
                if rhs_at(mid) < target {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };

        let mut est_aligned_bp = 0.0;
        for &(m_i, bp) in &hit_m {
            let detect = (1.0 - (-p * m_i).exp()).max(0.05);
            est_aligned_bp += bp / detect;
        }
        let af_est = (est_aligned_bp / total_query_bp as f64).clamp(0.0, 1.0);
        (p.clamp(1e-6, 1.0), af_est)
    } else {
        // Sparse 1-hit-per-fragment matches: use conservative global containment to avoid ANI inflation.
        let c_q = shared_unique as f64 / expected_q_markers;
        let c_r = shared_unique as f64 / ref_dna_sketch_len as f64;
        let c_max = c_q.max(c_r).clamp(1e-6, 1.0);
        let af_est = (hit_bp as f64 / total_query_bp as f64).clamp(0.0, 1.0);
        (c_max, af_est)
    };

    let ani = (p_surv.powf(1.0 / K_EFF_DNA21) * 100.0).clamp(0.0, 100.0);
    let af_r = if p_surv > 1e-4 {
        (shared_unique as f64 / (ref_dna_sketch_len as f64 * p_surv)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let af = af_q.max(af_r);

    AniEstimate {
        ani,
        af,
        af_query: af_q,
        af_ref: af_r,
        shared_hashes: shared_unique,
    }
}

/// Evaluates Stage-1 DNA ANI/AF candidates against the `.gtdb232` bucketed 21-mer index.
fn evaluate_stage1_r232(
    db: &GtdbR232Database,
    contigs: &[FastaRecord],
    max_candidates: usize,
) -> (Vec<(usize, AniEstimate)>, u64) {
    let mut total_bp: u64 = 0;
    for c in contigs {
        total_bp += c.seq.len() as u64;
    }
    if db.refs.is_empty() || db.dna_index.key_lo.is_empty() || total_bp < 21 {
        return (Vec::new(), total_bp);
    }

    let mut frag_bp: Vec<u32> = Vec::new();
    let mut key_frags: Vec<(u32, u32)> = Vec::with_capacity(4096);
    let mut small_frag_id: Option<u32> = None;
    let mut small_frag_acc: usize = 0;

    for contig in contigs {
        let seq = &contig.seq;
        if seq.len() < 21 {
            continue;
        }
        if seq.len() < R232_FRAG_BP / 2 {
            let fid = match small_frag_id {
                Some(id) if small_frag_acc + seq.len() <= R232_FRAG_BP => id,
                _ => {
                    let id = frag_bp.len() as u32;
                    frag_bp.push(0);
                    small_frag_id = Some(id);
                    small_frag_acc = 0;
                    id
                }
            };
            frag_bp[fid as usize] += seq.len() as u32;
            small_frag_acc += seq.len();
            scan_query_segment_r232(seq, &db.dna_index, db.dna_sub, fid, &mut key_frags);
        } else {
            let n_frags = (seq.len() + R232_FRAG_BP - 1) / R232_FRAG_BP;
            let step = (seq.len() + n_frags - 1) / n_frags;
            let mut start = 0;
            while start < seq.len() {
                let end = (start + step).min(seq.len());
                let fid = frag_bp.len() as u32;
                frag_bp.push((end - start) as u32);
                scan_query_segment_r232(
                    &seq[start..end],
                    &db.dna_index,
                    db.dna_sub,
                    fid,
                    &mut key_frags,
                );
                start = end;
            }
        }
    }

    if key_frags.is_empty() {
        return (Vec::new(), total_bp);
    }
    key_frags.sort_unstable();
    key_frags.dedup();

    // Pass 1: accumulate unique shared key counts per reference.
    let num_refs = db.refs.len();
    let mut shared_counts = vec![0u32; num_refs];
    let mut prev_k = u32::MAX;
    for &(kidx, _) in &key_frags {
        if kidx != prev_k {
            prev_k = kidx;
            for &rid in db.dna_index.posting_slice(kidx as usize) {
                shared_counts[rid as usize] += 1;
            }
        }
    }

    let mut cands: Vec<(usize, u32)> = shared_counts
        .iter()
        .enumerate()
        .filter(|&(_, &c)| c >= 3)
        .map(|(rid, &c)| (rid, c))
        .collect();
    if cands.is_empty() {
        return (Vec::new(), total_bp);
    }
    cands.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    cands.truncate(max_candidates);

    let mut ref_to_slot: HashMap<u32, usize> = HashMap::with_capacity(cands.len() * 2);
    for (slot, &(rid, _)) in cands.iter().enumerate() {
        ref_to_slot.insert(rid as u32, slot);
    }

    // Pass 2: accumulate per-fragment hits for top candidates.
    let mut slot_frag_hits: Vec<Vec<u32>> = vec![vec![0u32; frag_bp.len()]; cands.len()];
    let mut i = 0usize;
    while i < key_frags.len() {
        let kidx = key_frags[i].0;
        let run_start = i;
        while i < key_frags.len() && key_frags[i].0 == kidx {
            i += 1;
        }
        let postings = db.dna_index.posting_slice(kidx as usize);
        for &rid in postings {
            if let Some(&slot) = ref_to_slot.get(&rid) {
                let fh = &mut slot_frag_hits[slot];
                for &(_, fid) in &key_frags[run_start..i] {
                    fh[fid as usize] += 1;
                }
            }
        }
    }

    let mut out = Vec::with_capacity(cands.len());
    for (slot, &(rid, shared)) in cands.iter().enumerate() {
        let est = estimate_ani_af_ztp_mle(
            shared,
            db.refs[rid].dna_sketch_len,
            db.refs[rid].genome_bp,
            db.dna_sub,
            &slot_frag_hits[slot],
            &frag_bp,
            total_bp,
        );
        out.push((rid, est));
    }

    out.sort_unstable_by(|a, b| {
        b.1.ani
            .partial_cmp(&a.1.ani)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.1.af
                    .partial_cmp(&a.1.af)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| a.0.cmp(&b.0))
    });
    (out, total_bp)
}

/// Estimates marker-protein AAI (0..=100) from reference-contained exact 7-mer and Murphy-10
/// 9-mer hits against `bac120` or `ar53` conserved marker profiles.
pub fn estimate_marker_aai_r232(
    h7: u32,
    r7_len: u32,
    h9: u32,
    r9_len: u32,
    q_total_aa: u64,
) -> f64 {
    // Guard against severely incomplete reference MSAs inflating containment.
    let r7_eff = (r7_len.max(120)) as f64;
    let r9_eff = (r9_len.max(120)) as f64;

    let bg7 = (q_total_aa as f64 / 1_280_000_000.0).min(0.10);
    let bg9 = (q_total_aa as f64 / 1_000_000_000.0).min(0.10);

    let mut aai7: Option<(f64, f64)> = None;
    if h7 >= 2 && r7_len > 0 {
        let c_raw = (h7 as f64 / r7_eff).min(1.0);
        let c_adj = ((c_raw - bg7) / (1.0 - bg7)).max(0.0);
        if c_adj > 0.0 {
            let est = (c_adj.powf(1.0 / 6.5) * 100.0).clamp(0.0, 100.0);
            aai7 = Some((est, h7 as f64));
        }
    }

    let mut aai9: Option<(f64, f64)> = None;
    if h9 >= 3 && r9_len > 0 {
        let c_raw = (h9 as f64 / r9_eff).min(1.0);
        let c_adj = ((c_raw - bg9) / (1.0 - bg9)).max(0.0);
        if c_adj > 0.0 {
            let est = (c_adj.powf(1.0 / 5.0) * 100.0).clamp(0.0, 100.0);
            aai9 = Some((est, h9 as f64));
        }
    }

    match (aai7, aai9) {
        (Some((v7, w7)), Some((v9, w9))) => {
            let ew7 = w7 * 2.5;
            ((v7 * ew7 + v9 * w9) / (ew7 + w9)).clamp(0.0, 100.0)
        }
        (Some((v7, _)), None) => v7,
        (None, Some((v9, _))) => v9,
        (None, None) => 0.0,
    }
}

/// Scores a query proteome against one domain's `bac120` or `ar53` marker indices.
fn score_domain_markers_r232(
    idx7: &CompactU32Index,
    idx9: &CompactU32Index,
    refs: &[GtdbRefEntry],
    rid_offset: usize,
    dom_count: usize,
    q7: &[u32],
    q9: &[u32],
    q_total_aa: u64,
) -> Vec<(usize, f64, u32)> {
    if dom_count == 0 {
        return Vec::new();
    }
    let h7_counts = idx7.accumulate_hits(q7, dom_count);
    let h9_counts = idx9.accumulate_hits(q9, dom_count);

    let mut scored: Vec<(usize, f64, u32)> = Vec::new();
    for local_id in 0..dom_count {
        let h7 = h7_counts[local_id];
        let h9 = h9_counts[local_id];
        if h7 >= 2 || h9 >= 3 {
            let global_rid = rid_offset + local_id;
            let r = &refs[global_rid];
            let aai = estimate_marker_aai_r232(h7, r.aa_exact_len, h9, r.aa_red_len, q_total_aa);
            if aai > 0.0 {
                scored.push((global_rid, aai, h7 + h9));
            }
        }
    }
    scored.sort_unstable_by(|a, b| {
        b.1.partial_cmp(&a.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| a.0.cmp(&b.0))
    });
    scored
}

/// Classifies one MAG against a full GTDB r232 `.gtdb232` binary database.
pub fn classify_genome_r232(
    db: &GtdbR232Database,
    genome_id: &str,
    contigs: &[FastaRecord],
    proteins_opt: Option<&[FastaRecord]>,
    cfg: &ClassifyConfig,
) -> PlacementResult {
    // Stage 1: Fast 21-mer ANI + exact fragment-MLE AF species screen.
    let (ani_cands, total_bp) = evaluate_stage1_r232(db, contigs, 24);
    let mut ani_by_ref: HashMap<usize, AniEstimate> = HashMap::new();
    for &(rid, est) in &ani_cands {
        ani_by_ref.insert(rid, est);
    }

    let mut tier1_winner: Option<(usize, AniEstimate, f64)> = None;
    for &(rid, est) in &ani_cands {
        let eff_radius = (db.refs[rid].ani_radius as f64).max(cfg.ani_threshold);
        if est.ani >= eff_radius && est.af >= cfg.af_threshold {
            let better = match tier1_winner {
                None => true,
                Some((_, prev_est, _)) => {
                    est.ani > prev_est.ani
                        || ((est.ani - prev_est.ani).abs() < 1e-6 && est.af > prev_est.af)
                }
            };
            if better {
                tier1_winner = Some((rid, est, eff_radius));
            }
        }
    }

    let mut warnings: Vec<String> = Vec::new();
    if total_bp < 100_000 {
        warnings.push("Small genome (<100 kb)".to_string());
    }

    // Fast path: Stage 1 ANI species assignment (mirrors GTDB-Tk r232 `ani_screen`).
    if let Some((win_rid, win_est, eff_radius)) = tier1_winner {
        let r = &db.refs[win_rid];
        let other_refs: Vec<String> = ani_cands
            .iter()
            .filter(|&&(rid, est)| rid != win_rid && est.ani >= 85.0 && est.af >= 0.20)
            .take(5)
            .map(|&(rid, est)| {
                format!(
                    "{}, {}, {:.2}, {:.2}, {:.3}",
                    db.refs[rid].genome_id,
                    db.refs[rid].taxonomy.ranks[6],
                    db.refs[rid].ani_radius,
                    est.ani,
                    est.af
                )
            })
            .collect();
        let other_str = if other_refs.is_empty() {
            "N/A".to_string()
        } else {
            other_refs.join("; ")
        };

        let chosen_ttable = detect_translation_table(contigs, cfg.min_orf_aa.min(60));
        let trans_table = match r.domain {
            Domain::Bacteria | Domain::Archaea => chosen_ttable.to_string(),
            _ => "N/A".to_string(),
        };
        let pplacer_tax = if cfg.compat_pplacer_col {
            r.taxonomy.to_gtdb_string()
        } else {
            "N/A".to_string()
        };

        return PlacementResult {
            user_genome: genome_id.to_string(),
            domain: r.domain,
            classification: r.taxonomy.to_gtdb_string(),
            closest_genome_reference: r.genome_id.clone(),
            closest_genome_reference_radius: format!("{:.2}", eff_radius),
            closest_genome_taxonomy: r.taxonomy.to_gtdb_string(),
            closest_genome_ani: format!("{:.2}", win_est.ani),
            closest_genome_af: format!("{:.3}", win_est.af),
            closest_placement_reference: "N/A".to_string(),
            closest_placement_radius: "N/A".to_string(),
            closest_placement_taxonomy: "N/A".to_string(),
            closest_placement_ani: "N/A".to_string(),
            closest_placement_af: "N/A".to_string(),
            pplacer_taxonomy: pplacer_tax,
            classification_method: "ani_screen".to_string(),
            note: "classification based on ANI only".to_string(),
            other_related_references: other_str,
            msa_percent: "N/A".to_string(),
            translation_table: trans_table,
            red_value: "N/A".to_string(),
            warnings: if warnings.is_empty() {
                "N/A".to_string()
            } else {
                warnings.join("; ")
            },
            best_ani: Some(win_est.ani),
            best_af: Some(win_est.af),
            best_aai: None,
            red_numeric: None,
            msa_numeric: 0.0,
            bac_marker_hits: 0,
            arc_marker_hits: 0,
            coding_density: 0.85,
        };
    }

    // Stage 2: Novel-species marker-protein AAI + RED clade placement (bac120 & ar53).
    // Use min_orf_aa <= 60 to recover short universal ribosomal proteins cleanly.
    let eff_min_orf = cfg.min_orf_aa.min(60);
    let (prot_seqs, coding_density, chosen_ttable): (Vec<Vec<u8>>, f64, u8) =
        if let Some(recs) = proteins_opt {
            let tt = detect_translation_table(contigs, eff_min_orf);
            (recs.iter().map(|r| r.seq.clone()).collect(), 0.85, tt)
        } else {
            let called = call_orfs(contigs, eff_min_orf);
            (called.proteins, called.coding_density, called.translation_table)
        };

    if coding_density < 0.45 && proteins_opt.is_none() {
        warnings.push(format!("Low prokaryotic coding density ({:.2})", coding_density));
    }

    let marker_score = score_domain_markers(&prot_seqs);

    let bac_sketch = sketch_proteins_compact(&prot_seqs, db.aa_scale_bac);
    let arc_sketch = if db.aa_scale_arc == db.aa_scale_bac {
        bac_sketch.clone()
    } else {
        sketch_proteins_compact(&prot_seqs, db.aa_scale_arc)
    };

    let bac_scored = score_domain_markers_r232(
        &db.bac7_index,
        &db.bac9_index,
        &db.refs,
        0,
        db.num_bac,
        &bac_sketch.exact7,
        &bac_sketch.red9,
        bac_sketch.total_aa,
    );
    let arc_scored = score_domain_markers_r232(
        &db.arc7_index,
        &db.arc9_index,
        &db.refs,
        db.num_bac,
        db.num_arc,
        &arc_sketch.exact7,
        &arc_sketch.red9,
        arc_sketch.total_aa,
    );

    let winning_domain = decide_domain_r232(&marker_score, &bac_scored, &arc_scored);
    let domain_hits: &[(usize, f64, u32)] = match winning_domain {
        Domain::Bacteria => &bac_scored,
        Domain::Archaea => &arc_scored,
        _ => &[],
    };

    if winning_domain == Domain::Unknown {
        warnings.push("Unable to determine prokaryotic domain".to_string());
    }

    // Best sub-threshold DNA ANI hit in the winning domain (if any).
    let best_ani_hit = ani_cands
        .iter()
        .copied()
        .find(|&(rid, est)| db.refs[rid].domain == winning_domain && est.ani >= 75.0 && est.af >= 0.15);

    if domain_hits.is_empty() || domain_hits[0].1 < cfg.thresholds.phylum_aai {
        let best_aai_val = domain_hits.first().map(|x| x.1).unwrap_or(0.0);
        let red_val = if winning_domain == Domain::Unknown {
            0.0
        } else {
            db.estimate_red(best_aai_val, winning_domain, &cfg.thresholds)
        };
        let (cp_ref, cp_rad, cp_tax, cp_ani, cp_af) = if let Some(&(rid, _, _)) = domain_hits.first() {
            let ani_pair = ani_by_ref.get(&rid);
            (
                db.refs[rid].genome_id.clone(),
                format!("{:.2}", db.refs[rid].ani_radius),
                db.refs[rid].taxonomy.to_gtdb_string(),
                ani_pair
                    .map(|e| format!("{:.2}", e.ani))
                    .unwrap_or_else(|| "N/A".to_string()),
                ani_pair
                    .map(|e| format!("{:.3}", e.af))
                    .unwrap_or_else(|| "N/A".to_string()),
            )
        } else {
            (
                "N/A".to_string(),
                "N/A".to_string(),
                "N/A".to_string(),
                "N/A".to_string(),
                "N/A".to_string(),
            )
        };
        let lineage = winning_domain.empty_lineage_string();
        let trans_table = match winning_domain {
            Domain::Bacteria | Domain::Archaea => chosen_ttable.to_string(),
            _ => "N/A".to_string(),
        };
        if winning_domain != Domain::Unknown {
            warnings.push(RED_AAI_WARNING.to_string());
        }
        let pplacer_tax = if cfg.compat_pplacer_col {
            lineage.clone()
        } else {
            "N/A".to_string()
        };
        return PlacementResult {
            user_genome: genome_id.to_string(),
            domain: winning_domain,
            classification: lineage,
            closest_genome_reference: "N/A".to_string(),
            closest_genome_reference_radius: "N/A".to_string(),
            closest_genome_taxonomy: "N/A".to_string(),
            closest_genome_ani: "N/A".to_string(),
            closest_genome_af: "N/A".to_string(),
            closest_placement_reference: cp_ref,
            closest_placement_radius: cp_rad,
            closest_placement_taxonomy: cp_tax,
            closest_placement_ani: cp_ani,
            closest_placement_af: cp_af,
            pplacer_taxonomy: pplacer_tax,
            classification_method: if winning_domain == Domain::Unknown {
                "N/A".to_string()
            } else {
                "marker_aai_placement".to_string()
            },
            note: format!(
                "below phylum marker AAI cutoff ({:.2}% < {:.1}%)",
                best_aai_val, cfg.thresholds.phylum_aai
            ),
            other_related_references: "N/A".to_string(),
            msa_percent: format!("{:.2}", marker_score.msa_percent),
            translation_table: trans_table,
            red_value: if winning_domain == Domain::Unknown {
                "N/A".to_string()
            } else {
                format!("{:.5}", red_val)
            },
            warnings: if warnings.is_empty() {
                "N/A".to_string()
            } else {
                warnings.join("; ")
            },
            best_ani: best_ani_hit.map(|x| x.1.ani),
            best_af: best_ani_hit.map(|x| x.1.af),
            best_aai: if domain_hits.is_empty() {
                None
            } else {
                Some(best_aai_val)
            },
            red_numeric: if winning_domain == Domain::Unknown {
                None
            } else {
                Some(red_val)
            },
            msa_numeric: marker_score.msa_percent,
            bac_marker_hits: marker_score.bac_hits,
            arc_marker_hits: marker_score.arc_hits,
            coding_density,
        };
    }

    // Stage 2 top-k nearest-clade LCA & RED-calibrated rank placement (never assigns s__).
    let top_k = cfg.top_k.max(8);
    let top_hits: Vec<(usize, f64, u32)> = domain_hits.iter().copied().take(top_k).collect();
    let (best_rid, best_aai, _best_hits) = top_hits[0];
    let best_ref = &db.refs[best_rid];

    // If a strong same-domain sub-threshold DNA ANI hit (>= 84% ANI, AF >= 0.25) exists,
    // allow genus confirmation if it agrees with the marker AAI clade.
    let strong_ani_genus = best_ani_hit
        .filter(|&(_, est)| est.ani >= 84.0 && est.af >= 0.25)
        .map(|(rid, _)| rid);

    // Marker-mode AAI rank cap (species rank 6 is strictly excluded in Stage 2).
    let mut max_rank_by_aai = cfg.thresholds.max_rank_for_aai(best_aai);
    if let Some(ani_rid) = strong_ani_genus {
        if db.refs[ani_rid].taxonomy.ranks[5] == best_ref.taxonomy.ranks[5] {
            max_rank_by_aai = max_rank_by_aai.max(5);
        }
    }

    // Adaptive neighborhood window around top marker AAI hit.
    let delta = (best_aai * 0.06).max(2.5);
    let neighborhood: Vec<(usize, f64, f64)> = top_hits
        .iter()
        .copied()
        .filter(|&(_, aai, _)| best_aai - aai <= delta)
        .map(|(rid, aai, _)| {
            let w = (-(best_aai - aai) / 2.0).exp();
            (rid, aai, w)
        })
        .collect();
    let total_w: f64 = neighborhood.iter().map(|x| x.2).sum::<f64>().max(1e-9);

    let mut assigned_rank = 0usize;
    for r in 1..=max_rank_by_aai {
        if !best_ref.taxonomy.has_rank(r) {
            break;
        }
        let target_label = &best_ref.taxonomy.ranks[r];
        let support_w: f64 = neighborhood
            .iter()
            .filter(|&&(rid, _, _)| db.refs[rid].taxonomy.ranks[r] == *target_label)
            .map(|x| x.2)
            .sum();
        let consensus = support_w / total_w;

        let best_competitor = domain_hits
            .iter()
            .find(|&&(rid, _, _)| db.refs[rid].taxonomy.ranks[r] != *target_label)
            .map(|&(_, aai, _)| aai)
            .unwrap_or(0.0);
        let margin = best_aai - best_competitor;

        if consensus >= 0.60 || margin >= 3.0 {
            assigned_rank = r;
        } else {
            break;
        }
    }

    let classification = best_ref.taxonomy.truncate_to_rank(assigned_rank);
    let mut red_val = db.estimate_red(best_aai, winning_domain, &cfg.thresholds);
    if assigned_rank < max_rank_by_aai {
        let cap_aai = match assigned_rank {
            0 => cfg.thresholds.phylum_aai - 1.0,
            1 => cfg.thresholds.class_aai - 0.5,
            2 => cfg.thresholds.order_aai - 0.5,
            3 => cfg.thresholds.family_aai - 0.5,
            4 => cfg.thresholds.genus_aai - 0.5,
            _ => best_aai,
        };
        let capped_red = db.estimate_red(cap_aai, winning_domain, &cfg.thresholds);
        red_val = red_val.min(capped_red);
    }

    let cp_rid = strong_ani_genus
        .filter(|&rid| db.refs[rid].taxonomy.ranks[assigned_rank] == best_ref.taxonomy.ranks[assigned_rank])
        .unwrap_or(best_rid);
    let cp_ref_entry = &db.refs[cp_rid];
    let cp_ani_est = ani_by_ref.get(&cp_rid);
    let cp_ani = cp_ani_est
        .map(|e| format!("{:.2}", e.ani))
        .unwrap_or_else(|| "N/A".to_string());
    let cp_af = cp_ani_est
        .map(|e| format!("{:.3}", e.af))
        .unwrap_or_else(|| "N/A".to_string());

    let other_refs: Vec<String> = top_hits
        .iter()
        .skip(1)
        .take(4)
        .map(|&(rid, aai, _)| {
            format!(
                "{}, {}, marker_AAI={:.2}%",
                db.refs[rid].genome_id,
                db.refs[rid].taxonomy.ranks[6],
                aai
            )
        })
        .collect();
    let other_str = if other_refs.is_empty() {
        "N/A".to_string()
    } else {
        other_refs.join("; ")
    };

    let method = if cp_ani_est.is_some() {
        "taxonomic classification defined by marker AAI and ANI".to_string()
    } else {
        "marker_aai_placement".to_string()
    };
    let note = format!(
        "novel species placed by GTDB r232 marker AAI (best_aai={:.2}%, neighbors={}, rank={})",
        best_aai,
        neighborhood.len(),
        RANK_PREFIXES[assigned_rank]
    );
    let trans_table = match winning_domain {
        Domain::Bacteria | Domain::Archaea => chosen_ttable.to_string(),
        _ => "N/A".to_string(),
    };
    warnings.push(RED_AAI_WARNING.to_string());
    let pplacer_tax = if cfg.compat_pplacer_col {
        classification.clone()
    } else {
        "N/A".to_string()
    };

    PlacementResult {
        user_genome: genome_id.to_string(),
        domain: winning_domain,
        classification,
        closest_genome_reference: "N/A".to_string(),
        closest_genome_reference_radius: "N/A".to_string(),
        closest_genome_taxonomy: "N/A".to_string(),
        closest_genome_ani: "N/A".to_string(),
        closest_genome_af: "N/A".to_string(),
        closest_placement_reference: cp_ref_entry.genome_id.clone(),
        closest_placement_radius: format!("{:.2}", cp_ref_entry.ani_radius),
        closest_placement_taxonomy: cp_ref_entry.taxonomy.to_gtdb_string(),
        closest_placement_ani: cp_ani,
        closest_placement_af: cp_af,
        pplacer_taxonomy: pplacer_tax,
        classification_method: method,
        note,
        other_related_references: other_str,
        msa_percent: format!("{:.2}", marker_score.msa_percent),
        translation_table: trans_table,
        red_value: format!("{:.5}", red_val),
        warnings: if warnings.is_empty() {
            "N/A".to_string()
        } else {
            warnings.join("; ")
        },
        best_ani: best_ani_hit.map(|x| x.1.ani),
        best_af: best_ani_hit.map(|x| x.1.af),
        best_aai: Some(best_aai),
        red_numeric: Some(red_val),
        msa_numeric: marker_score.msa_percent,
        bac_marker_hits: marker_score.bac_hits,
        arc_marker_hits: marker_score.arc_hits,
        coding_density,
    }
}

/// Resolves `d__Bacteria` vs `d__Archaea` by combining embedded universal `bac120`/`ar53`
/// domain motifs with direct GTDB r232 `bac120`/`ar53` marker-protein AAI support.
fn decide_domain_r232(
    marker: &crate::domain::DomainMarkerScore,
    bac_scored: &[(usize, f64, u32)],
    arc_scored: &[(usize, f64, u32)],
) -> Domain {
    let (bac_aai, bac_hits) = bac_scored
        .first()
        .map(|&(_, a, h)| (a, h))
        .unwrap_or((0.0, 0));
    let (arc_aai, arc_hits) = arc_scored
        .first()
        .map(|&(_, a, h)| (a, h))
        .unwrap_or((0.0, 0));

    // Strong embedded universal marker motif dominance resolves domain directly.
    if marker.bac_hits >= 10 && marker.bac_frac >= marker.arc_frac * 1.5 {
        return Domain::Bacteria;
    }
    if marker.arc_hits >= 10 && marker.arc_frac >= marker.bac_frac * 1.5 {
        return Domain::Archaea;
    }

    // Compare full GTDB r232 marker-protein index evidence (handles small Patescibacteriota and
    // divergent archaea with fewer embedded 6-mer motif hits).
    if bac_aai >= 30.0 && (bac_aai >= arc_aai + 4.0 || (bac_aai >= arc_aai && bac_hits >= arc_hits)) {
        return Domain::Bacteria;
    }
    if arc_aai >= 30.0 && (arc_aai >= bac_aai + 4.0 || (arc_aai > bac_aai && arc_hits >= bac_hits)) {
        return Domain::Archaea;
    }

    if marker.inferred_domain != Domain::Unknown {
        return marker.inferred_domain;
    }
    if bac_aai > arc_aai && bac_aai >= 20.0 {
        Domain::Bacteria
    } else if arc_aai > bac_aai && arc_aai >= 20.0 {
        Domain::Archaea
    } else {
        Domain::Unknown
    }
}

/// Convenience wrapper reading FASTA (and optional `.faa`) from disk and classifying against `.gtdb232`.
pub fn classify_genome_file_r232(
    db: &GtdbR232Database,
    genome_id: &str,
    genome_path: &Path,
    proteins_path: Option<&Path>,
    cfg: &ClassifyConfig,
) -> Result<PlacementResult, String> {
    let contigs = read_fasta(genome_path)?;
    let proteins = match proteins_path {
        Some(p) => Some(read_fasta(p)?),
        None => None,
    };
    Ok(classify_genome_r232(
        db,
        genome_id,
        &contigs,
        proteins.as_deref(),
        cfg,
    ))
}

/// Extracts canonical 42-bit 21-mers from FASTA contigs using the exact `A=0,C=1,G=2,T=3`
/// encoding of `skani/database/markers.bin`, subsampled by `1 / (base_scale * dna_sub)`.
/// Useful for unit tests and synthetic mini-r232 database construction.
pub fn extract_canonical_21mers_subsampled(
    contigs: &[FastaRecord],
    base_scale: u64,
    dna_sub: u64,
) -> (Vec<u64>, u64) {
    const MASK21: u64 = (1u64 << 42) - 1;
    let base_max = u64::MAX / base_scale.max(1);
    let mut total_bp = 0u64;
    let mut kmers = Vec::new();
    for c in contigs {
        total_bp += c.seq.len() as u64;
        let mut fwd = 0u64;
        let mut rev = 0u64;
        let mut valid = 0usize;
        for &b in &c.seq {
            if let Some(code) = dna_2bit_acgt(b) {
                fwd = ((fwd << 2) | code) & MASK21;
                rev = (rev >> 2) | ((3 - code) << 40);
                valid += 1;
                if valid >= 21 {
                    let canon = fwd.min(rev);
                    // Simulate skani's base_scale sampling + our dna_sub subsampling.
                    let h_base = mix64(canon ^ 0x517c_c1b7_2722_0a95);
                    if h_base <= base_max && passes_dna_sub(canon, dna_sub) {
                        kmers.push(canon);
                    }
                }
            } else {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
        }
    }
    kmers.sort_unstable();
    kmers.dedup();
    (kmers, total_bp)
}

// --- Binary I/O helpers ---

fn io_err(e: std::io::Error) -> String {
    format!("I/O error: {}", e)
}

#[allow(clippy::too_many_arguments)]
fn write_v2_header<W: Write>(
    w: &mut W,
    dna_k: u32,
    dna_base_scale: u64,
    dna_sub: u64,
    aa_scale_bac: u64,
    aa_scale_arc: u64,
    num_bac: u32,
    num_arc: u32,
    red_bac: &[f64; 7],
    red_arc: &[f64; 7],
    meta_offset: u64,
) -> Result<(), String> {
    w.write_all(MAGIC_V2_HEADER).map_err(io_err)?;
    write_u32(w, FORMAT_V2_VERSION)?;
    write_u32(w, dna_k)?;
    write_u64(w, dna_base_scale)?;
    write_u64(w, dna_sub)?;
    write_u64(w, aa_scale_bac)?;
    write_u64(w, aa_scale_arc)?;
    write_u32(w, num_bac)?;
    write_u32(w, num_arc)?;
    for &v in red_bac {
        write_f64(w, v)?;
    }
    for &v in red_arc {
        write_f64(w, v)?;
    }
    write_u64(w, meta_offset)?;
    Ok(())
}

fn write_ref_meta_table<W: Write>(w: &mut W, refs: &[GtdbRefEntry]) -> Result<(), String> {
    write_u32(w, refs.len() as u32)?;
    for r in refs {
        write_str(w, &r.genome_id)?;
        write_str(w, &r.taxonomy.to_gtdb_string())?;
        w.write_all(&[r.domain.as_u8()]).map_err(io_err)?;
        write_f32(w, r.ani_radius)?;
        write_u64(w, r.genome_bp)?;
        write_u64(w, r.protein_aa)?;
        write_u32(w, r.dna_sketch_len)?;
        write_u32(w, r.aa_exact_len)?;
        write_u32(w, r.aa_red_len)?;
    }
    Ok(())
}

fn read_ref_meta_table<R: Read>(r: &mut R, expected: usize) -> Result<Vec<GtdbRefEntry>, String> {
    let count = read_u32(r)? as usize;
    if count != expected {
        return Err(format!(
            "ref metadata count mismatch: header={}, table={}",
            expected, count
        ));
    }
    let mut refs = Vec::with_capacity(count);
    for _ in 0..count {
        let genome_id = read_str(r)?;
        let tax_raw = read_str(r)?;
        let taxonomy = TaxLineage::parse(&tax_raw)?;
        let mut dom_b = [0u8; 1];
        r.read_exact(&mut dom_b).map_err(io_err)?;
        let domain = Domain::from_u8(dom_b[0]);
        let ani_radius = read_f32(r)?;
        let genome_bp = read_u64(r)?;
        let protein_aa = read_u64(r)?;
        let dna_sketch_len = read_u32(r)?;
        let aa_exact_len = read_u32(r)?;
        let aa_red_len = read_u32(r)?;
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
    Ok(refs)
}

fn skip_bytes<R: Read>(r: &mut R, mut n: usize) -> Result<(), String> {
    let mut sink = [0u8; 8192];
    while n > 0 {
        let step = n.min(sink.len());
        r.read_exact(&mut sink[..step]).map_err(io_err)?;
        n -= step;
    }
    Ok(())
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

fn write_f64<W: Write>(w: &mut W, v: f64) -> Result<(), String> {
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

fn read_f64<R: Read>(r: &mut R) -> Result<f64, String> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf).map_err(io_err)?;
    Ok(f64::from_le_bytes(buf))
}

fn read_str<R: Read>(r: &mut R) -> Result<String, String> {
    let len = read_u32(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf).map_err(io_err)?;
    String::from_utf8(buf).map_err(|e| format!("invalid UTF-8 string in .gtdb232: {}", e))
}

fn write_u32_slice_bulk<W: Write>(w: &mut W, data: &[u32]) -> Result<(), String> {
    const CHUNK: usize = 262_144;
    let mut buf = Vec::with_capacity(CHUNK * 4);
    for slice in data.chunks(CHUNK) {
        buf.clear();
        for &v in slice {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        w.write_all(&buf).map_err(io_err)?;
    }
    Ok(())
}

fn read_u32_vec_bulk<R: Read>(r: &mut R, len: usize) -> Result<Vec<u32>, String> {
    const CHUNK: usize = 262_144;
    let mut out = Vec::with_capacity(len);
    let mut buf = vec![0u8; CHUNK * 4];
    let mut remaining = len;
    while remaining > 0 {
        let take = remaining.min(CHUNK);
        let bytes = &mut buf[..take * 4];
        r.read_exact(bytes).map_err(io_err)?;
        for c in bytes.chunks_exact(4) {
            out.push(u32::from_le_bytes([c[0], c[1], c[2], c[3]]));
        }
        remaining -= take;
    }
    Ok(out)
}
