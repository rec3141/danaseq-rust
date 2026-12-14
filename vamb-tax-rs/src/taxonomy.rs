//! Hierarchical 7-rank GTDB/NCBI taxonomy parser, rank-weighted tree similarity,
//! conflict guard, and compact hashed+SVD taxonomy embedding.
//!
//! Supported input formats (auto-detected):
//! - `sketch-rs` / `sendsketch` 5+ column TSV: `contig_id\tstatus\tANI\tref_name\td__X;p__Y;...`
//! - VAMB 2-column TSV: `contigs\tpredictions` (prefixed or unprefixed `;`-delimited lineage)
//! - 9-column rank-split TSV: `contig\ttaxid\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies`
//! - Kaiju / Kraken multi-column TSV containing a `;`-delimited lineage column.

use crate::io::open_buf_reader;
use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;

pub const N_RANKS: usize = 7;

/// Rank similarity weights for `d, p, c, o, f, g, s`.
/// Domain (`d`) has weight 0 for positive attraction so domain-only placeholders (e.g. `Bacteria`)
/// never pull unrelated contigs together, while still enforcing cross-domain conflict separation.
/// Phylum through family form the reliable taxonomic backbone for metagenomic contigs, while
/// genus and species carry softer weight so divergent novel genomes are not split by reference noise.
pub const RANK_WEIGHTS: [f32; N_RANKS] = [0.0, 1.50, 2.00, 2.00, 1.50, 0.80, 0.20];

/// Continuous hierarchical taxonomy shift used in the joint latent distance
/// (at default `--tax-weight 0.35`). Gentle shifts preserve the inter-genome background
/// wall inside `[0, max_radius]` for bimodal valley detection, while deep clade conflicts
/// (`d, p, c`) are strictly excluded at cluster extraction and resolved post-clustering.
pub const CONFLICT_PENALTIES: [f32; N_RANKS] = [0.25, 0.08, 0.06, 0.02, 0.00, 0.00, 0.00];

const HASH_DIM: usize = 64;
const HASH_PROJS: usize = 4;

/// Compact interned 7-rank lineage for a single contig (`0` = missing/unclassified).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LineageIds {
    pub ranks: [u32; N_RANKS],
}

impl LineageIds {
    /// True when at least one rank from phylum (`1`) through species (`6`) is populated.
    #[inline]
    pub fn has_phylum_or_deeper(&self) -> bool {
        (self.ranks[1] | self.ranks[2] | self.ranks[3] | self.ranks[4] | self.ranks[5] | self.ranks[6]) != 0
    }
}

/// Interned taxonomy table across all contigs in a binning dataset.
#[derive(Clone, Debug)]
pub struct TaxonTable {
    /// Per-contig 7-rank interned lineage IDs (length `n_contigs`).
    pub lineages: Vec<LineageIds>,
    /// True when contig has at least one rank in `p..s` (length `n_contigs`).
    pub has_tax: Vec<bool>,
    /// Compact SVD-compressed hierarchical taxonomy embeddings, row-major `(n_contigs, tax_dim)`.
    /// Classified contigs (`has_tax[i] == true`) are L2-normalized; unclassified and domain-only
    /// contigs have exact zero vectors.
    pub embeddings: Vec<f32>,
    pub tax_dim: usize,
    /// Interned domain ID for Eukaryota when present, used to protect large multi-chromosome
    /// eukaryotic assemblies from prokaryotic genome-size splitting.
    pub eukaryota_domain_id: Option<u32>,
    pub n_classified: usize,
    pub n_domain_only: usize,
    pub n_unclassified: usize,
}

impl TaxonTable {
    /// Construct an empty (all-unclassified) taxonomy table for pure TNF+depth mode.
    pub fn empty(n_contigs: usize) -> Self {
        Self {
            lineages: vec![LineageIds::default(); n_contigs],
            has_tax: vec![false; n_contigs],
            embeddings: Vec::new(),
            tax_dim: 0,
            eukaryota_domain_id: None,
            n_classified: 0,
            n_domain_only: 0,
            n_unclassified: n_contigs,
        }
    }
}

/// Raw parsed 7-rank taxonomy strings for one contig.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RawLineage {
    pub ranks: [String; N_RANKS],
}

impl RawLineage {
    pub fn is_empty(&self) -> bool {
        self.ranks.iter().all(|s| s.is_empty())
    }
}

#[inline]
fn is_uninformative_taxon(s: &str) -> bool {
    let t = s.trim();
    if t.is_empty() {
        return true;
    }
    let low = t.to_ascii_lowercase();
    matches!(
        low.as_str(),
        "unclassified"
            | "unknown"
            | "none"
            | "na"
            | "n/a"
            | "null"
            | "root"
            | "cellular organisms"
            | "unassigned"
            | "no_hit"
            | "no hit"
            | "other"
            | "incertae sedis"
            | "environmental samples"
            | "metagenome"
            | "uncultured"
    ) || low.starts_with("unclassified ")
        || low.starts_with("unknown ")
}

#[inline]
fn rank_prefix_to_idx(prefix: &str) -> Option<usize> {
    match prefix.trim() {
        "d" | "D" | "sk" | "SK" => Some(0),
        "p" | "P" => Some(1),
        "c" | "C" => Some(2),
        "o" | "O" => Some(3),
        "f" | "F" => Some(4),
        "g" | "G" => Some(5),
        "s" | "S" => Some(6),
        _ => None,
    }
}

/// Parse a GTDB or NCBI semicolon-delimited lineage string into 7 canonical ranks.
/// Supports prefixed (`d__Bacteria;p__Bacillota;...`, `d:Bacteria;p:Bacillota;...`)
/// and unprefixed positional (`Bacteria;Bacillota;Clostridia;...`) forms.
pub fn parse_lineage_str(raw: &str) -> RawLineage {
    let trimmed = raw.trim();
    if is_uninformative_taxon(trimmed) {
        return RawLineage::default();
    }

    let tokens: Vec<&str> = trimmed.split(';').collect();
    let has_prefixes = tokens.iter().any(|tok| {
        let t = tok.trim();
        t.contains("__")
            || (t.len() >= 2
                && t.as_bytes()[1] == b':'
                && matches!(
                    t.as_bytes()[0],
                    b'd' | b'D' | b'k' | b'K' | b'p' | b'P' | b'c' | b'C' | b'o' | b'O' | b'f' | b'F' | b'g' | b'G' | b's' | b'S'
                ))
    });

    let mut out = RawLineage::default();
    if has_prefixes {
        for tok in tokens {
            let t = tok.trim();
            if t.is_empty() {
                continue;
            }
            let (prefix, val) = if let Some((p, v)) = t.split_once("__") {
                (p, v)
            } else if let Some((p, v)) = t.split_once(':') {
                (p, v)
            } else {
                continue;
            };
            let v = val.trim();
            if is_uninformative_taxon(v) {
                continue;
            }
            if let Some(idx) = rank_prefix_to_idx(prefix) {
                out.ranks[idx] = v.to_string();
            } else if matches!(prefix.trim(), "k" | "K") && out.ranks[0].is_empty() {
                out.ranks[0] = v.to_string();
            }
        }
    } else {
        for (pos, tok) in tokens.iter().take(N_RANKS).enumerate() {
            let v = tok.trim();
            if !is_uninformative_taxon(v) {
                out.ranks[pos] = v.to_string();
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
enum TaxFormat {
    /// `contig_id\tstatus\tANI\tref_name\tlineage[...]`
    Sketch {
        contig_col: usize,
        status_col: usize,
        lineage_col: usize,
    },
    /// `contigs\tpredictions` (2-column VAMB format)
    TwoCol {
        contig_col: usize,
        lineage_col: usize,
    },
    /// Separate columns for `domain, phylum, class, order, family, genus, species`.
    RankSplit {
        contig_col: usize,
        rank_cols: [Option<usize>; N_RANKS],
    },
}

fn detect_format(first_cols: &[&str]) -> (TaxFormat, bool) {
    let lower: Vec<String> = first_cols
        .iter()
        .map(|s| s.trim().to_ascii_lowercase())
        .collect();

    // Check for rank-split table (`domain`, `phylum`, `class`, ...).
    let mut rank_cols = [None; N_RANKS];
    let mut matched_ranks = 0usize;
    for (idx, col) in lower.iter().enumerate() {
        let r = match col.as_str() {
            "domain" | "superkingdom" | "kingdom" => Some(0),
            "phylum" => Some(1),
            "class" => Some(2),
            "order" => Some(3),
            "family" => Some(4),
            "genus" => Some(5),
            "species" => Some(6),
            _ => None,
        };
        if let Some(ri) = r {
            if rank_cols[ri].is_none() {
                rank_cols[ri] = Some(idx);
                matched_ranks += 1;
            }
        }
    }
    if matched_ranks >= 3 {
        let contig_col = lower
            .iter()
            .position(|c| matches!(c.as_str(), "contig" | "contig_id" | "contigs" | "contigname" | "query"))
            .unwrap_or(0);
        return (
            TaxFormat::RankSplit {
                contig_col,
                rank_cols,
            },
            true,
        );
    }

    // Check for `sketch-rs` / `sendsketch` header (`contig_id\tstatus\tANI\tref_name\tlineage`).
    if first_cols.len() >= 5 {
        let is_sketch_hdr = matches!(
            lower[0].as_str(),
            "contig_id" | "contig" | "query" | "query_id" | "bin_id" | "name"
        ) && (lower[1] == "status"
            || lower.iter().any(|c| c == "lineage" || c == "taxonomy" || c == "gtdb_lineage"));
        if is_sketch_hdr {
            let status_col = lower.iter().position(|c| c == "status").unwrap_or(1);
            let lineage_col = lower
                .iter()
                .position(|c| matches!(c.as_str(), "lineage" | "taxonomy" | "gtdb_lineage" | "predictions"))
                .unwrap_or(4);
            return (
                TaxFormat::Sketch {
                    contig_col: 0,
                    status_col,
                    lineage_col,
                },
                true,
            );
        }

        // Headerless `sketch-rs` / `sendsketch` 5-col data row.
        if matches!(lower[1].as_str(), "classified" | "unclassified") {
            return (
                TaxFormat::Sketch {
                    contig_col: 0,
                    status_col: 1,
                    lineage_col: 4,
                },
                false,
            );
        }

        // Kaiju/Kraken multi-column format: pick the column containing `;` or rank prefixes.
        let is_hdr = matches!(
            lower[0].as_str(),
            "contig" | "contigs" | "contig_id" | "contigname" | "query" | "read"
        );
        let lin_col = if is_hdr {
            lower
                .iter()
                .rposition(|c| matches!(c.as_str(), "lineage" | "taxonomy" | "predictions" | "classification"))
                .unwrap_or(first_cols.len() - 1)
        } else {
            first_cols
                .iter()
                .rposition(|c| c.contains(';') || c.contains("__"))
                .unwrap_or(first_cols.len() - 1)
        };
        return (
            TaxFormat::TwoCol {
                contig_col: 0,
                lineage_col: lin_col,
            },
            is_hdr,
        );
    }

    // Standard 2-column (or 3-4 column) VAMB format: `contigs\tpredictions`.
    let is_hdr = matches!(
        lower[0].as_str(),
        "contigs" | "contig" | "contig_id" | "contigname" | "name" | "id" | "query"
    ) && (first_cols.len() < 2
        || matches!(
            lower[1].as_str(),
            "predictions" | "prediction" | "taxonomy" | "lineage" | "taxon" | "gtdb" | "classification"
        ));
    let lin_col = if first_cols.len() >= 2 {
        if is_hdr {
            lower
                .iter()
                .rposition(|c| matches!(c.as_str(), "predictions" | "prediction" | "taxonomy" | "lineage" | "taxon"))
                .unwrap_or(first_cols.len() - 1)
        } else {
            first_cols
                .iter()
                .rposition(|c| c.contains(';') || c.contains("__"))
                .unwrap_or(first_cols.len() - 1)
        }
    } else {
        1
    };
    (
        TaxFormat::TwoCol {
            contig_col: 0,
            lineage_col: lin_col,
        },
        is_hdr,
    )
}

fn parse_row(cols: &[&str], fmt: &TaxFormat) -> Option<(String, RawLineage)> {
    match fmt {
        TaxFormat::Sketch {
            contig_col,
            status_col,
            lineage_col,
        } => {
            let cid = cols.get(*contig_col)?.trim();
            if cid.is_empty() {
                return None;
            }
            if let Some(st) = cols.get(*status_col) {
                if st.trim().eq_ignore_ascii_case("unclassified") {
                    return None;
                }
            }
            let raw = cols.get(*lineage_col).copied().unwrap_or("");
            let lin = parse_lineage_str(raw);
            if lin.is_empty() {
                None
            } else {
                Some((cid.to_string(), lin))
            }
        }
        TaxFormat::TwoCol {
            contig_col,
            lineage_col,
        } => {
            let cid = cols.get(*contig_col)?.trim();
            if cid.is_empty() {
                return None;
            }
            let raw = cols.get(*lineage_col).copied().unwrap_or("");
            let lin = parse_lineage_str(raw);
            if lin.is_empty() {
                None
            } else {
                Some((cid.to_string(), lin))
            }
        }
        TaxFormat::RankSplit {
            contig_col,
            rank_cols,
        } => {
            let cid = cols.get(*contig_col)?.trim();
            if cid.is_empty() {
                return None;
            }
            let mut lin = RawLineage::default();
            for r in 0..N_RANKS {
                if let Some(ci) = rank_cols[r] {
                    if let Some(&val) = cols.get(ci) {
                        let v = val.trim();
                        let cleaned = if let Some((_, stripped)) = v.split_once("__") {
                            stripped.trim()
                        } else {
                            v
                        };
                        if !is_uninformative_taxon(cleaned) {
                            lin.ranks[r] = cleaned.to_string();
                        }
                    }
                }
            }
            if lin.is_empty() {
                None
            } else {
                Some((cid.to_string(), lin))
            }
        }
    }
}

/// Read contig taxonomy annotations from any supported TSV format (plain or gzipped).
pub fn read_taxonomy_map(path: &Path) -> Result<HashMap<String, RawLineage>, String> {
    let mut reader = open_buf_reader(path)?;
    let mut map: HashMap<String, RawLineage> = HashMap::new();
    let mut line = String::new();
    let mut fmt_opt: Option<TaxFormat> = None;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading taxonomy {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        if fmt_opt.is_none() {
            let (fmt, is_hdr) = detect_format(&cols);
            if !is_hdr {
                if let Some((cid, lin)) = parse_row(&cols, &fmt) {
                    map.insert(cid, lin);
                }
            }
            fmt_opt = Some(fmt);
            continue;
        }
        if let Some(ref fmt) = fmt_opt {
            if let Some((cid, lin)) = parse_row(&cols, fmt) {
                map.insert(cid, lin);
            }
        }
    }

    Ok(map)
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Build the interned `TaxonTable` and compact hashed+SVD hierarchical taxonomy embedding
/// aligned to `contig_names`. Unclassified and domain-only contigs receive exact zero vectors.
pub fn build_taxon_table(
    contig_names: &[String],
    raw_map: &HashMap<String, RawLineage>,
    target_tax_dim: usize,
    seed: u64,
    threads: usize,
) -> TaxonTable {
    let n = contig_names.len();
    if n == 0 || raw_map.is_empty() {
        return TaxonTable::empty(n);
    }

    let mut interners: [HashMap<String, u32>; N_RANKS] = std::array::from_fn(|_| HashMap::new());
    let mut lineages = vec![LineageIds::default(); n];
    let mut has_tax = vec![false; n];
    let mut n_classified = 0usize;
    let mut n_domain_only = 0usize;
    let mut n_unclassified = 0usize;

    for (i, name) in contig_names.iter().enumerate() {
        if let Some(raw) = raw_map.get(name) {
            let mut ids = LineageIds::default();
            for r in 0..N_RANKS {
                if !raw.ranks[r].is_empty() {
                    let key = raw.ranks[r].to_ascii_lowercase();
                    let next_id = (interners[r].len() as u32) + 1;
                    let tid = *interners[r].entry(key).or_insert(next_id);
                    ids.ranks[r] = tid;
                }
            }
            lineages[i] = ids;
            if ids.has_phylum_or_deeper() {
                has_tax[i] = true;
                n_classified += 1;
            } else if ids.ranks[0] != 0 {
                n_domain_only += 1;
            } else {
                n_unclassified += 1;
            }
        } else {
            n_unclassified += 1;
        }
    }

    let eukaryota_domain_id = interners[0].get("eukaryota").copied();

    if n_classified == 0 || target_tax_dim == 0 {
        return TaxonTable {
            lineages,
            has_tax,
            embeddings: Vec::new(),
            tax_dim: 0,
            eukaryota_domain_id,
            n_classified,
            n_domain_only,
            n_unclassified,
        };
    }

    // Step 1: Build rank-weighted signed-hash vectors in R^{HASH_DIM} for classified contigs.
    let mut hashed = vec![0.0f32; n * HASH_DIM];
    let salt = seed ^ 0x517cc1b727220a95;
    for i in 0..n {
        if !has_tax[i] {
            continue;
        }
        let dst = &mut hashed[i * HASH_DIM..(i + 1) * HASH_DIM];
        let ranks = lineages[i].ranks;
        for r in 1..N_RANKS {
            let tid = ranks[r];
            if tid == 0 {
                continue;
            }
            let amp = (RANK_WEIGHTS[r] / (HASH_PROJS as f32)).sqrt();
            let base_key = ((r as u64) << 40) | (tid as u64) ^ salt;
            for p in 0..HASH_PROJS {
                let h = splitmix64(base_key.wrapping_add((p as u64).wrapping_mul(0x9e3779b97f4a7c15)));
                let bucket = (h as usize) & (HASH_DIM - 1);
                let sign = if ((h >> 63) & 1) == 0 { 1.0f32 } else { -1.0f32 };
                dst[bucket] += sign * amp;
            }
        }
    }

    // Step 2: Compute HASH_DIM x HASH_DIM Gram matrix over classified contigs only
    // (never mean-centering, so unclassified zero vectors remain strictly neutral).
    let n_threads = threads.max(1).min(n.max(1));
    let chunk_rows = (n + n_threads - 1) / n_threads;
    let hashed_ref = &hashed;
    let has_tax_ref = &has_tax;
    let mut partial_gram: Vec<Vec<f64>> = (0..n_threads)
        .map(|_| vec![0.0f64; HASH_DIM * HASH_DIM])
        .collect();

    std::thread::scope(|sc| {
        for (t_idx, gram) in partial_gram.iter_mut().enumerate() {
            let start = t_idx * chunk_rows;
            if start >= n {
                continue;
            }
            let end = (start + chunk_rows).min(n);
            sc.spawn(move || {
                for r in start..end {
                    if !has_tax_ref[r] {
                        continue;
                    }
                    let row = &hashed_ref[r * HASH_DIM..(r + 1) * HASH_DIM];
                    for a in 0..HASH_DIM {
                        let xa = row[a] as f64;
                        if xa == 0.0 {
                            continue;
                        }
                        let ga = &mut gram[a * HASH_DIM..(a + 1) * HASH_DIM];
                        for b in a..HASH_DIM {
                            ga[b] += xa * (row[b] as f64);
                        }
                    }
                }
            });
        }
    });

    let mut gram = vec![0.0f64; HASH_DIM * HASH_DIM];
    let inv_nc = 1.0 / (n_classified as f64);
    for p in &partial_gram {
        for a in 0..HASH_DIM {
            for b in a..HASH_DIM {
                gram[a * HASH_DIM + b] += p[a * HASH_DIM + b];
            }
        }
    }
    for a in 0..HASH_DIM {
        for b in a..HASH_DIM {
            let v = gram[a * HASH_DIM + b] * inv_nc;
            gram[a * HASH_DIM + b] = v;
            gram[b * HASH_DIM + a] = v;
        }
    }

    let (eigvals, eigvecs) = crate::features::jacobi_eigen_sym(&mut gram, HASH_DIM);
    let mut order: Vec<usize> = (0..HASH_DIM).collect();
    order.sort_by(|&a, &b| eigvals[b].total_cmp(&eigvals[a]));

    let tax_dim = target_tax_dim.min(HASH_DIM);
    let mut proj = vec![0.0f32; tax_dim * HASH_DIM];
    for (out_j, &eig_idx) in order.iter().take(tax_dim).enumerate() {
        for col in 0..HASH_DIM {
            proj[out_j * HASH_DIM + col] = eigvecs[col * HASH_DIM + eig_idx] as f32;
        }
    }

    // Step 3: Project classified contigs into R^{tax_dim} and L2-normalize; keep unclassified at 0.
    let mut embeddings = vec![0.0f32; n * tax_dim];
    let proj_ref = &proj;
    std::thread::scope(|sc| {
        for (t_idx, out_chunk) in embeddings.chunks_mut(chunk_rows * tax_dim).enumerate() {
            let start = t_idx * chunk_rows;
            let n_rows = out_chunk.len() / tax_dim;
            sc.spawn(move || {
                for local_i in 0..n_rows {
                    let i = start + local_i;
                    if !has_tax_ref[i] {
                        continue;
                    }
                    let hr = &hashed_ref[i * HASH_DIM..(i + 1) * HASH_DIM];
                    let yr = &mut out_chunk[local_i * tax_dim..(local_i + 1) * tax_dim];
                    let mut n2 = 0.0f32;
                    for o in 0..tax_dim {
                        let pr = &proj_ref[o * HASH_DIM..(o + 1) * HASH_DIM];
                        let mut acc = 0.0f32;
                        for j in 0..HASH_DIM {
                            acc += hr[j] * pr[j];
                        }
                        yr[o] = acc;
                        n2 += acc * acc;
                    }
                    if n2 > 1e-12 {
                        let inv = 1.0 / n2.sqrt();
                        for v in yr.iter_mut() {
                            *v *= inv;
                        }
                    }
                }
            });
        }
    });

    TaxonTable {
        lineages,
        has_tax,
        embeddings,
        tax_dim,
        eukaryota_domain_id,
        n_classified,
        n_domain_only,
        n_unclassified,
    }
}

/// True when two lineages have a confident deep-clade conflict at domain (`0`),
/// phylum (`1`), or class (`2`). Returns `false` whenever either contig is missing
/// the compared rank (preserving unclassified neutrality).
#[allow(dead_code)]
#[inline]
pub fn is_deep_tax_conflict(lin_a: &LineageIds, lin_b: &LineageIds) -> bool {
    for r in 0..=2usize {
        let a = lin_a.ranks[r];
        let b = lin_b.ranks[r];
        if a != 0 && b != 0 && a != b {
            return true;
        }
    }
    false
}

/// Blend feature cosine distance `d_feat` in `[0, 2]` with hierarchical taxonomy
/// agreement and soft conflict separation in the joint normalized feature space.
///
/// Guarantees:
/// - When `tax_weight == 0`, returns exact `d_feat`.
/// - Cross-domain conflicts (`Bacteria` vs `Eukaryota`/`Archaea`/`Viruses`) add strong separation.
/// - When either contig lacks phylum-or-deeper taxonomy, returns exact `d_feat`
///   (unclassified neutrality: no false attraction and no penalty joining classified bins).
/// - When both contigs have phylum-or-deeper taxonomy:
///   - Blends `d_feat` with the compact SVD taxonomy embedding distance and soft rank
///     conflict penalties so distinct clades form a sharp bimodal valley wall inside
///     `[0, max_radius]` without wiping out the inter-genome background.
#[allow(dead_code)]
#[inline]
pub fn blend_tax_distance(
    d_feat: f32,
    lin_a: &LineageIds,
    has_tax_a: bool,
    emb_a: &[f32],
    lin_b: &LineageIds,
    has_tax_b: bool,
    emb_b: &[f32],
    tax_weight: f32,
) -> f32 {
    if tax_weight <= 1e-6 {
        return d_feat;
    }

    let scale = (tax_weight / 0.35).clamp(0.0, 2.5);

    // Cross-domain separation whenever both contigs have a domain call.
    if lin_a.ranks[0] != 0 && lin_b.ranks[0] != 0 && lin_a.ranks[0] != lin_b.ranks[0] {
        return (d_feat + CONFLICT_PENALTIES[0] * scale).min(2.0);
    }

    if !has_tax_a || !has_tax_b {
        return d_feat;
    }

    let mut w_match = 0.0f32;
    let mut w_comp = 0.0f32;
    let mut first_conflict: Option<usize> = None;

    for r in 1..N_RANKS {
        let a = lin_a.ranks[r];
        let b = lin_b.ranks[r];
        if a != 0 && b != 0 {
            w_comp += RANK_WEIGHTS[r];
            if a == b {
                if first_conflict.is_none() {
                    w_match += RANK_WEIGHTS[r];
                }
            } else if first_conflict.is_none() {
                first_conflict = Some(r);
            }
        }
    }

    let s_emb = if !emb_a.is_empty() && emb_a.len() == emb_b.len() {
        let mut dot = 0.0f32;
        for j in 0..emb_a.len() {
            dot += emb_a[j] * emb_b[j];
        }
        dot.clamp(0.0, 1.0)
    } else {
        0.0
    };

    if let Some(rc) = first_conflict {
        if rc <= 3 {
            let pen = CONFLICT_PENALTIES[rc] * scale;
            let emb_term = 0.02 * tax_weight * (1.0 - s_emb);
            return (d_feat + pen + emb_term).min(2.0);
        }
    }

    if w_comp <= 0.0 {
        return d_feat;
    }

    // Compatible lineages: mild contraction keeps classified and unclassified contigs
    // calibrated on the same scale while sharpening the intra-genome peak.
    let s_tree = w_match / (w_match + 3.0);
    let s_tax = if !emb_a.is_empty() {
        0.70 * s_tree + 0.30 * s_emb
    } else {
        s_tree
    };
    let pull = (tax_weight * 0.06 * s_tax).clamp(0.0, 0.03);
    (d_feat * (1.0 - pull)).clamp(0.0, 2.0)
}
