//! Exact CheckM2 1.1.0 feature vector construction, FASTA/GFF statistics, and DIAMOND KO parsing.
//!
//! Feature ordering (21,241 columns total):
//! - `0..22`: Metadata (`A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y, AALength, CDS`)
//! - `22..20021`: `KO_Genes` (19,999 raw KO hit counts)
//! - `20021..20437`: `KO_Pathways` (416 presence/absence pathway fractions)
//! - `20437..21194`: `KO_Modules` (757 raw-count module sums divided by original definition length)
//! - `21194..21241`: `KO_Categories` (47 presence/absence category fractions)

use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;

use crate::json::{parse_json, JsonValue};
use crate::zlib::open_maybe_gz;

pub const AMINO_ACIDS: [u8; 20] = [
    b'A', b'C', b'D', b'E', b'F', b'G', b'H', b'I', b'K', b'L', b'M', b'N', b'P', b'Q', b'R', b'S',
    b'T', b'V', b'W', b'Y',
];

pub const DIAMOND_HEADER_SEPARATOR: char = '\u{03A9}'; // 'Ω'

#[derive(Clone, Debug)]
pub struct GroupDef {
    pub ko_indices: Vec<usize>,
    pub denominator: f64,
}

#[derive(Clone, Debug)]
pub struct KeggSchema {
    pub metadata_len: usize,
    pub ko_count: usize,
    pub ko_to_idx: HashMap<String, usize>,
    pub pathway_names: Vec<String>,
    pub pathways: Vec<GroupDef>,
    pub modules: Vec<GroupDef>,
    pub categories: Vec<GroupDef>,
    pub total_features: usize,
    pub specific_len: usize,
}

impl KeggSchema {
    pub fn load(data_dir: &Path) -> Result<Self, String> {
        let fo_path = data_dir.join("feature_ordering.json");
        let pcm_path = data_dir.join("kegg_path_category_mapping.json");
        let md_path = data_dir.join("module_definitions.json");

        let fo_str = std::fs::read_to_string(&fo_path)
            .map_err(|e| format!("Failed to read '{}': {}", fo_path.display(), e))?;
        let pcm_str = std::fs::read_to_string(&pcm_path)
            .map_err(|e| format!("Failed to read '{}': {}", pcm_path.display(), e))?;
        let md_str = std::fs::read_to_string(&md_path)
            .map_err(|e| format!("Failed to read '{}': {}", md_path.display(), e))?;

        let fo = parse_json(&fo_str)?;
        let pcm = parse_json(&pcm_str)?;
        let md = parse_json(&md_str)?;

        Self::from_json(&fo, &pcm, &md)
    }

    pub fn from_json(
        fo: &JsonValue,
        pcm: &JsonValue,
        md: &JsonValue,
    ) -> Result<Self, String> {
        let metadata_order = extract_str_list(fo, "Metadata")?;
        let ko_order = extract_str_list(fo, "KO_Genes")?;
        let pathway_order = extract_str_list(fo, "KO_Pathways")?;
        let module_order = extract_str_list(fo, "KO_Modules")?;
        let category_order = extract_str_list(fo, "KO_Categories")?;

        let mut ko_to_idx = HashMap::with_capacity(ko_order.len());
        for (i, ko) in ko_order.iter().enumerate() {
            ko_to_idx.insert(ko.clone(), i);
        }

        // Parse kegg_path_category_mapping.json (column-oriented DataFrame JSON:
        // {"Kegg_ID": {"0": "K...", ...}, "KO_Pathways": {"0": "..."}, "KO_Categories": {"0": "..."}}
        // or arrays).
        let kegg_ids = extract_column_map(pcm, "Kegg_ID")?;
        let path_col = extract_column_map(pcm, "KO_Pathways")?;
        let cat_col = extract_column_map(pcm, "KO_Categories")?;

        let mut pathway_members: HashMap<String, Vec<usize>> = HashMap::new();
        let mut category_members: HashMap<String, Vec<usize>> = HashMap::new();
        let mut pathway_total_len: HashMap<String, usize> = HashMap::new();
        let mut category_total_len: HashMap<String, usize> = HashMap::new();

        for (row_key, ko_id) in &kegg_ids {
            if let Some(pw) = path_col.get(row_key) {
                *pathway_total_len.entry(pw.clone()).or_insert(0) += 1;
                if let Some(&ko_idx) = ko_to_idx.get(ko_id) {
                    pathway_members.entry(pw.clone()).or_default().push(ko_idx);
                }
            }
            if let Some(cat) = cat_col.get(row_key) {
                *category_total_len.entry(cat.clone()).or_insert(0) += 1;
                if let Some(&ko_idx) = ko_to_idx.get(ko_id) {
                    category_members
                        .entry(cat.clone())
                        .or_default()
                        .push(ko_idx);
                }
            }
        }

        let pathways: Vec<GroupDef> = pathway_order
            .iter()
            .map(|pw| {
                let members = pathway_members.remove(pw).unwrap_or_default();
                let denom = pathway_total_len.get(pw).copied().unwrap_or(1).max(1) as f64;
                GroupDef {
                    ko_indices: members,
                    denominator: denom,
                }
            })
            .collect();

        let categories: Vec<GroupDef> = category_order
            .iter()
            .map(|cat| {
                let members = category_members.remove(cat).unwrap_or_default();
                let denom = category_total_len.get(cat).copied().unwrap_or(1).max(1) as f64;
                GroupDef {
                    ko_indices: members,
                    denominator: denom,
                }
            })
            .collect();

        // Parse module_definitions.json preserving CheckM2's module order.
        let md_entries = md
            .as_object_entries()
            .ok_or_else(|| "module_definitions.json must be a JSON object".to_string())?;
        let mut md_map: HashMap<&str, &[JsonValue]> = HashMap::with_capacity(md_entries.len());
        for (k, v) in md_entries {
            if let Some(arr) = v.as_array() {
                md_map.insert(k.as_str(), arr);
            }
        }

        // CheckM2's calculate_module_completeness iterates module_definitions.keys()
        // (matching KO_Modules order) and divides the sum of raw KO counts by the
        // pre-filtered definition length.
        let mod_keys: Vec<&str> = if md_entries.len() == module_order.len() {
            md_entries.iter().map(|(k, _)| k.as_str()).collect()
        } else {
            module_order.iter().map(|s| s.as_str()).collect()
        };

        let modules: Vec<GroupDef> = mod_keys
            .iter()
            .map(|m| {
                if let Some(arr) = md_map.get(m) {
                    let orig_len = arr.len().max(1) as f64;
                    let mut indices = Vec::with_capacity(arr.len());
                    for item in *arr {
                        if let Some(ko) = item.as_str() {
                            if let Some(&idx) = ko_to_idx.get(ko) {
                                indices.push(idx);
                            }
                        }
                    }
                    GroupDef {
                        ko_indices: indices,
                        denominator: orig_len,
                    }
                } else {
                    GroupDef {
                        ko_indices: Vec::new(),
                        denominator: 1.0,
                    }
                }
            })
            .collect();

        let metadata_len = metadata_order.len();
        let ko_count = ko_order.len();
        let specific_len = metadata_len + ko_count;
        let total_features = specific_len + pathways.len() + modules.len() + categories.len();

        Ok(Self {
            metadata_len,
            ko_count,
            ko_to_idx,
            pathway_names: pathway_order,
            pathways,
            modules,
            categories,
            total_features,
            specific_len,
        })
    }

    /// Constructs the exact 21,241-element feature vector for one genome.
    pub fn build_feature_vector(
        &self,
        meta: &ProteinMetadata,
        ko_counts: &HashMap<usize, u32>,
    ) -> Vec<f64> {
        let mut vec = vec![0.0f64; self.total_features];

        // 0..20: 20 canonical amino acid counts, 20: AALength, 21: CDS.
        for i in 0..20 {
            vec[i] = meta.aa_counts[i] as f64;
        }
        vec[20] = meta.aa_length as f64;
        vec[21] = meta.cds_count as f64;

        // 22..22+ko_count: raw KO hit counts.
        let ko_base = self.metadata_len;
        for (&ko_idx, &cnt) in ko_counts {
            if ko_idx < self.ko_count {
                vec[ko_base + ko_idx] = cnt as f64;
            }
        }

        // Pathways: presence/absence (clamped to 1) divided by total pathway KO count.
        let pw_base = ko_base + self.ko_count;
        for (pi, group) in self.pathways.iter().enumerate() {
            let mut present: usize = 0;
            for &ko_idx in &group.ko_indices {
                if vec[ko_base + ko_idx] > 0.0 {
                    present += 1;
                }
            }
            vec[pw_base + pi] = (present as f64) / group.denominator;
        }

        // Modules: raw KO counts summed (including duplicates in definition) divided by
        // original definition length, matching CheckM2 keggData.py:calculate_module_completeness.
        let mod_base = pw_base + self.pathways.len();
        for (mi, group) in self.modules.iter().enumerate() {
            let mut sum = 0.0f64;
            for &ko_idx in &group.ko_indices {
                sum += vec[ko_base + ko_idx];
            }
            vec[mod_base + mi] = sum / group.denominator;
        }

        // Categories: presence/absence (clamped to 1) divided by total category KO count.
        let cat_base = mod_base + self.modules.len();
        for (ci, group) in self.categories.iter().enumerate() {
            let mut present: usize = 0;
            for &ko_idx in &group.ko_indices {
                if vec[ko_base + ko_idx] > 0.0 {
                    present += 1;
                }
            }
            vec[cat_base + ci] = (present as f64) / group.denominator;
        }

        vec
    }
}

fn extract_str_list(obj: &JsonValue, key: &str) -> Result<Vec<String>, String> {
    let arr = obj
        .get(key)
        .and_then(|v| v.as_array())
        .ok_or_else(|| format!("Missing JSON array '{}'", key))?;
    let mut out = Vec::with_capacity(arr.len());
    for item in arr {
        let s = item
            .as_str()
            .ok_or_else(|| format!("Non-string entry in '{}'", key))?;
        out.push(s.to_string());
    }
    Ok(out)
}

fn extract_column_map(obj: &JsonValue, key: &str) -> Result<HashMap<String, String>, String> {
    let col = obj
        .get(key)
        .ok_or_else(|| format!("Missing column '{}' in kegg_path_category_mapping.json", key))?;
    if let Some(entries) = col.as_object_entries() {
        let mut map = HashMap::with_capacity(entries.len());
        for (k, v) in entries {
            if let Some(s) = v.as_str() {
                map.insert(k.clone(), s.to_string());
            }
        }
        Ok(map)
    } else if let Some(arr) = col.as_array() {
        let mut map = HashMap::with_capacity(arr.len());
        for (i, v) in arr.iter().enumerate() {
            if let Some(s) = v.as_str() {
                map.insert(i.to_string(), s.to_string());
            }
        }
        Ok(map)
    } else {
        Err(format!("Unexpected JSON type for column '{}'", key))
    }
}

#[derive(Clone, Debug, Default)]
pub struct ProteinMetadata {
    pub aa_counts: [u64; 20],
    pub aa_length: u64,
    pub cds_count: u64,
    pub avg_gene_len: f64,
}

#[derive(Clone, Debug, Default)]
pub struct GenomeStats {
    pub genome_size: u64,
    pub gc_content: f64,
    pub contig_n50: u64,
    pub total_contigs: u64,
    pub max_contig_length: u64,
}

/// Computes CheckM2 protein metadata directly from a `.faa` or `.faa.gz` file.
///
/// Deduplicates duplicate protein headers by keeping the last record (matching
/// CheckM2's `SeqReader.read_nucleotide_sequences` dictionary insertion).
pub fn compute_protein_metadata(faa_path: &Path) -> Result<ProteinMetadata, String> {
    let reader = open_maybe_gz(faa_path)
        .map_err(|e| format!("Failed to open '{}': {}", faa_path.display(), e))?;
    compute_protein_metadata_from_reader(reader)
}

pub fn compute_protein_metadata_from_reader<R: BufRead>(
    mut reader: R,
) -> Result<ProteinMetadata, String> {
    let mut aa_lookup = [255u8; 256];
    for (idx, &aa) in AMINO_ACIDS.iter().enumerate() {
        aa_lookup[aa as usize] = idx as u8;
    }

    // Track per-record stats to handle any duplicate headers identically to Python dict overwrite.
    let mut records: HashMap<String, ([u64; 20], u64)> = HashMap::new();
    let mut cur_name: Option<String> = None;
    let mut cur_counts = [0u64; 20];
    let mut cur_len: u64 = 0;

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading protein FASTA: {}", e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(|c| c == '\n' || c == '\r');
        if trimmed.is_empty() {
            continue;
        }
        if let Some(hdr) = trimmed.strip_prefix('>') {
            if let Some(prev) = cur_name.take() {
                records.insert(prev, (cur_counts, cur_len));
            }
            let name = hdr.split(' ').next().unwrap_or("").to_string();
            cur_name = Some(name);
            cur_counts = [0u64; 20];
            cur_len = 0;
        } else if cur_name.is_some() {
            let seq = trimmed.trim();
            cur_len += seq.len() as u64;
            for &b in seq.as_bytes() {
                let slot = aa_lookup[b as usize];
                if slot < 20 {
                    cur_counts[slot as usize] += 1;
                }
            }
        }
    }
    if let Some(prev) = cur_name.take() {
        records.insert(prev, (cur_counts, cur_len));
    }

    let mut total_counts = [0u64; 20];
    let mut total_len: u64 = 0;
    let cds_count = records.len() as u64;
    for (counts, len) in records.values() {
        total_len += *len;
        for i in 0..20 {
            total_counts[i] += counts[i];
        }
    }
    let avg_gene_len = if cds_count > 0 {
        (total_len as f64) / (cds_count as f64)
    } else {
        0.0
    };

    Ok(ProteinMetadata {
        aa_counts: total_counts,
        aa_length: total_len,
        cds_count,
        avg_gene_len,
    })
}

/// Computes CheckM2 genome assembly statistics (`Genome_Size`, `GC_Content`,
/// `Contig_N50`, `Total_Contigs`, `Max_Contig_Length`) from a nucleotide FASTA or `.gz`.
pub fn compute_genome_stats(fa_path: &Path) -> Result<GenomeStats, String> {
    let reader = open_maybe_gz(fa_path)
        .map_err(|e| format!("Failed to open '{}': {}", fa_path.display(), e))?;
    compute_genome_stats_from_reader(reader)
}

pub fn compute_genome_stats_from_reader<R: BufRead>(mut reader: R) -> Result<GenomeStats, String> {
    let mut contigs: HashMap<String, (u64, u64, u64)> = HashMap::new(); // (len, gc, at)
    let mut cur_name: Option<String> = None;
    let mut cur_len: u64 = 0;
    let mut cur_gc: u64 = 0;
    let mut cur_at: u64 = 0;

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading genome FASTA: {}", e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(|c| c == '\n' || c == '\r');
        if trimmed.is_empty() {
            continue;
        }
        if let Some(hdr) = trimmed.strip_prefix('>') {
            if let Some(prev) = cur_name.take() {
                contigs.insert(prev, (cur_len, cur_gc, cur_at));
            }
            let name = hdr.split(' ').next().unwrap_or("").to_string();
            cur_name = Some(name);
            cur_len = 0;
            cur_gc = 0;
            cur_at = 0;
        } else if cur_name.is_some() {
            cur_len += trimmed.len() as u64;
            for &b in trimmed.as_bytes() {
                match b {
                    b'G' | b'C' | b'g' | b'c' => cur_gc += 1,
                    b'A' | b'T' | b'a' | b't' => cur_at += 1,
                    _ => {}
                }
            }
        }
    }
    if let Some(prev) = cur_name.take() {
        contigs.insert(prev, (cur_len, cur_gc, cur_at));
    }

    let mut lengths: Vec<u64> = Vec::with_capacity(contigs.len());
    let mut total_bases: u64 = 0;
    let mut total_gc: u64 = 0;
    let mut total_at: u64 = 0;
    let mut max_len: u64 = 0;
    for &(len, gc, at) in contigs.values() {
        lengths.push(len);
        total_bases += len;
        total_gc += gc;
        total_at += at;
        if len > max_len {
            max_len = len;
        }
    }

    // Matches CheckM2 prodigal.py:78 -> GC / (AT + GC + 1).
    let gc_content = (total_gc as f64) / ((total_at + total_gc + 1) as f64);
    let contig_n50 = calculate_checkm2_n50(&mut lengths);

    Ok(GenomeStats {
        genome_size: total_bases,
        gc_content,
        contig_n50,
        total_contigs: lengths.len() as u64,
        max_contig_length: max_len,
    })
}

/// Computes the exact weighted median N50 matching CheckM2 `prodigal.py:__calculate_N50`
/// and `predictQuality.py:int(N50)` in O(n log n) time and O(1) extra memory.
pub fn calculate_checkm2_n50(lengths: &mut [u64]) -> u64 {
    if lengths.is_empty() {
        return 0;
    }
    lengths.sort_unstable();
    let total_weight: u128 = lengths.iter().map(|&l| l as u128).sum();
    if total_weight == 0 {
        return 0;
    }

    let value_at = |target_idx: u128, sorted: &[u64]| -> u64 {
        let mut acc: u128 = 0;
        for &l in sorted {
            let next = acc + l as u128;
            if target_idx < next {
                return l;
            }
            acc = next;
        }
        *sorted.last().unwrap_or(&0)
    };

    if total_weight % 2 == 0 {
        let lo = value_at(total_weight / 2 - 1, lengths);
        let hi = value_at(total_weight / 2, lengths);
        (lo + hi) / 2
    } else {
        value_at(total_weight / 2, lengths)
    }
}

/// Computes exact CheckM2 coding density from a Prodigal/orfcall-rs GFF file.
///
/// Mirrors `ProdigalGeneFeatureParser.__buildCodingBaseMask` where each contig
/// marks `[start, min(end + 1, last_coding_base))` in a 0-indexed mask of length `last_coding_base`.
pub fn compute_coding_density_from_gff(gff_path: &Path, total_bases: u64) -> Result<f64, String> {
    if total_bases == 0 {
        return Ok(0.0);
    }
    let reader = open_maybe_gz(gff_path)
        .map_err(|e| format!("Failed to open GFF '{}': {}", gff_path.display(), e))?;
    compute_coding_density_from_gff_reader(reader, total_bases)
}

pub fn compute_coding_density_from_gff_reader<R: BufRead>(
    mut reader: R,
    total_bases: u64,
) -> Result<f64, String> {
    if total_bases == 0 {
        return Ok(0.0);
    }
    let mut by_contig: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading GFF: {}", e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed == "\"" {
            continue;
        }
        let mut cols = trimmed.split('\t');
        let seq_id = match cols.next() {
            Some(s) => s,
            None => continue,
        };
        let _source = cols.next();
        let _ftype = cols.next();
        let start = match cols.next().and_then(|s| s.parse::<u64>().ok()) {
            Some(v) => v,
            None => continue,
        };
        let end = match cols.next().and_then(|s| s.parse::<u64>().ok()) {
            Some(v) => v,
            None => continue,
        };
        by_contig
            .entry(seq_id.to_string())
            .or_default()
            .push((start, end));
    }

    let mut total_coding_bases: u64 = 0;
    for intervals in by_contig.values_mut() {
        let last_end = intervals.iter().map(|&(_, e)| e).max().unwrap_or(0);
        if last_end == 0 {
            continue;
        }
        // Clip each [start, end + 1) to last_end, matching NumPy slice [start:end+1] on len=last_end.
        let mut clipped: Vec<(u64, u64)> = intervals
            .iter()
            .filter_map(|&(s, e)| {
                let lo = s.min(last_end);
                let hi = (e + 1).min(last_end);
                if lo < hi {
                    Some((lo, hi))
                } else {
                    None
                }
            })
            .collect();
        clipped.sort_unstable();
        let mut merged_start = 0u64;
        let mut merged_end = 0u64;
        let mut has_active = false;
        for (s, e) in clipped {
            if !has_active {
                merged_start = s;
                merged_end = e;
                has_active = true;
            } else if s <= merged_end {
                if e > merged_end {
                    merged_end = e;
                }
            } else {
                total_coding_bases += merged_end - merged_start;
                merged_start = s;
                merged_end = e;
            }
        }
        if has_active {
            total_coding_bases += merged_end - merged_start;
        }
    }

    Ok((total_coding_bases as f64) / (total_bases as f64))
}

#[derive(Clone, Debug, Default)]
pub struct DiamondAnnotationSummary {
    /// Per-genome map of `ko_index -> count` (only KOs present in `KeggSchema`).
    pub ko_counts_by_genome: HashMap<String, HashMap<usize, u32>>,
    /// Per-genome count of all DIAMOND hit lines (including KOs outside schema) for diagnostics/euk-guard.
    pub total_hits_by_genome: HashMap<String, u64>,
}

/// Parses one or more CheckM2 DIAMOND outfmt-6 TSV files (`DIAMOND_RESULTS*.tsv`).
///
/// Expected format:
/// - Column 0: `<GenomeName>Ω<ProteinID>` (when `single_genome_fallback` is `Some(name)` and
///   no `Ω` separator is present, assigns hits to `name`).
/// - Column 1: `<UniRef100_ID>~<KO_ID>` (or direct `K\d{5}` KO ID).
pub fn parse_diamond_results(
    paths: &[&Path],
    schema: &KeggSchema,
    single_genome_fallback: Option<&str>,
) -> Result<DiamondAnnotationSummary, String> {
    let mut summary = DiamondAnnotationSummary::default();

    for path in paths {
        let mut reader = open_maybe_gz(path)
            .map_err(|e| format!("Failed to open DIAMOND TSV '{}': {}", path.display(), e))?;
        let mut line = String::new();
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("Error reading DIAMOND TSV '{}': {}", path.display(), e))?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(|c| c == '\n' || c == '\r');
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let mut cols = trimmed.split('\t');
            let col0 = match cols.next() {
                Some(s) => s,
                None => continue,
            };
            let col1 = match cols.next() {
                Some(s) => s,
                None => continue,
            };

            let genome_name = if let Some((g, _prot)) = col0.split_once(DIAMOND_HEADER_SEPARATOR) {
                g
            } else if let Some(fallback) = single_genome_fallback {
                fallback
            } else {
                continue;
            };

            *summary
                .total_hits_by_genome
                .entry(genome_name.to_string())
                .or_insert(0) += 1;

            let ko_str = if let Some((_ref_id, ko)) = col1.split_once('~') {
                ko
            } else {
                col1
            };

            if let Some(&ko_idx) = schema.ko_to_idx.get(ko_str) {
                *summary
                    .ko_counts_by_genome
                    .entry(genome_name.to_string())
                    .or_default()
                    .entry(ko_idx)
                    .or_insert(0) += 1;
            }
        }
    }

    Ok(summary)
}
