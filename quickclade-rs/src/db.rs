//! Compact offline QuickClade reference spectra database (`.qcdb`) builder, binary codec, and inspector.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::fastx::{collect_input_paths, read_all_records, stem_id};
use crate::sketch::{
    finalize_sketch_u32, finalize_sketch_u64, sketch_dna_25mers_excluding_into,
    sketch_ssu_15mers_into, InvertedIndexU32, InvertedIndexU64, DEFAULT_SCALE, DNA_SKETCH_K,
    SSU_SKETCH_K,
};
use crate::spectra::{
    comp_distance, CladeSpectrum, SpectrumCounter, K2_DIM, K3_DIM, K4_DIM, K5_DIM,
};
use crate::ssu::{extract_ssu_from_contig, rrna_operon_intervals, SsuDomain};

pub const QCDB_MAGIC: &[u8; 8] = b"QCDB0001";
pub const QCDB_VERSION: u32 = 1;
pub const N_RANKS: usize = 7;
pub const RANK_PREFIXES: [&str; N_RANKS] = ["d__", "p__", "c__", "o__", "f__", "g__", "s__"];
pub const RANK_LETTERS: [&str; N_RANKS] = ["d", "p", "c", "o", "f", "g", "s"];

/// Parse a semicolon-delimited taxonomy string into normalized prefixed ranks (`d__..s__`).
/// Prefixed fields (`d__`, `k__`, `sk__`, `p__`, `c__`, `o__`, `f__`, `g__`, `s__`) are placed
/// by their rank prefix regardless of missing intermediate ranks; unprefixed fields fall back
/// to positional order.
pub fn parse_taxonomy(raw: &str) -> [String; N_RANKS] {
    let mut out = std::array::from_fn(|i| RANK_PREFIXES[i].to_string());
    for (i, part) in raw.trim().split(';').enumerate() {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        if let Some(rest) = p.strip_prefix("k__") {
            out[0] = format!("d__{rest}");
            continue;
        }
        if let Some(rest) = p.strip_prefix("sk__") {
            out[0] = format!("d__{rest}");
            continue;
        }
        if p.starts_with("t__") {
            continue;
        }
        if let Some(rank_idx) = RANK_PREFIXES.iter().position(|pref| p.starts_with(pref)) {
            out[rank_idx] = p.to_string();
        } else if i < N_RANKS {
            out[i] = format!("{}{}", RANK_PREFIXES[i], p);
        }
    }
    out
}

/// Format a 7-rank taxonomy array as a semicolon-delimited string.
pub fn format_taxonomy(ranks: &[String; N_RANKS]) -> String {
    ranks.join(";")
}

/// Return true if a rank entry carries a taxon name beyond its 3-character prefix (e.g. `p__`).
#[inline]
pub fn rank_is_named(rank: &str) -> bool {
    rank.len() > 3 && !rank[3..].trim().is_empty()
}

/// Format a lineage prefix up to and including rank `r` (0..7).
pub fn lineage_prefix(ranks: &[String; N_RANKS], r: usize) -> String {
    ranks[..=r].join(";")
}

/// Single reference genome entry stored in `.qcdb`.
#[derive(Clone, Debug)]
pub struct RefGenome {
    pub genome_id: String,
    pub ranks: [String; N_RANKS],
    pub total_bp: u64,
    pub n_contigs: u32,
    pub spectrum: CladeSpectrum,
    pub dna_sketch_len: u32,
    pub ssu_kmer_len: u32,
    pub ssu_domain: SsuDomain,
}

/// Clade-level composition centroid at a specific taxonomic rank (`0=d .. 6=s`).
#[derive(Clone, Debug)]
pub struct CladeCentroid {
    pub rank: u8,
    pub lineage: String,
    pub taxon: String,
    pub member_count: u32,
    pub intra_radius: f32,
    pub spectrum: CladeSpectrum,
}

/// Complete offline QuickClade database loaded into memory.
#[derive(Clone, Debug)]
pub struct QuickCladeDb {
    pub scale: u32,
    pub dna_k: u8,
    pub ssu_k: u8,
    pub refs: Vec<RefGenome>,
    pub centroids: Vec<CladeCentroid>,
    pub dna_index: InvertedIndexU64,
    pub ssu_index: InvertedIndexU32,
}

/// Input manifest entry for `quickclade-rs build`.
#[derive(Clone, Debug)]
pub struct BuildEntry {
    pub genome_id: String,
    pub fasta_path: PathBuf,
    pub taxonomy: String,
}

/// Load a tab-separated manifest (`genome_id\tfasta_path\ttaxonomy`).
pub fn load_manifest<P: AsRef<Path>>(path: P) -> io::Result<Vec<BuildEntry>> {
    let f = File::open(path)?;
    let reader = BufReader::new(f);
    let mut entries = Vec::new();
    let mut first_record = true;
    for (line_idx, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("manifest line {} has fewer than 3 tab-separated columns", line_idx + 1),
            ));
        }
        if first_record {
            first_record = false;
            if cols[0].eq_ignore_ascii_case("genome_id") || cols[0].eq_ignore_ascii_case("id") {
                continue;
            }
        }
        entries.push(BuildEntry {
            genome_id: cols[0].trim().to_string(),
            fasta_path: PathBuf::from(cols[1].trim()),
            taxonomy: cols[2].trim().to_string(),
        });
    }
    Ok(entries)
}

fn extract_ncbi_accession(stem: &str) -> Option<&str> {
    let bare = stem
        .strip_prefix("RS_")
        .or_else(|| stem.strip_prefix("GB_"))
        .unwrap_or(stem);
    let rest = bare.strip_prefix("GCF_").or_else(|| bare.strip_prefix("GCA_"))?;
    let bytes = rest.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    if i == 0 {
        return None;
    }
    if i < bytes.len() && bytes[i] == b'.' {
        let dot = i;
        i += 1;
        let mut frac = 0usize;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
            frac += 1;
        }
        if frac == 0 {
            i = dot;
        }
    }
    if i < bytes.len() && bytes[i] != b'_' {
        return None;
    }
    Some(&bare[..4 + i])
}

fn candidate_genome_keys(stem: &str) -> Vec<String> {
    let mut keys = Vec::new();
    let mut push_unique = |s: &str| {
        if !s.is_empty() && !keys.iter().any(|k: &String| k == s) {
            keys.push(s.to_string());
        }
    };
    push_unique(stem);
    if let Some(stripped) = stem.strip_prefix("RS_").or_else(|| stem.strip_prefix("GB_")) {
        push_unique(stripped);
    }
    for suf in [
        "_cds_from_genomic",
        "_rna_from_genomic",
        "_translated_cds",
        "_genomic",
        "_protein",
    ] {
        if let Some(stripped) = stem.strip_suffix(suf) {
            push_unique(stripped);
        }
    }
    if let Some(acc) = extract_ncbi_accession(stem) {
        push_unique(acc);
    }
    keys
}

enum TaxEntry {
    Unique { gid: String, tax: String },
    Conflict(Vec<String>),
}

fn insert_tax_entry(
    map: &mut HashMap<String, TaxEntry>,
    key: String,
    gid: &str,
    tax: &str,
) {
    match map.get_mut(&key) {
        None => {
            map.insert(
                key,
                TaxEntry::Unique {
                    gid: gid.to_string(),
                    tax: tax.to_string(),
                },
            );
        }
        Some(TaxEntry::Unique {
            gid: prev_gid,
            tax: prev_tax,
        }) => {
            if prev_gid != gid || prev_tax != tax {
                let mut srcs = vec![prev_gid.clone()];
                if !srcs.iter().any(|s| s == gid) {
                    srcs.push(gid.to_string());
                }
                map.insert(key, TaxEntry::Conflict(srcs));
            }
        }
        Some(TaxEntry::Conflict(srcs)) => {
            if srcs.len() < 4 && !srcs.iter().any(|s| s == gid) {
                srcs.push(gid.to_string());
            }
        }
    }
}

fn resolve_taxonomy_entry<'a>(
    path: &Path,
    stem: &str,
    exact_map: &'a HashMap<String, TaxEntry>,
    alias_map: &'a HashMap<String, TaxEntry>,
) -> io::Result<Option<(&'a str, &'a str)>> {
    // Resolve literal filename and literal stem before derived aliases.
    if let Some(name) = path.file_name().and_then(|s| s.to_str()) {
        if let Some(entry) = exact_map.get(name) {
            return match entry {
                TaxEntry::Unique { gid, tax } => Ok(Some((gid.as_str(), tax.as_str()))),
                TaxEntry::Conflict(srcs) => Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "conflicting exact taxonomy entries for genome '{}' ({}): {}",
                        path.display(),
                        name,
                        srcs.join(", ")
                    ),
                )),
            };
        }
    }
    if let Some(entry) = exact_map.get(stem) {
        return match entry {
            TaxEntry::Unique { gid, tax } => Ok(Some((gid.as_str(), tax.as_str()))),
            TaxEntry::Conflict(srcs) => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "conflicting exact taxonomy entries for genome '{}' (stem '{}'): {}",
                    path.display(),
                    stem,
                    srcs.join(", ")
                ),
            )),
        };
    }

    // Fallback to derived aliases, rejecting ambiguous or conflicting matches.
    let keys = candidate_genome_keys(stem);
    let mut matched: Option<(&'a str, &'a str)> = None;
    for k in &keys {
        if let Some(entry) = alias_map.get(k) {
            match entry {
                TaxEntry::Conflict(srcs) => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "ambiguous alias '{}' for genome '{}' matches conflicting taxonomy rows: {}",
                            k,
                            path.display(),
                            srcs.join(", ")
                        ),
                    ));
                }
                TaxEntry::Unique { gid, tax } => match matched {
                    None => matched = Some((gid.as_str(), tax.as_str())),
                    Some((prev_gid, prev_tax))
                        if prev_gid != gid.as_str() || prev_tax != tax.as_str() =>
                    {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "conflicting alias matches for genome '{}': '{}' vs '{}'",
                                path.display(),
                                prev_gid,
                                gid
                            ),
                        ));
                    }
                    Some(_) => {}
                },
            }
        }
    }
    Ok(matched)
}

/// Build manifest entries from a genome directory + two-column taxonomy TSV (`genome_id\ttaxonomy`).
/// Fails if any genome FASTA has no matching taxonomy entry unless `allow_unmatched` is true.
pub fn load_dir_with_taxonomy<P: AsRef<Path>>(
    genomes_dir: &str,
    taxonomy_tsv: P,
    allow_unmatched: bool,
) -> io::Result<Vec<BuildEntry>> {
    let f = File::open(taxonomy_tsv)?;
    let reader = BufReader::new(f);
    let mut exact_map: HashMap<String, TaxEntry> = HashMap::new();
    let mut alias_map: HashMap<String, TaxEntry> = HashMap::new();
    let mut first_record = true;
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        if first_record {
            first_record = false;
            if cols[0].eq_ignore_ascii_case("genome_id") || cols[0].eq_ignore_ascii_case("id") {
                continue;
            }
        }
        let gid = cols[0].trim();
        let tax = cols[1].trim();
        insert_tax_entry(&mut exact_map, gid.to_string(), gid, tax);
        for key in candidate_genome_keys(gid) {
            insert_tax_entry(&mut alias_map, key, gid, tax);
        }
    }

    let paths = collect_input_paths(&[genomes_dir.to_string()])?;
    let mut entries = Vec::new();
    let mut unmatched: Vec<String> = Vec::new();
    for p in paths {
        let gid = stem_id(&p);
        let matched = resolve_taxonomy_entry(&p, &gid, &exact_map, &alias_map)?;
        if let Some((canon_id, tax)) = matched {
            entries.push(BuildEntry {
                genome_id: canon_id.to_string(),
                fasta_path: p,
                taxonomy: tax.to_string(),
            });
        } else if allow_unmatched {
            eprintln!(
                "[quickclade-rs] warning: skipping genome {} (stem '{}' not found in taxonomy TSV)",
                p.display(),
                gid
            );
        } else {
            unmatched.push(format!("{} (stem '{}')", p.display(), gid));
        }
    }
    if !unmatched.is_empty() {
        let preview = unmatched
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>()
            .join(", ");
        let extra = if unmatched.len() > 5 {
            format!(" (and {} more)", unmatched.len() - 5)
        } else {
            String::new()
        };
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{} genome file(s) had no matching entry in taxonomy TSV: {preview}{extra}. Pass --allow-unmatched to warn and skip",
                unmatched.len()
            ),
        ));
    }
    Ok(entries)
}

/// Build an in-memory `QuickCladeDb` from genome entries using `threads` worker threads.
pub fn build_db(entries: &[BuildEntry], scale: u32, threads: usize) -> io::Result<QuickCladeDb> {
    let n = entries.len();
    let n_threads = threads.max(1).min(n.max(1));
    let next_idx = AtomicUsize::new(0);

    type WorkerOut = (usize, RefGenome, Vec<u64>, Vec<u32>);

    let results: io::Result<Vec<WorkerOut>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            handles.push(s.spawn(|| -> io::Result<Vec<WorkerOut>> {
                let mut local = Vec::new();
                loop {
                    let i = next_idx.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let entry = &entries[i];
                    let records = read_all_records(&entry.fasta_path)?;
                    let mut counter = SpectrumCounter::new();
                    let mut dna_hashes: Vec<u64> = Vec::new();
                    let mut ssu_kmers: Vec<u32> = Vec::new();
                    let mut best_ssu_domain = SsuDomain::None;
                    let mut best_ssu_score = 0.0f32;
                    let mut n_contigs = 0u32;

                    for rec in &records {
                        n_contigs = n_contigs.saturating_add(1);
                        counter.accumulate(&rec.seq);
                        let ssus = extract_ssu_from_contig(&rec.seq);
                        let rrna_mask = rrna_operon_intervals(&ssus, rec.seq.len());
                        sketch_dna_25mers_excluding_into(&rec.seq, scale, &rrna_mask, &mut dna_hashes);
                        for ssu in ssus {
                            if ssu.score > best_ssu_score {
                                best_ssu_score = ssu.score;
                                best_ssu_domain = ssu.domain;
                            }
                            sketch_ssu_15mers_into(&ssu.seq, &mut ssu_kmers);
                        }
                    }

                    finalize_sketch_u64(&mut dna_hashes);
                    finalize_sketch_u32(&mut ssu_kmers);
                    let spectrum = counter.finalize();
                    let ranks = parse_taxonomy(&entry.taxonomy);

                    let rg = RefGenome {
                        genome_id: entry.genome_id.clone(),
                        ranks,
                        total_bp: counter.valid_bp(),
                        n_contigs,
                        spectrum,
                        dna_sketch_len: dna_hashes.len() as u32,
                        ssu_kmer_len: ssu_kmers.len() as u32,
                        ssu_domain: best_ssu_domain,
                    };
                    local.push((i, rg, dna_hashes, ssu_kmers));
                }
                Ok(local)
            }));
        }

        let mut all = Vec::with_capacity(n);
        for h in handles {
            let chunk = h.join().expect("build worker panicked")?;
            all.extend(chunk);
        }
        Ok(all)
    });

    let mut all = results?;
    all.sort_by_key(|(idx, _, _, _)| *idx);

    let mut refs = Vec::with_capacity(n);
    let mut per_ref_dna = Vec::with_capacity(n);
    let mut per_ref_ssu = Vec::with_capacity(n);
    for (_, rg, dna, ssu) in all {
        refs.push(rg);
        per_ref_dna.push(dna);
        per_ref_ssu.push(ssu);
    }

    let centroids = build_hierarchical_centroids(&refs);
    let dna_index = InvertedIndexU64::build(&per_ref_dna);
    let ssu_index = InvertedIndexU32::build(&per_ref_ssu);

    Ok(QuickCladeDb {
        scale: if scale == 0 { DEFAULT_SCALE } else { scale },
        dna_k: DNA_SKETCH_K as u8,
        ssu_k: SSU_SKETCH_K as u8,
        refs,
        centroids,
        dna_index,
        ssu_index,
    })
}

/// Build balanced clade centroids at every rank (`s, g, f, o, c, p, d`), weighting
/// child taxa equally so multi-strain species do not skew higher-rank centroids.
pub fn build_hierarchical_centroids(refs: &[RefGenome]) -> Vec<CladeCentroid> {
    let mut centroids_by_rank: [BTreeMap<String, CladeCentroid>; N_RANKS] =
        std::array::from_fn(|_| BTreeMap::new());

    // Collect reference indices belonging to each lineage at each rank.
    let mut members_by_rank: [BTreeMap<String, Vec<usize>>; N_RANKS] =
        std::array::from_fn(|_| BTreeMap::new());
    for (idx, rg) in refs.iter().enumerate() {
        for r in 0..N_RANKS {
            if rank_is_named(&rg.ranks[r]) {
                let lin = lineage_prefix(&rg.ranks, r);
                members_by_rank[r].entry(lin).or_default().push(idx);
            }
        }
    }

    // Bottom-up centroid construction: species from genomes, higher ranks from child centroids.
    for r in (0..N_RANKS).rev() {
        for (lin, member_idxs) in &members_by_rank[r] {
            let mut acc = CladeSpectrum::zero();
            let mut weight_sum = 0.0f32;

            if r == N_RANKS - 1 {
                for &idx in member_idxs {
                    acc.add_weighted(&refs[idx].spectrum, 1.0);
                    weight_sum += 1.0;
                }
            } else {
                // Average distinct child-rank centroids where present, else fall back to genomes.
                let prefix_with_sep = format!("{lin};");
                let mut child_count = 0usize;
                for (child_lin, child_cent) in &centroids_by_rank[r + 1] {
                    if child_lin.starts_with(&prefix_with_sep) {
                        acc.add_weighted(&child_cent.spectrum, 1.0);
                        weight_sum += 1.0;
                        child_count += 1;
                    }
                }
                if child_count == 0 {
                    for &idx in member_idxs {
                        acc.add_weighted(&refs[idx].spectrum, 1.0);
                        weight_sum += 1.0;
                    }
                }
            }
            acc.scale_inv(weight_sum);

            // Compute mean intra-clade distance of member genomes to this centroid.
            let mut rad_sum = 0.0f32;
            for &idx in member_idxs {
                rad_sum += comp_distance(&refs[idx].spectrum, &acc, refs[idx].total_bp.max(100_000))
                    .total;
            }
            let intra_radius = if member_idxs.is_empty() {
                0.0
            } else {
                rad_sum / (member_idxs.len() as f32)
            };

            let taxon = lin.rsplit(';').next().unwrap_or(lin).to_string();
            centroids_by_rank[r].insert(
                lin.clone(),
                CladeCentroid {
                    rank: r as u8,
                    lineage: lin.clone(),
                    taxon,
                    member_count: member_idxs.len() as u32,
                    intra_radius,
                    spectrum: acc,
                },
            );
        }
    }

    let mut out = Vec::new();
    for map in centroids_by_rank {
        out.extend(map.into_values());
    }
    out
}

impl QuickCladeDb {
    /// Save database to compact binary `.qcdb` file.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);

        w.write_all(QCDB_MAGIC)?;
        write_u32(&mut w, QCDB_VERSION)?;
        write_u32(&mut w, self.scale)?;
        write_u8(&mut w, self.dna_k)?;
        write_u8(&mut w, self.ssu_k)?;
        write_u16(&mut w, 0)?; // reserved
        write_u32(&mut w, self.refs.len() as u32)?;
        write_u32(&mut w, self.centroids.len() as u32)?;

        for rg in &self.refs {
            write_str(&mut w, &rg.genome_id)?;
            for rank in &rg.ranks {
                write_str(&mut w, rank)?;
            }
            write_u64(&mut w, rg.total_bp)?;
            write_u32(&mut w, rg.n_contigs)?;
            write_u32(&mut w, rg.dna_sketch_len)?;
            write_u32(&mut w, rg.ssu_kmer_len)?;
            write_u8(&mut w, rg.ssu_domain as u8)?;
            write_spectrum(&mut w, &rg.spectrum)?;
        }

        for c in &self.centroids {
            write_u8(&mut w, c.rank)?;
            write_str(&mut w, &c.lineage)?;
            write_str(&mut w, &c.taxon)?;
            write_u32(&mut w, c.member_count)?;
            write_f32(&mut w, c.intra_radius)?;
            write_spectrum(&mut w, &c.spectrum)?;
        }

        // 25-mer inverted index.
        write_u32(&mut w, self.dna_index.keys.len() as u32)?;
        write_u32(&mut w, self.dna_index.postings.len() as u32)?;
        for &k in &self.dna_index.keys {
            write_u64(&mut w, k)?;
        }
        for &o in &self.dna_index.offsets {
            write_u32(&mut w, o)?;
        }
        for &p in &self.dna_index.postings {
            write_u32(&mut w, p)?;
        }

        // SSU 15-mer inverted index.
        write_u32(&mut w, self.ssu_index.keys.len() as u32)?;
        write_u32(&mut w, self.ssu_index.postings.len() as u32)?;
        for &k in &self.ssu_index.keys {
            write_u32(&mut w, k)?;
        }
        for &o in &self.ssu_index.offsets {
            write_u32(&mut w, o)?;
        }
        for &p in &self.ssu_index.postings {
            write_u32(&mut w, p)?;
        }

        w.flush()
    }

    /// Load database from a binary `.qcdb` file.
    pub fn load<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let f = File::open(path)?;
        let mut r = BufReader::with_capacity(256 * 1024, f);

        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != QCDB_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .qcdb magic header",
            ));
        }
        let version = read_u32(&mut r)?;
        if version != QCDB_VERSION {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported .qcdb version {version}"),
            ));
        }
        let scale = read_u32(&mut r)?;
        let dna_k = read_u8(&mut r)?;
        let ssu_k = read_u8(&mut r)?;
        let _reserved = read_u16(&mut r)?;
        let n_refs = read_u32(&mut r)? as usize;
        let n_centroids = read_u32(&mut r)? as usize;

        let mut refs = Vec::with_capacity(n_refs);
        for _ in 0..n_refs {
            let genome_id = read_str(&mut r)?;
            let mut ranks: [String; N_RANKS] = std::array::from_fn(|_| String::new());
            for slot in &mut ranks {
                *slot = read_str(&mut r)?;
            }
            let total_bp = read_u64(&mut r)?;
            let n_contigs = read_u32(&mut r)?;
            let dna_sketch_len = read_u32(&mut r)?;
            let ssu_kmer_len = read_u32(&mut r)?;
            let ssu_domain = SsuDomain::from_u8(read_u8(&mut r)?);
            let spectrum = read_spectrum(&mut r)?;
            refs.push(RefGenome {
                genome_id,
                ranks,
                total_bp,
                n_contigs,
                spectrum,
                dna_sketch_len,
                ssu_kmer_len,
                ssu_domain,
            });
        }

        let mut centroids = Vec::with_capacity(n_centroids);
        for _ in 0..n_centroids {
            let rank = read_u8(&mut r)?;
            let lineage = read_str(&mut r)?;
            let taxon = read_str(&mut r)?;
            let member_count = read_u32(&mut r)?;
            let intra_radius = read_f32(&mut r)?;
            let spectrum = read_spectrum(&mut r)?;
            centroids.push(CladeCentroid {
                rank,
                lineage,
                taxon,
                member_count,
                intra_radius,
                spectrum,
            });
        }

        let dna_n_keys = read_u32(&mut r)? as usize;
        let dna_n_postings = read_u32(&mut r)? as usize;
        let mut dna_keys = Vec::with_capacity(dna_n_keys);
        for _ in 0..dna_n_keys {
            dna_keys.push(read_u64(&mut r)?);
        }
        let mut dna_offsets = Vec::with_capacity(dna_n_keys + 1);
        for _ in 0..=dna_n_keys {
            dna_offsets.push(read_u32(&mut r)?);
        }
        let mut dna_postings = Vec::with_capacity(dna_n_postings);
        for _ in 0..dna_n_postings {
            dna_postings.push(read_u32(&mut r)?);
        }

        let ssu_n_keys = read_u32(&mut r)? as usize;
        let ssu_n_postings = read_u32(&mut r)? as usize;
        let mut ssu_keys = Vec::with_capacity(ssu_n_keys);
        for _ in 0..ssu_n_keys {
            ssu_keys.push(read_u32(&mut r)?);
        }
        let mut ssu_offsets = Vec::with_capacity(ssu_n_keys + 1);
        for _ in 0..=ssu_n_keys {
            ssu_offsets.push(read_u32(&mut r)?);
        }
        let mut ssu_postings = Vec::with_capacity(ssu_n_postings);
        for _ in 0..ssu_n_postings {
            ssu_postings.push(read_u32(&mut r)?);
        }

        Ok(Self {
            scale,
            dna_k,
            ssu_k,
            refs,
            centroids,
            dna_index: InvertedIndexU64 {
                keys: dna_keys,
                offsets: dna_offsets,
                postings: dna_postings,
            },
            ssu_index: InvertedIndexU32 {
                keys: ssu_keys,
                offsets: ssu_offsets,
                postings: ssu_postings,
            },
        })
    }

    /// Format a human-readable database summary for `quickclade-rs inspect`.
    pub fn inspect_summary(&self, db_path: &Path) -> String {
        let size_bytes = std::fs::metadata(db_path).map(|m| m.len()).unwrap_or(0);
        let mut domain_counts: BTreeMap<String, usize> = BTreeMap::new();
        let mut refs_with_ssu = 0usize;
        for rg in &self.refs {
            *domain_counts.entry(rg.ranks[0].clone()).or_default() += 1;
            if rg.ssu_kmer_len > 0 {
                refs_with_ssu += 1;
            }
        }
        let mut rank_counts = [0usize; N_RANKS];
        for c in &self.centroids {
            if (c.rank as usize) < N_RANKS {
                rank_counts[c.rank as usize] += 1;
            }
        }
        let domains_str: Vec<String> = domain_counts
            .iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect();
        let ranks_str: Vec<String> = RANK_LETTERS
            .iter()
            .enumerate()
            .map(|(i, l)| format!("{l}={}", rank_counts[i]))
            .collect();

        format!(
            "database: {}\n\
             size_bytes: {} ({:.2} MB)\n\
             version: {}  dna_k: {}  scale: {}  ssu_k: {}\n\
             references: {} ({})\n\
             refs_with_ssu: {}/{}\n\
             clade_centroids: {} ({})\n\
             dna25_index: {} unique keys, {} postings\n\
             ssu15_index: {} unique keys, {} postings",
            db_path.display(),
            size_bytes,
            size_bytes as f64 / (1024.0 * 1024.0),
            QCDB_VERSION,
            self.dna_k,
            self.scale,
            self.ssu_k,
            self.refs.len(),
            domains_str.join(", "),
            refs_with_ssu,
            self.refs.len(),
            self.centroids.len(),
            ranks_str.join(", "),
            self.dna_index.keys.len(),
            self.dna_index.postings.len(),
            self.ssu_index.keys.len(),
            self.ssu_index.postings.len(),
        )
    }
}

fn write_u8<W: Write>(w: &mut W, v: u8) -> io::Result<()> {
    w.write_all(&[v])
}
fn write_u16<W: Write>(w: &mut W, v: u16) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}
fn write_u32<W: Write>(w: &mut W, v: u32) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}
fn write_u64<W: Write>(w: &mut W, v: u64) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}
fn write_f32<W: Write>(w: &mut W, v: f32) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}
fn write_str<W: Write>(w: &mut W, s: &str) -> io::Result<()> {
    let b = s.as_bytes();
    write_u32(w, b.len() as u32)?;
    w.write_all(b)
}
fn write_spectrum<W: Write>(w: &mut W, s: &CladeSpectrum) -> io::Result<()> {
    write_f32(w, s.gc)?;
    for &v in &s.k2 {
        write_f32(w, v)?;
    }
    for &v in &s.k3 {
        write_f32(w, v)?;
    }
    for &v in &s.k4 {
        write_f32(w, v)?;
    }
    for &v in &s.k5 {
        write_f32(w, v)?;
    }
    Ok(())
}

fn read_u8<R: Read>(r: &mut R) -> io::Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}
fn read_u16<R: Read>(r: &mut R) -> io::Result<u16> {
    let mut b = [0u8; 2];
    r.read_exact(&mut b)?;
    Ok(u16::from_le_bytes(b))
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
fn read_f32<R: Read>(r: &mut R) -> io::Result<f32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(f32::from_le_bytes(b))
}
fn read_str<R: Read>(r: &mut R) -> io::Result<String> {
    let len = read_u32(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    String::from_utf8(buf).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}
fn read_spectrum<R: Read>(r: &mut R) -> io::Result<CladeSpectrum> {
    let gc = read_f32(r)?;
    let mut k2 = [0.0f32; K2_DIM];
    for v in &mut k2 {
        *v = read_f32(r)?;
    }
    let mut k3 = [0.0f32; K3_DIM];
    for v in &mut k3 {
        *v = read_f32(r)?;
    }
    let mut k4 = [0.0f32; K4_DIM];
    for v in &mut k4 {
        *v = read_f32(r)?;
    }
    let mut k5 = [0.0f32; K5_DIM];
    for v in &mut k5 {
        *v = read_f32(r)?;
    }
    Ok(CladeSpectrum { gc, k2, k3, k4, k5 })
}
