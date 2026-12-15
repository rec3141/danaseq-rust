//! `.tkdb` binary database serialization, loading, and multi-threaded builder.

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Condvar, Mutex};
use std::thread;

use crate::hashtable::{CompactHashTable, HllSketch, TableFull};
use crate::minimizer::{
    codon_table, for_each_aa_minimizer_hash, for_each_dna6_protein_hash,
    for_each_dna_minimizer_hash, DbMode, MinimizerConfig, MinimizerScratch,
};
use crate::seqio::SeqReader;
use crate::taxonomy::Taxonomy;

const TKDB_MAGIC: &[u8; 8] = b"TKDB0001";
const IO_BUF: usize = 1024 * 1024;

pub struct Database {
    pub config: MinimizerConfig,
    pub taxonomy: Taxonomy,
    pub table: CompactHashTable,
}

impl Database {
    pub fn save(&self, path: &Path) -> io::Result<()> {
        let file = File::create(path)?;
        let mut w = BufWriter::with_capacity(IO_BUF, file);
        w.write_all(TKDB_MAGIC)?;
        w.write_all(&[
            self.config.mode as u8,
            self.config.k,
            self.config.l,
            self.config.spaces,
            self.config.gcode,
            0,
            0,
            0,
        ])?;
        w.write_all(&self.config.spaced_mask.to_le_bytes())?;
        w.write_all(&self.config.toggle_mask.to_le_bytes())?;
        self.taxonomy.write_binary(&mut w)?;
        self.table.write_binary(&mut w)?;
        w.flush()
    }

    pub fn load(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        let mut r = BufReader::with_capacity(IO_BUF, file);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != TKDB_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "not a valid .tkdb file (bad magic)",
            ));
        }
        let mut hdr = [0u8; 8];
        r.read_exact(&mut hdr)?;
        let mode = DbMode::from_u8(hdr[0]).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, format!("unknown db mode {}", hdr[0]))
        })?;
        let mut buf8 = [0u8; 8];
        r.read_exact(&mut buf8)?;
        let spaced_mask = u64::from_le_bytes(buf8);
        r.read_exact(&mut buf8)?;
        let toggle_mask = u64::from_le_bytes(buf8);

        let config = MinimizerConfig {
            mode,
            k: hdr[1],
            l: hdr[2],
            spaces: hdr[3],
            gcode: hdr[4],
            spaced_mask,
            toggle_mask,
        };
        if config.mode == DbMode::Protein && codon_table(config.gcode).is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported genetic code {} in .tkdb header", config.gcode),
            ));
        }
        let taxonomy = Taxonomy::read_binary(&mut r)?;
        let table = CompactHashTable::read_binary(&mut r)?;
        Ok(Self {
            config,
            taxonomy,
            table,
        })
    }
}

pub enum TaxonomySource {
    LineageTsv(PathBuf),
    NcbiDmp { nodes: PathBuf, names: PathBuf },
    Ktaxonomy(PathBuf),
}

pub struct BuildOptions {
    pub taxonomy_source: TaxonomySource,
    pub genomes: Vec<PathBuf>,
    pub seqid2taxid: Option<PathBuf>,
    pub config: MinimizerConfig,
    pub translate_refs: bool,
    pub allow_unmatched: bool,
    pub threads: usize,
    pub max_load: f64,
    pub capacity_override: Option<usize>,
    pub out_db: PathBuf,
}

#[derive(Clone)]
struct ReferenceJob {
    path: PathBuf,
    default_dense_id: Option<u32>,
}

/// Strip standard genome/protein FASTA extensions (including `.gz`) to obtain a genome stem.
pub fn genome_stem(path: &Path) -> String {
    let mut name = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    if let Some(s) = name.strip_suffix(".gz") {
        name = s.to_string();
    }
    for ext in [".fasta", ".fna", ".fa", ".faa", ".fastq", ".fq"] {
        if let Some(s) = name.strip_suffix(ext) {
            return s.to_string();
        }
    }
    name
}

/// Extract external taxid from Kraken2 FASTA header syntax `kraken:taxid|<id>`.
pub fn parse_kraken_header_taxid(header: &str) -> Option<u32> {
    let marker = "kraken:taxid|";
    let idx = header.find(marker)?;
    let rest = &header[idx + marker.len()..];
    let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits.parse::<u32>().ok()
}

fn collect_fasta_files(inputs: &[PathBuf]) -> io::Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    for p in inputs {
        if p.is_dir() {
            let mut entries: Vec<PathBuf> = fs::read_dir(p)?
                .filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|path| path.is_file())
                .collect();
            entries.sort();
            out.extend(entries);
        } else {
            out.push(p.clone());
        }
    }
    Ok(out)
}

fn load_seqid2taxid(path: &Path) -> io::Result<HashMap<String, u32>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut map = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let key = match parts.next() {
            Some(k) => k,
            None => continue,
        };
        let tid = match parts.next().and_then(|v| v.parse::<u32>().ok()) {
            Some(t) => t,
            None => continue,
        };
        map.insert(key.to_string(), tid);
    }
    Ok(map)
}

/// Extract an NCBI assembly accession prefix (`GCF_000005845.2` / `GCA_000005845.2`)
/// from a genome stem such as `GCF_000005845.2_ASM584v2_genomic`.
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

/// Generate candidate lineage/taxid lookup keys for a genome filename stem in priority order.
pub fn candidate_genome_keys(stem: &str) -> Vec<String> {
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

/// Heuristic nucleotide alphabet detector used to guard `--protein` builds without `--translate-refs`.
fn looks_like_nucleotide(seq: &[u8]) -> bool {
    let mut valid_letters = 0usize;
    let mut nt_letters = 0usize;
    for &b in seq {
        let up = b.to_ascii_uppercase();
        if up.is_ascii_alphabetic() && up != b'N' && up != b'X' {
            valid_letters += 1;
            if matches!(up, b'A' | b'C' | b'G' | b'T' | b'U') {
                nt_letters += 1;
            }
        }
    }
    valid_letters >= 60 && (nt_letters * 100 >= valid_letters * 95)
}

#[derive(Debug)]
pub struct BuildStats {
    pub num_files: usize,
    pub num_seqs: u64,
    pub skipped_seqs: u64,
    pub total_residues: u64,
    pub taxonomy_nodes: usize,
    pub hll_estimate: u64,
    pub table_capacity: usize,
    pub occupied_slots: u64,
    pub load_factor: f64,
    pub max_psl: u32,
}

#[derive(Clone, Debug, Default)]
struct FileScanCounts {
    indexed: u64,
    skipped: u64,
    residues: u64,
}

fn scan_file_hashes<F: FnMut(u64, u32)>(
    job: &ReferenceJob,
    cfg: &MinimizerConfig,
    translate_refs: bool,
    tax: &Taxonomy,
    seqid_map: &HashMap<String, u32>,
    scratch: &mut MinimizerScratch,
    mut emit: F,
) -> io::Result<FileScanCounts> {
    let mut reader = SeqReader::open(&job.path)?;
    let mut counts = FileScanCounts::default();

    while let Some(rec) = reader.next_record()? {
        // Resolve dense node ID: kraken:taxid header > seqid2taxid > file-level lineage match.
        let dense_id = parse_kraken_header_taxid(&rec.header)
            .and_then(|ext| tax.dense_of(ext))
            .or_else(|| seqid_map.get(&rec.id).and_then(|&ext| tax.dense_of(ext)))
            .or(job.default_dense_id);

        let dense_id = match dense_id {
            Some(id) if id != 0 => id,
            _ => {
                counts.skipped += 1;
                continue;
            }
        };

        if cfg.mode == DbMode::Protein && !translate_refs && looks_like_nucleotide(&rec.seq) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "reference sequence '{}' in {} appears to be nucleotide sequence, not amino acids; pass --translate-refs to translate DNA references in 6 frames",
                    rec.id,
                    job.path.display()
                ),
            ));
        }

        counts.indexed += 1;
        counts.residues += rec.seq.len() as u64;

        match cfg.mode {
            DbMode::Dna => {
                for_each_dna_minimizer_hash(&rec.seq, cfg, scratch, |h| emit(h, dense_id));
            }
            DbMode::Protein => {
                if translate_refs {
                    for_each_dna6_protein_hash(&rec.seq, cfg, scratch, |h| emit(h, dense_id));
                } else {
                    for_each_aa_minimizer_hash(&rec.seq, cfg, scratch, |h| emit(h, dense_id));
                }
            }
        }
    }
    Ok(counts)
}

fn check_unmatched_files(
    jobs: &[ReferenceJob],
    per_file: &[FileScanCounts],
    allow_unmatched: bool,
) -> io::Result<u64> {
    let mut total_skipped = 0u64;
    let mut total_indexed = 0u64;
    let mut unmatched_msgs: Vec<String> = Vec::new();
    for (job, fc) in jobs.iter().zip(per_file.iter()) {
        total_skipped += fc.skipped;
        total_indexed += fc.indexed;
        if fc.skipped > 0 {
            let total_in_file = fc.indexed + fc.skipped;
            let msg = format!(
                "{} ({}/{} sequences without resolvable taxon)",
                job.path.display(),
                fc.skipped,
                total_in_file
            );
            if allow_unmatched {
                eprintln!("[taxkmer-rs] warning: skipped unmatched reference sequences in {msg}");
            } else {
                unmatched_msgs.push(msg);
            }
        }
    }
    if !unmatched_msgs.is_empty() {
        let preview: String = unmatched_msgs.iter().take(5).cloned().collect::<Vec<_>>().join("; ");
        let suffix = if unmatched_msgs.len() > 5 {
            format!(" (and {} more files)", unmatched_msgs.len() - 5)
        } else {
            String::new()
        };
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "unmatched reference sequences ({total_skipped} skipped across {} file(s)): {preview}{suffix}. Provide matching genome IDs in --lineage-tsv, --seqid2taxid, or kraken:taxid| headers, or pass --allow-unmatched to warn and skip",
                unmatched_msgs.len()
            ),
        ));
    }
    if total_indexed == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no reference sequences with a resolvable taxon were indexed",
        ));
    }
    Ok(total_skipped)
}

enum TaxEntry {
    Unique { dense_id: u32, source: String },
    Conflict(Vec<String>),
}

fn insert_tax_entry(
    map: &mut HashMap<String, TaxEntry>,
    key: String,
    dense_id: u32,
    source: &str,
) {
    match map.get_mut(&key) {
        None => {
            map.insert(
                key,
                TaxEntry::Unique {
                    dense_id,
                    source: source.to_string(),
                },
            );
        }
        Some(TaxEntry::Unique {
            dense_id: prev_id,
            source: prev_src,
        }) => {
            if *prev_id != dense_id {
                let mut srcs = vec![prev_src.clone()];
                if !srcs.iter().any(|s| s == source) {
                    srcs.push(source.to_string());
                }
                map.insert(key, TaxEntry::Conflict(srcs));
            }
        }
        Some(TaxEntry::Conflict(srcs)) => {
            if srcs.len() < 4 && !srcs.iter().any(|s| s == source) {
                srcs.push(source.to_string());
            }
        }
    }
}

fn resolve_genome_taxon(
    file_path: &Path,
    exact_map: &HashMap<String, TaxEntry>,
    alias_map: &HashMap<String, TaxEntry>,
    seqid_map: &HashMap<String, u32>,
    taxonomy: &Taxonomy,
) -> io::Result<Option<u32>> {
    let file_name = file_path.file_name().and_then(|s| s.to_str());
    let stem = genome_stem(file_path);

    // Resolve literal filename and literal stem before derived aliases.
    if let Some(name) = file_name {
        if let Some(entry) = exact_map.get(name) {
            return match entry {
                TaxEntry::Unique { dense_id, .. } => Ok(Some(*dense_id)),
                TaxEntry::Conflict(srcs) => Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "conflicting exact taxonomy entries for genome '{}' ({}): {}",
                        file_path.display(),
                        name,
                        srcs.join(", ")
                    ),
                )),
            };
        }
    }
    if let Some(entry) = exact_map.get(&stem) {
        return match entry {
            TaxEntry::Unique { dense_id, .. } => Ok(Some(*dense_id)),
            TaxEntry::Conflict(srcs) => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "conflicting exact taxonomy entries for genome '{}' (stem '{}'): {}",
                    file_path.display(),
                    stem,
                    srcs.join(", ")
                ),
            )),
        };
    }

    // Fallback to derived aliases, rejecting any ambiguous or conflicting match.
    let keys = candidate_genome_keys(&stem);
    let mut matched: Option<(u32, String)> = None;
    for k in &keys {
        if let Some(entry) = alias_map.get(k) {
            match entry {
                TaxEntry::Conflict(srcs) => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "ambiguous alias '{}' for genome '{}' matches conflicting taxonomy entries: {}",
                            k,
                            file_path.display(),
                            srcs.join(", ")
                        ),
                    ));
                }
                TaxEntry::Unique { dense_id, source } => match &matched {
                    None => matched = Some((*dense_id, source.clone())),
                    Some((prev_id, prev_src)) if *prev_id != *dense_id => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "conflicting alias matches for genome '{}': '{}' vs '{}'",
                                file_path.display(),
                                prev_src,
                                source
                            ),
                        ));
                    }
                    Some(_) => {}
                },
            }
        }
    }
    if let Some((dense_id, _)) = matched {
        return Ok(Some(dense_id));
    }

    // Fallback to seqid2taxid (literal filename/stem before derived aliases).
    if let Some(name) = file_name {
        if let Some(dense) = seqid_map.get(name).and_then(|&ext| taxonomy.dense_of(ext)) {
            return Ok(Some(dense));
        }
    }
    if let Some(dense) = seqid_map.get(&stem).and_then(|&ext| taxonomy.dense_of(ext)) {
        return Ok(Some(dense));
    }
    let mut seqid_matched: Option<(u32, &str)> = None;
    for k in &keys {
        if let Some(dense) = seqid_map.get(k).and_then(|&ext| taxonomy.dense_of(ext)) {
            match seqid_matched {
                None => seqid_matched = Some((dense, k.as_str())),
                Some((prev_id, prev_k)) if prev_id != dense => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "conflicting seqid2taxid alias matches for genome '{}': '{}' vs '{}'",
                            file_path.display(),
                            prev_k,
                            k
                        ),
                    ));
                }
                Some(_) => {}
            }
        }
    }
    Ok(seqid_matched.map(|(id, _)| id))
}

pub fn build_database(opts: &BuildOptions) -> io::Result<(Database, BuildStats)> {
    let mut exact_to_dense: HashMap<String, TaxEntry> = HashMap::new();
    let mut alias_to_dense: HashMap<String, TaxEntry> = HashMap::new();
    let mut manifest_jobs: Vec<ReferenceJob> = Vec::new();

    let taxonomy = match &opts.taxonomy_source {
        TaxonomySource::LineageTsv(path) => {
            let (tax, entries) = Taxonomy::from_lineage_tsv(path)?;
            for e in entries {
                insert_tax_entry(
                    &mut exact_to_dense,
                    e.genome_id.clone(),
                    e.dense_id,
                    &e.genome_id,
                );
                for key in candidate_genome_keys(&e.genome_id) {
                    insert_tax_entry(&mut alias_to_dense, key, e.dense_id, &e.genome_id);
                }
                if let Some(fp) = e.fasta_path {
                    manifest_jobs.push(ReferenceJob {
                        path: PathBuf::from(fp),
                        default_dense_id: Some(e.dense_id),
                    });
                }
            }
            tax
        }
        TaxonomySource::NcbiDmp { nodes, names } => Taxonomy::from_ncbi_dmp(nodes, names)?,
        TaxonomySource::Ktaxonomy(path) => Taxonomy::from_ktaxonomy(path)?,
    };

    let seqid_map = match &opts.seqid2taxid {
        Some(p) => load_seqid2taxid(p)?,
        None => HashMap::new(),
    };

    let mut jobs: Vec<ReferenceJob> = manifest_jobs;
    for file_path in collect_fasta_files(&opts.genomes)? {
        let default_dense = resolve_genome_taxon(
            &file_path,
            &exact_to_dense,
            &alias_to_dense,
            &seqid_map,
            &taxonomy,
        )?;
        jobs.push(ReferenceJob {
            path: file_path,
            default_dense_id: default_dense,
        });
    }

    if jobs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no reference genome FASTA files supplied for build",
        ));
    }

    let threads = opts.threads.max(1).min(jobs.len());
    let window = (opts.config.k - opts.config.l + 1) as usize;

    // Pass 1: Parallel HyperLogLog cardinality estimation for single-allocation sizing.
    let mut validated_unmatched = false;
    let hll_estimate = if let Some(cap) = opts.capacity_override {
        ((cap as f64) * opts.max_load) as u64
    } else {
        let chunk_size = (jobs.len() + threads - 1) / threads;
        let mut merged = HllSketch::new();
        let results: Vec<io::Result<(HllSketch, Vec<(usize, FileScanCounts)>)>> =
            thread::scope(|s| {
                let mut handles = Vec::new();
                for (c_idx, chunk) in jobs.chunks(chunk_size).enumerate() {
                    let base = c_idx * chunk_size;
                    let tax_ref = &taxonomy;
                    let seqid_ref = &seqid_map;
                    let cfg = opts.config;
                    let translate_refs = opts.translate_refs;
                    handles.push(s.spawn(move || -> io::Result<(HllSketch, Vec<(usize, FileScanCounts)>)> {
                        let mut hll = HllSketch::new();
                        let mut scratch = MinimizerScratch::new(window);
                        let mut local_counts = Vec::with_capacity(chunk.len());
                        for (off, job) in chunk.iter().enumerate() {
                            let fc = scan_file_hashes(
                                job,
                                &cfg,
                                translate_refs,
                                tax_ref,
                                seqid_ref,
                                &mut scratch,
                                |h, _| hll.add_hash(h),
                            )?;
                            local_counts.push((base + off, fc));
                        }
                        Ok((hll, local_counts))
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
        let mut per_file = vec![FileScanCounts::default(); jobs.len()];
        for r in results {
            let (hll, counts) = r?;
            merged.merge(&hll);
            for (idx, fc) in counts {
                per_file[idx] = fc;
            }
        }
        check_unmatched_files(&jobs, &per_file, opts.allow_unmatched)?;
        validated_unmatched = true;
        merged.estimate()
    };

    let target_load = opts.max_load.clamp(0.25, 0.78);
    let mut cap = if let Some(c) = opts.capacity_override {
        c.max(1024).next_power_of_two()
    } else {
        let needed = ((hll_estimate as f64) * 1.05 / target_load).ceil() as usize;
        needed.max(1024).next_power_of_two()
    };

    // Pass 2: Extract minimizer hashes in worker threads and insert in deterministic
    // job/sequence order so `.tkdb` output is byte-identical across thread counts.
    enum JobMsg {
        Batch {
            job_idx: usize,
            seq: u64,
            pairs: Vec<(u64, u32)>,
        },
        Done {
            job_idx: usize,
            seq: u64,
        },
    }

    struct BuildFlowState {
        next_job: usize,
        cur_job: usize,
        in_flight: usize,
        abort: bool,
    }

    const BATCH_PAIRS: usize = 65536;
    const INITIAL_BATCH_CAP: usize = 1024;
    const CUR_JOB_RESERVE: usize = 4;
    let max_in_flight: usize = (threads * 4).max(8);
    let max_ahead_jobs: usize = (threads * 2).max(4);

    let (table, total_seqs, total_skipped, total_residues) = loop {
        let mut table = CompactHashTable::with_capacity_pow2(cap);
        let mut per_file_counts = vec![FileScanCounts::default(); jobs.len()];

        let abort = AtomicBool::new(false);
        let flow = (
            Mutex::new(BuildFlowState {
                next_job: 0,
                cur_job: 0,
                in_flight: 0,
                abort: false,
            }),
            Condvar::new(),
        );

        let build_result: Result<io::Result<()>, TableFull> = thread::scope(|s| {
            let (tx, rx) = mpsc::channel::<JobMsg>();
            let mut handles = Vec::new();

            for _ in 0..threads {
                let tx_w = tx.clone();
                let jobs_ref = &jobs;
                let tax_ref = &taxonomy;
                let seqid_ref = &seqid_map;
                let abort_ref = &abort;
                let flow_ref = &flow;
                let cfg = opts.config;
                let translate_refs = opts.translate_refs;
                handles.push(s.spawn(move || -> io::Result<Vec<(usize, FileScanCounts)>> {
                    let mut scratch = MinimizerScratch::new(window);
                    let mut local_counts = Vec::new();

                    let signal_abort = || {
                        abort_ref.store(true, Ordering::Relaxed);
                        let (lock, cv) = flow_ref;
                        lock.lock().unwrap().abort = true;
                        cv.notify_all();
                    };

                    let claim_job = || -> Option<usize> {
                        let (lock, cv) = flow_ref;
                        let mut st = lock.lock().unwrap();
                        loop {
                            if st.abort || st.next_job >= jobs_ref.len() {
                                return None;
                            }
                            let is_current = st.next_job == st.cur_job;
                            let under_budget = st.in_flight < max_in_flight
                                && st.next_job.saturating_sub(st.cur_job) < max_ahead_jobs;
                            if is_current || under_budget {
                                let j = st.next_job;
                                st.next_job += 1;
                                return Some(j);
                            }
                            st = cv.wait(st).unwrap();
                        }
                    };

                    let acquire_send_slot = |job_idx: usize| -> bool {
                        let (lock, cv) = flow_ref;
                        let mut st = lock.lock().unwrap();
                        loop {
                            if st.abort {
                                return false;
                            }
                            let allowed = if job_idx == st.cur_job {
                                st.in_flight < max_in_flight + CUR_JOB_RESERVE
                            } else {
                                st.in_flight < max_in_flight
                            };
                            if allowed {
                                st.in_flight += 1;
                                return true;
                            }
                            st = cv.wait(st).unwrap();
                        }
                    };

                    while let Some(job_idx) = claim_job() {
                        let mut batch: Vec<(u64, u32)> = Vec::with_capacity(INITIAL_BATCH_CAP);
                        let mut seq: u64 = 0;

                        let scan_res = scan_file_hashes(
                            &jobs_ref[job_idx],
                            &cfg,
                            translate_refs,
                            tax_ref,
                            seqid_ref,
                            &mut scratch,
                            |h, dense_id| {
                                if abort_ref.load(Ordering::Relaxed) {
                                    return;
                                }
                                batch.push((h, dense_id));
                                if batch.len() >= BATCH_PAIRS {
                                    if !acquire_send_slot(job_idx) {
                                        batch.clear();
                                        return;
                                    }
                                    let send_buf = std::mem::replace(
                                        &mut batch,
                                        Vec::with_capacity(INITIAL_BATCH_CAP),
                                    );
                                    if tx_w
                                        .send(JobMsg::Batch {
                                            job_idx,
                                            seq,
                                            pairs: send_buf,
                                        })
                                        .is_err()
                                    {
                                        signal_abort();
                                        return;
                                    }
                                    seq += 1;
                                }
                            },
                        );

                        let fc = match scan_res {
                            Ok(fc) => fc,
                            Err(e) => {
                                signal_abort();
                                return Err(e);
                            }
                        };

                        if !abort_ref.load(Ordering::Relaxed) {
                            if !batch.is_empty() {
                                if !acquire_send_slot(job_idx) {
                                    break;
                                }
                                if tx_w
                                    .send(JobMsg::Batch {
                                        job_idx,
                                        seq,
                                        pairs: batch,
                                    })
                                    .is_err()
                                {
                                    signal_abort();
                                    break;
                                }
                                seq += 1;
                            }
                            if !acquire_send_slot(job_idx) {
                                break;
                            }
                            if tx_w.send(JobMsg::Done { job_idx, seq }).is_err() {
                                signal_abort();
                                break;
                            }
                            local_counts.push((job_idx, fc));
                        }
                    }
                    Ok(local_counts)
                }));
            }
            drop(tx);

            let mut overflowed = false;
            let mut cur_job: usize = 0;
            let mut cur_seq: u64 = 0;
            let mut pending: BTreeMap<(usize, u64), Option<Vec<(u64, u32)>>> = BTreeMap::new();

            'recv_loop: while let Ok(msg) = rx.recv() {
                match msg {
                    JobMsg::Batch {
                        job_idx,
                        seq,
                        pairs,
                    } => {
                        pending.insert((job_idx, seq), Some(pairs));
                    }
                    JobMsg::Done { job_idx, seq } => {
                        pending.insert((job_idx, seq), None);
                    }
                }
                while let Some(entry) = pending.remove(&(cur_job, cur_seq)) {
                    match entry {
                        Some(batch) => {
                            for (h, dense_id) in batch {
                                if table.insert_lca(h, dense_id, &taxonomy).is_err() {
                                    overflowed = true;
                                    abort.store(true, Ordering::Relaxed);
                                    let (lock, cv) = &flow;
                                    lock.lock().unwrap().abort = true;
                                    cv.notify_all();
                                    break 'recv_loop;
                                }
                            }
                            cur_seq += 1;
                            let (lock, cv) = &flow;
                            let mut st = lock.lock().unwrap();
                            st.in_flight = st.in_flight.saturating_sub(1);
                            cv.notify_all();
                        }
                        None => {
                            cur_job += 1;
                            cur_seq = 0;
                            let (lock, cv) = &flow;
                            let mut st = lock.lock().unwrap();
                            st.in_flight = st.in_flight.saturating_sub(1);
                            st.cur_job = cur_job;
                            cv.notify_all();
                        }
                    }
                }
            }
            drop(rx);

            let mut io_err: Option<io::Error> = None;
            for h in handles {
                match h.join().unwrap() {
                    Ok(counts) => {
                        for (idx, fc) in counts {
                            per_file_counts[idx] = fc;
                        }
                    }
                    Err(e) => {
                        if io_err.is_none() {
                            io_err = Some(e);
                        }
                    }
                }
            }

            if let Some(e) = io_err {
                Ok(Err(e))
            } else if overflowed {
                Err(TableFull)
            } else {
                Ok(Ok(()))
            }
        });

        match build_result {
            Ok(Ok(())) => {
                let total_skipped = if !validated_unmatched {
                    check_unmatched_files(&jobs, &per_file_counts, opts.allow_unmatched)?
                } else {
                    per_file_counts.iter().map(|c| c.skipped).sum()
                };
                let total_seqs: u64 = per_file_counts.iter().map(|c| c.indexed).sum();
                let total_residues: u64 = per_file_counts.iter().map(|c| c.residues).sum();
                break (table, total_seqs, total_skipped, total_residues);
            }
            Ok(Err(e)) => return Err(e),
            Err(TableFull) => {
                cap *= 2;
                eprintln!("[taxkmer-rs] table load exceeded threshold; retrying with capacity {cap}");
            }
        }
    };

    let stats = BuildStats {
        num_files: jobs.len(),
        num_seqs: total_seqs,
        skipped_seqs: total_skipped,
        total_residues,
        taxonomy_nodes: taxonomy.num_nodes(),
        hll_estimate,
        table_capacity: table.capacity(),
        occupied_slots: table.occupied,
        load_factor: table.load_factor(),
        max_psl: table.max_psl,
    };

    let db = Database {
        config: opts.config,
        taxonomy,
        table,
    };
    db.save(&opts.out_db)?;
    Ok((db, stats))
}
