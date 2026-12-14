//! `.tkdb` binary database serialization, loading, and multi-threaded builder.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::thread;

use crate::hashtable::{CompactHashTable, HllSketch, TableFull};
use crate::minimizer::{
    for_each_aa_minimizer_hash, for_each_dna6_protein_hash, for_each_dna_minimizer_hash, DbMode,
    MinimizerConfig, MinimizerScratch,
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

#[derive(Debug)]
pub struct BuildStats {
    pub num_files: usize,
    pub num_seqs: u64,
    pub total_residues: u64,
    pub taxonomy_nodes: usize,
    pub hll_estimate: u64,
    pub table_capacity: usize,
    pub occupied_slots: u64,
    pub load_factor: f64,
    pub max_psl: u32,
}

fn scan_file_hashes<F: FnMut(u64, u32)>(
    job: &ReferenceJob,
    cfg: &MinimizerConfig,
    translate_refs: bool,
    tax: &Taxonomy,
    seqid_map: &HashMap<String, u32>,
    scratch: &mut MinimizerScratch,
    mut emit: F,
) -> io::Result<(u64, u64)> {
    let mut reader = SeqReader::open(&job.path)?;
    let mut seqs: u64 = 0;
    let mut residues: u64 = 0;

    while let Some(rec) = reader.next_record()? {
        // Resolve dense node ID: kraken:taxid header > seqid2taxid > file-level lineage match.
        let dense_id = parse_kraken_header_taxid(&rec.header)
            .and_then(|ext| tax.dense_of(ext))
            .or_else(|| seqid_map.get(&rec.id).and_then(|&ext| tax.dense_of(ext)))
            .or(job.default_dense_id);

        let dense_id = match dense_id {
            Some(id) if id != 0 => id,
            _ => continue,
        };

        seqs += 1;
        residues += rec.seq.len() as u64;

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
    Ok((seqs, residues))
}

pub fn build_database(opts: &BuildOptions) -> io::Result<(Database, BuildStats)> {
    let mut stem_to_dense: HashMap<String, u32> = HashMap::new();
    let mut manifest_jobs: Vec<ReferenceJob> = Vec::new();

    let taxonomy = match &opts.taxonomy_source {
        TaxonomySource::LineageTsv(path) => {
            let (tax, entries) = Taxonomy::from_lineage_tsv(path)?;
            for e in entries {
                stem_to_dense.insert(e.genome_id.clone(), e.dense_id);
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
        let stem = genome_stem(&file_path);
        let default_dense = stem_to_dense
            .get(&stem)
            .copied()
            .or_else(|| {
                file_path
                    .file_name()
                    .and_then(|s| s.to_str())
                    .and_then(|n| stem_to_dense.get(n).copied())
            })
            .or_else(|| seqid_map.get(&stem).and_then(|&ext| taxonomy.dense_of(ext)));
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

    // Pass 1: Parallel HyperLogLog cardinality estimation for optimal single-allocation sizing.
    let hll_estimate = if let Some(cap) = opts.capacity_override {
        ((cap as f64) * opts.max_load) as u64
    } else {
        let chunk_size = (jobs.len() + threads - 1) / threads;
        let mut merged = HllSketch::new();
        let results: Vec<io::Result<HllSketch>> = thread::scope(|s| {
            let mut handles = Vec::new();
            for chunk in jobs.chunks(chunk_size) {
                let tax_ref = &taxonomy;
                let seqid_ref = &seqid_map;
                let cfg = opts.config;
                let translate_refs = opts.translate_refs;
                handles.push(s.spawn(move || -> io::Result<HllSketch> {
                    let mut hll = HllSketch::new();
                    let mut scratch = MinimizerScratch::new(window);
                    for job in chunk {
                        scan_file_hashes(
                            job,
                            &cfg,
                            translate_refs,
                            tax_ref,
                            seqid_ref,
                            &mut scratch,
                            |h, _| hll.add_hash(h),
                        )?;
                    }
                    Ok(hll)
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for r in results {
            merged.merge(&r?);
        }
        merged.estimate()
    };

    let target_load = opts.max_load.clamp(0.25, 0.78);
    let mut cap = if let Some(c) = opts.capacity_override {
        c.max(1024).next_power_of_two()
    } else {
        let needed = ((hll_estimate as f64) * 1.05 / target_load).ceil() as usize;
        needed.max(1024).next_power_of_two()
    };

    // Pass 2: Extract minimizer hashes in worker threads and insert with online LCA.
    let (table, total_seqs, total_residues) = loop {
        let mut table = CompactHashTable::with_capacity_pow2(cap);
        let mut total_seqs: u64 = 0;
        let mut total_residues: u64 = 0;

        let build_result: Result<io::Result<()>, TableFull> = thread::scope(|s| {
            let (tx, rx) = mpsc::sync_channel::<Vec<(u64, u32)>>(threads * 4);
            let chunk_size = (jobs.len() + threads - 1) / threads;
            let mut handles = Vec::new();

            for chunk in jobs.chunks(chunk_size) {
                let tx_w = tx.clone();
                let tax_ref = &taxonomy;
                let seqid_ref = &seqid_map;
                let cfg = opts.config;
                let translate_refs = opts.translate_refs;
                handles.push(s.spawn(move || -> io::Result<(u64, u64)> {
                    let mut scratch = MinimizerScratch::new(window);
                    let mut batch: Vec<(u64, u32)> = Vec::with_capacity(65536);
                    let mut seqs: u64 = 0;
                    let mut res: u64 = 0;
                    for job in chunk {
                        let (ns, nr) = scan_file_hashes(
                            job,
                            &cfg,
                            translate_refs,
                            tax_ref,
                            seqid_ref,
                            &mut scratch,
                            |h, dense_id| {
                                batch.push((h, dense_id));
                                if batch.len() >= 65536 {
                                    let send_buf =
                                        std::mem::replace(&mut batch, Vec::with_capacity(65536));
                                    let _ = tx_w.send(send_buf);
                                }
                            },
                        )?;
                        seqs += ns;
                        res += nr;
                    }
                    if !batch.is_empty() {
                        let _ = tx_w.send(batch);
                    }
                    Ok((seqs, res))
                }));
            }
            drop(tx);

            let mut overflowed = false;
            while let Ok(batch) = rx.recv() {
                if overflowed {
                    continue;
                }
                for (h, dense_id) in batch {
                    if table.insert_lca(h, dense_id, &taxonomy).is_err() {
                        overflowed = true;
                        break;
                    }
                }
            }

            let mut io_err: Option<io::Error> = None;
            for h in handles {
                match h.join().unwrap() {
                    Ok((ns, nr)) => {
                        total_seqs += ns;
                        total_residues += nr;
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
            Ok(Ok(())) => break (table, total_seqs, total_residues),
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
