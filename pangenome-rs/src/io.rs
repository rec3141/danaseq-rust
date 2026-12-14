//! Input discovery and parsing for GFF3 (with embedded `##FASTA` or paired `.faa`/`.ffn`),
//! `.faa` proteomes, and raw `.fa`/`.fna`/`.fasta` genomes (via `orfcall-rs` or built-in ORF caller).

use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs;
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::zlib::open_maybe_gz;

/// ORF calling strategy for raw nucleotide genome inputs (`.fa`/`.fna`/`.fasta`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrfCallerMode {
    Auto,
    OrfcallRs,
    Builtin,
}

impl OrfCallerMode {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "auto" => Ok(Self::Auto),
            "orfcall-rs" | "orfcall" => Ok(Self::OrfcallRs),
            "builtin" | "internal" => Ok(Self::Builtin),
            _ => Err(format!(
                "unknown --orfcaller '{}'; expected auto|orfcall-rs|builtin",
                s
            )),
        }
    }
}

/// Single protein-coding gene with genomic coordinates and contig synteny position.
#[derive(Clone, Debug)]
pub struct Gene {
    pub global_id: usize,
    pub genome_id: usize,
    pub contig_id: String,
    pub contig_gene_idx: usize,
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    pub locus_tag: String,
    pub gene_name: String,
    pub product: String,
    pub aa: Vec<u8>,
}

/// Loaded microbial genome and its ordered CDS genes.
#[derive(Clone, Debug)]
pub struct Genome {
    pub id: usize,
    pub name: String,
    pub source_path: PathBuf,
    pub genes: Vec<Gene>,
    /// Contig name -> ordered list of `global_id` along the contig.
    pub contigs: Vec<(String, Vec<usize>)>,
}

/// Discovered file group for one genome stem.
#[derive(Clone, Debug, Default)]
struct GenomeFiles {
    gff: Option<PathBuf>,
    faa: Option<PathBuf>,
    ffn: Option<PathBuf>,
    fna: Option<PathBuf>,
}

/// Strips optional `.gz` suffix and returns `(base_without_gz, is_gz)`.
fn strip_gz(name: &str) -> (&str, bool) {
    if let Some(s) = name.strip_suffix(".gz") {
        (s, true)
    } else {
        (name, false)
    }
}

/// Classifies a filename into `(stem, kind)` where kind is one of `"gff"`, `"faa"`, `"ffn"`, `"fna"`.
fn classify_file(path: &Path) -> Option<(String, &'static str)> {
    let fname = path.file_name()?.to_str()?;
    let (base, _) = strip_gz(fname);
    let lower = base.to_ascii_lowercase();
    for &(ext, kind) in &[
        (".gff3", "gff"),
        (".gff", "gff"),
        (".faa", "faa"),
        (".ffn", "ffn"),
        (".fasta", "fna"),
        (".fna", "fna"),
        (".fa", "fna"),
    ] {
        if lower.ends_with(ext) {
            let stem = &base[..base.len() - ext.len()];
            if !stem.is_empty() {
                return Some((stem.to_string(), kind));
            }
        }
    }
    None
}

/// Discovers and loads all genomes from an input directory or list of files.
/// Genomes are sorted deterministically by genome name.
pub fn load_genomes(
    inputs: &[PathBuf],
    orfcaller: OrfCallerMode,
    threads: usize,
    min_aa_len: usize,
) -> io::Result<Vec<Genome>> {
    let mut files: Vec<PathBuf> = Vec::new();
    for inp in inputs {
        if inp.is_dir() {
            for entry in fs::read_dir(inp)? {
                let entry = entry?;
                let p = entry.path();
                if p.is_file() {
                    files.push(p);
                }
            }
        } else if inp.is_file() {
            files.push(inp.clone());
        } else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("input path does not exist: {}", inp.display()),
            ));
        }
    }
    files.sort();

    let mut grouped: BTreeMap<String, GenomeFiles> = BTreeMap::new();
    for p in files {
        if let Some((stem, kind)) = classify_file(&p) {
            let entry = grouped.entry(stem).or_default();
            match kind {
                "gff" => {
                    if entry.gff.is_none() {
                        entry.gff = Some(p);
                    }
                }
                "faa" => {
                    if entry.faa.is_none() {
                        entry.faa = Some(p);
                    }
                }
                "ffn" => {
                    if entry.ffn.is_none() {
                        entry.ffn = Some(p);
                    }
                }
                "fna" => {
                    if entry.fna.is_none() {
                        entry.fna = Some(p);
                    }
                }
                _ => {}
            }
        }
    }

    if grouped.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no supported genome files (.gff3/.gff/.faa/.fa/.fna/.fasta[.gz]) found",
        ));
    }

    let orfcall_bin = match orfcaller {
        OrfCallerMode::Builtin => None,
        OrfCallerMode::Auto | OrfCallerMode::OrfcallRs => find_orfcall_rs(),
    };
    if orfcaller == OrfCallerMode::OrfcallRs && orfcall_bin.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            "orfcall-rs binary not found in sibling bin/ or PATH",
        ));
    }

    let mut genomes = Vec::with_capacity(grouped.len());
    let mut next_global_id = 0usize;

    for (genome_id, (name, gf)) in grouped.into_iter().enumerate() {
        let (source_path, mut genes) = if let Some(gff_path) = gf.gff.as_ref() {
            let g = load_from_gff3(
                gff_path,
                gf.faa.as_deref(),
                gf.ffn.as_deref(),
                gf.fna.as_deref(),
                genome_id,
                &name,
            )?;
            (gff_path.clone(), g)
        } else if let Some(faa_path) = gf.faa.as_ref() {
            let g = load_from_faa(faa_path, genome_id, &name)?;
            (faa_path.clone(), g)
        } else if let Some(fna_path) = gf.fna.as_ref() {
            let g = load_from_genome_fasta(
                fna_path,
                genome_id,
                &name,
                orfcall_bin.as_deref(),
                threads,
            )?;
            (fna_path.clone(), g)
        } else {
            continue;
        };

        // Filter out empty or ultra-short peptides.
        genes.retain(|g| g.aa.len() >= min_aa_len);

        // Assign deterministic contig order and global IDs.
        let contigs = finalize_genome_genes(&mut genes, genome_id, &mut next_global_id);
        genomes.push(Genome {
            id: genome_id,
            name,
            source_path,
            genes,
            contigs,
        });
    }

    if genomes.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "loaded 0 genomes with valid coding sequences",
        ));
    }
    Ok(genomes)
}

/// Orders genes by `(contig_id, start, end, locus_tag)` and fills `contig_gene_idx` and `global_id`.
fn finalize_genome_genes(
    genes: &mut Vec<Gene>,
    genome_id: usize,
    next_global_id: &mut usize,
) -> Vec<(String, Vec<usize>)> {
    // Group by contig while preserving contig sort order.
    let mut contig_map: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, g) in genes.iter().enumerate() {
        contig_map.entry(g.contig_id.clone()).or_default().push(i);
    }

    let mut ordered = Vec::with_capacity(genes.len());
    let mut contigs = Vec::with_capacity(contig_map.len());

    // Take ownership temporarily via Option vec to avoid clones.
    let mut slots: Vec<Option<Gene>> = genes.drain(..).map(Some).collect();
    for (contig_id, mut idxs) in contig_map {
        idxs.sort_by(|&a, &b| {
            let ga = slots[a].as_ref().unwrap();
            let gb = slots[b].as_ref().unwrap();
            ga.start
                .cmp(&gb.start)
                .then_with(|| ga.end.cmp(&gb.end))
                .then_with(|| ga.locus_tag.cmp(&gb.locus_tag))
        });
        let mut gid_list = Vec::with_capacity(idxs.len());
        for (pos, idx) in idxs.into_iter().enumerate() {
            let mut g = slots[idx].take().unwrap();
            g.genome_id = genome_id;
            g.contig_gene_idx = pos;
            g.global_id = *next_global_id;
            *next_global_id += 1;
            gid_list.push(g.global_id);
            ordered.push(g);
        }
        contigs.push((contig_id, gid_list));
    }
    *genes = ordered;
    contigs
}

/// Locates `orfcall-rs` in the executable directory, `DANASEQ_BIN_DIR`, or `PATH`.
fn find_orfcall_rs() -> Option<PathBuf> {
    if let Ok(exe) = env::current_exe() {
        if let Some(dir) = exe.parent() {
            let cand = dir.join("orfcall-rs");
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    if let Ok(bin_dir) = env::var("DANASEQ_BIN_DIR") {
        if !bin_dir.is_empty() {
            let cand = PathBuf::from(bin_dir).join("orfcall-rs");
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    if let Ok(path_var) = env::var("PATH") {
        for dir in env::split_paths(&path_var) {
            let cand = dir.join("orfcall-rs");
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    None
}

/// Parses a FASTA file (plain or `.gz`) into `(header, uppercase_seq_bytes)` pairs.
pub fn parse_fasta_file(path: &Path) -> io::Result<Vec<(String, Vec<u8>)>> {
    let reader = open_maybe_gz(path)?;
    parse_fasta_reader(reader)
}

/// Parses FASTA records from any buffered reader.
pub fn parse_fasta_reader<R: BufRead>(mut reader: R) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut records = Vec::new();
    let mut cur_hdr: Option<String> = None;
    let mut cur_seq = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(hdr) = cur_hdr.take() {
                records.push((hdr, std::mem::take(&mut cur_seq)));
            }
            cur_hdr = Some(rest.trim().to_string());
        } else if cur_hdr.is_some() {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(hdr) = cur_hdr {
        records.push((hdr, cur_seq));
    }
    Ok(records)
}

/// Cleans an amino-acid sequence: uppercases, strips trailing `*`, replaces internal `*` with `X`.
fn clean_aa(seq: &[u8]) -> Vec<u8> {
    let mut s = seq;
    while let Some(&last) = s.last() {
        if last == b'*' || last.is_ascii_whitespace() {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s.iter()
        .filter(|&&b| !b.is_ascii_whitespace())
        .map(|&b| {
            let u = b.to_ascii_uppercase();
            if u == b'*' { b'X' } else { u }
        })
        .collect()
}

/// Parses a `.faa` proteome file into `Gene` records.
/// Recognizes Prodigal/`orfcall-rs` headers (`contig_idx # start # end # strand # ...`)
/// as well as Bakta/Prokka and generic FASTA headers.
fn load_from_faa(path: &Path, genome_id: usize, genome_name: &str) -> io::Result<Vec<Gene>> {
    let records = parse_fasta_file(path)?;
    let mut genes = Vec::with_capacity(records.len());

    for (idx, (hdr, raw_seq)) in records.into_iter().enumerate() {
        let aa = clean_aa(&raw_seq);
        if aa.is_empty() {
            continue;
        }
        let (contig_id, start, end, strand, locus_tag, gene_name, product) =
            parse_faa_header(&hdr, genome_name, idx);
        genes.push(Gene {
            global_id: 0,
            genome_id,
            contig_id,
            contig_gene_idx: idx,
            start,
            end,
            strand,
            locus_tag,
            gene_name,
            product,
            aa,
        });
    }
    Ok(genes)
}

/// Extracts locus tag, coordinates, strand, contig, gene name, and product from a FASTA header.
fn parse_faa_header(
    hdr: &str,
    genome_name: &str,
    seq_idx: usize,
) -> (String, usize, usize, i8, String, String, String) {
    // Check Prodigal / orfcall-rs format: `contig_N # start # end # strand # attrs`
    let hash_parts: Vec<&str> = hdr.split(" # ").collect();
    if hash_parts.len() >= 4 {
        if let (Ok(start), Ok(end), Ok(strand_i)) = (
            hash_parts[1].trim().parse::<usize>(),
            hash_parts[2].trim().parse::<usize>(),
            hash_parts[3].trim().parse::<i8>(),
        ) {
            let full_id = hash_parts[0].trim();
            let contig_id = match full_id.rfind('_') {
                Some(pos) if pos > 0 && full_id[pos + 1..].chars().all(|c| c.is_ascii_digit()) => {
                    full_id[..pos].to_string()
                }
                _ => full_id.to_string(),
            };
            let locus_tag = format!("{}__{}", genome_name, full_id);
            let strand = if strand_i < 0 { -1 } else { 1 };
            return (
                contig_id,
                start,
                end,
                strand,
                locus_tag,
                String::new(),
                "hypothetical protein".to_string(),
            );
        }
    }

    // Generic / Bakta / Prokka header: `>locus_tag [optional description / key=val]`
    let mut parts = hdr.splitn(2, |c: char| c.is_ascii_whitespace());
    let id_token = parts.next().unwrap_or("").trim();
    let desc = parts.next().unwrap_or("").trim();

    let locus_tag = if id_token.is_empty() {
        format!("{}_{:05}", genome_name, seq_idx + 1)
    } else {
        id_token.to_string()
    };

    // Parse optional `contig=X` / `gene=Y` / `product=Z` metadata if embedded in header.
    let mut contig_id = "contig_1".to_string();
    let mut gene_name = String::new();
    let mut product = if desc.is_empty() {
        "hypothetical protein".to_string()
    } else {
        desc.to_string()
    };
    let mut start = (seq_idx + 1) * 1000;
    let mut end = start + 900;
    let mut strand: i8 = 1;

    for tok in desc.split_whitespace() {
        if let Some((k, v)) = tok.split_once('=') {
            match k {
                "contig" | "seqid" => contig_id = v.to_string(),
                "gene" | "Name" => gene_name = v.to_string(),
                "start" => {
                    if let Ok(s) = v.parse::<usize>() {
                        start = s;
                    }
                }
                "end" => {
                    if let Ok(e) = v.parse::<usize>() {
                        end = e;
                    }
                }
                "strand" => {
                    strand = if v == "-" || v == "-1" { -1 } else { 1 };
                }
                _ => {}
            }
        }
    }
    if desc.contains("contig=") {
        // Keep product clean when header only carries key=value annotations.
        if let Some(p) = desc.split_whitespace().find_map(|t| t.strip_prefix("product=")) {
            product = p.replace('_', " ");
        } else {
            product = "hypothetical protein".to_string();
        }
    }

    (contig_id, start, end, strand, locus_tag, gene_name, product)
}

/// Parses a GFF3 file (Bakta/Prokka/orfcall-rs), resolving protein sequences from:
/// 1) paired `.faa` (if present),
/// 2) embedded `##FASTA` nucleotide contigs (translated with genetic code 11),
/// 3) paired `.ffn` gene nucleotides or `.fa`/`.fna` contigs.
fn load_from_gff3(
    gff_path: &Path,
    paired_faa: Option<&Path>,
    paired_ffn: Option<&Path>,
    paired_fna: Option<&Path>,
    genome_id: usize,
    genome_name: &str,
) -> io::Result<Vec<Gene>> {
    struct CdsRow {
        contig: String,
        start: usize,
        end: usize,
        strand: i8,
        id: String,
        locus_tag: String,
        gene_name: String,
        product: String,
    }

    let mut reader = open_maybe_gz(gff_path)?;
    let mut cds_rows: Vec<CdsRow> = Vec::new();
    let mut embedded_contigs: HashMap<String, Vec<u8>> = HashMap::new();
    let mut in_fasta = false;
    let mut cur_ctg: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if in_fasta {
            if let Some(rest) = trimmed.strip_prefix('>') {
                if let Some(c) = cur_ctg.take() {
                    embedded_contigs.insert(c, std::mem::take(&mut cur_seq));
                }
                let cid = rest.split_whitespace().next().unwrap_or("").to_string();
                cur_ctg = Some(cid);
            } else if cur_ctg.is_some() {
                for &b in trimmed.as_bytes() {
                    if !b.is_ascii_whitespace() {
                        cur_seq.push(b.to_ascii_uppercase());
                    }
                }
            }
            continue;
        }
        if trimmed == "##FASTA" || trimmed.starts_with("##FASTA ") {
            in_fasta = true;
            continue;
        }
        if trimmed.starts_with('#') {
            continue;
        }

        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 || cols[2] != "CDS" {
            continue;
        }
        let start = match cols[3].parse::<usize>() {
            Ok(v) if v >= 1 => v,
            _ => continue,
        };
        let end = match cols[4].parse::<usize>() {
            Ok(v) if v >= start => v,
            _ => continue,
        };
        let strand: i8 = if cols[6] == "-" { -1 } else { 1 };

        let mut id = String::new();
        let mut locus_tag = String::new();
        let mut gene_name = String::new();
        let mut product = String::new();

        for item in cols[8].split(';') {
            let item = item.trim();
            if let Some((k, v)) = item.split_once('=') {
                let val = url_decode_gff(v.trim());
                match k {
                    "ID" => id = val,
                    "locus_tag" => locus_tag = val,
                    "gene" => gene_name = val,
                    "Name" => {
                        if gene_name.is_empty() {
                            gene_name = val;
                        }
                    }
                    "product" => product = val,
                    _ => {}
                }
            }
        }
        if locus_tag.is_empty() {
            locus_tag = if !id.is_empty() {
                id.clone()
            } else {
                format!("{}_CDS_{:05}", genome_name, cds_rows.len() + 1)
            };
        }
        if product.is_empty() {
            product = "hypothetical protein".to_string();
        }
        cds_rows.push(CdsRow {
            contig: cols[0].to_string(),
            start,
            end,
            strand,
            id,
            locus_tag,
            gene_name,
            product,
        });
    }
    if let Some(c) = cur_ctg {
        embedded_contigs.insert(c, cur_seq);
    }

    // Load paired `.faa` lookup if available.
    let mut faa_map: HashMap<String, Vec<u8>> = HashMap::new();
    let mut faa_order: Vec<Vec<u8>> = Vec::new();
    if let Some(p) = paired_faa {
        for (hdr, seq) in parse_fasta_file(p)? {
            let aa = clean_aa(&seq);
            let tok = hdr.split_whitespace().next().unwrap_or("").to_string();
            if !tok.is_empty() {
                faa_map.insert(tok, aa.clone());
            }
            faa_order.push(aa);
        }
    }

    // Load paired `.ffn` lookup if available.
    let mut ffn_map: HashMap<String, Vec<u8>> = HashMap::new();
    if let Some(p) = paired_ffn {
        for (hdr, seq) in parse_fasta_file(p)? {
            let tok = hdr.split_whitespace().next().unwrap_or("").to_string();
            if !tok.is_empty() {
                ffn_map.insert(tok, seq);
            }
        }
    }

    // Load paired `.fa`/`.fna` contigs if embedded `##FASTA` was absent.
    if embedded_contigs.is_empty() && faa_map.is_empty() {
        if let Some(p) = paired_fna {
            for (hdr, seq) in parse_fasta_file(p)? {
                let cid = hdr.split_whitespace().next().unwrap_or("").to_string();
                if !cid.is_empty() {
                    embedded_contigs.insert(cid, seq);
                }
            }
        }
    }

    let mut genes = Vec::with_capacity(cds_rows.len());
    for (idx, row) in cds_rows.into_iter().enumerate() {
        let aa_opt = faa_map
            .get(&row.locus_tag)
            .or_else(|| faa_map.get(&row.id))
            .cloned()
            .or_else(|| {
                if !faa_order.is_empty() && faa_order.len() > idx {
                    // Positional fallback only when counts match closely.
                    None
                } else {
                    None
                }
            })
            .or_else(|| {
                ffn_map
                    .get(&row.locus_tag)
                    .or_else(|| ffn_map.get(&row.id))
                    .map(|nt| translate_code11(nt))
            })
            .or_else(|| {
                embedded_contigs.get(&row.contig).and_then(|ctg| {
                    if row.end <= ctg.len() && row.start >= 1 {
                        let slice = &ctg[row.start - 1..row.end];
                        let nt = if row.strand > 0 {
                            slice.to_vec()
                        } else {
                            revcomp_dna(slice)
                        };
                        Some(translate_code11(&nt))
                    } else {
                        None
                    }
                })
            });

        if let Some(aa) = aa_opt {
            let aa = clean_aa(&aa);
            if !aa.is_empty() {
                genes.push(Gene {
                    global_id: 0,
                    genome_id,
                    contig_id: row.contig,
                    contig_gene_idx: idx,
                    start: row.start,
                    end: row.end,
                    strand: row.strand,
                    locus_tag: row.locus_tag,
                    gene_name: row.gene_name,
                    product: row.product,
                    aa,
                });
            }
        }
    }
    Ok(genes)
}

/// Decodes percent-encoded characters commonly found in GFF3 attribute values.
fn url_decode_gff(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            if let (Some(hi), Some(lo)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2])) {
                out.push((hi << 4) | lo);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

#[inline]
fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

/// Calls ORFs on a raw genome FASTA using `orfcall-rs` when available, or the built-in prokaryotic ORF caller.
fn load_from_genome_fasta(
    fna_path: &Path,
    genome_id: usize,
    genome_name: &str,
    orfcall_bin: Option<&Path>,
    threads: usize,
) -> io::Result<Vec<Gene>> {
    if let Some(bin) = orfcall_bin {
        let pid = std::process::id();
        let tmp_path = env::temp_dir().join(format!(
            "pangenome_rs_orf_{}_{}_{}.faa",
            pid,
            genome_id,
            sanitize_filename(genome_name)
        ));
        let status = Command::new(bin)
            .arg("-i")
            .arg(fna_path)
            .arg("-a")
            .arg(&tmp_path)
            .arg("-t")
            .arg(threads.max(1).to_string())
            .arg("-q")
            .status();
        match status {
            Ok(st) if st.success() && tmp_path.is_file() => {
                let res = load_from_faa(&tmp_path, genome_id, genome_name);
                let _ = fs::remove_file(&tmp_path);
                return res;
            }
            _ => {
                let _ = fs::remove_file(&tmp_path);
            }
        }
    }

    // Built-in pure-Rust prokaryotic ORF caller (bacterial genetic code 11).
    let contigs = parse_fasta_file(fna_path)?;
    Ok(call_orfs_builtin(&contigs, genome_id, genome_name))
}

fn sanitize_filename(s: &str) -> String {
    s.chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '_' || c == '-' { c } else { '_' })
        .collect()
}

/// Built-in fast prokaryotic ORF caller (bacterial genetic code 11, RBS scoring, overlap resolution).
pub fn call_orfs_builtin(
    contigs: &[(String, Vec<u8>)],
    genome_id: usize,
    genome_name: &str,
) -> Vec<Gene> {
    const MIN_ORF_BP: usize = 90;
    const MAX_OVERLAP_BP: usize = 60;

    struct CandOrf {
        start: usize, // 1-based inclusive on forward strand
        end: usize,   // 1-based inclusive on forward strand
        strand: i8,
        score: f64,
        aa: Vec<u8>,
    }

    let mut all_genes = Vec::new();

    for (hdr, seq) in contigs {
        let contig_id = hdr.split_whitespace().next().unwrap_or("contig").to_string();
        let len = seq.len();
        if len < MIN_ORF_BP {
            continue;
        }

        let rc = revcomp_dna(seq);
        let mut cands: Vec<CandOrf> = Vec::new();

        for &(strand, strand_seq) in &[(1i8, seq.as_slice()), (-1i8, rc.as_slice())] {
            for frame in 0..3 {
                let mut pos = frame;
                let mut best_start: Option<(usize, f64)> = None;

                while pos + 3 <= len {
                    let codon = &strand_seq[pos..pos + 3];
                    if codon.contains(&b'N') {
                        best_start = None;
                        pos += 3;
                        continue;
                    }
                    if is_stop_codon(codon) {
                        if let Some((st, start_bonus)) = best_start.take() {
                            let end_ex = pos + 3;
                            let orf_bp = end_ex - st;
                            if orf_bp >= MIN_ORF_BP {
                                let aa = clean_aa(&translate_code11(&strand_seq[st..end_ex]));
                                if aa.len() >= 25 {
                                    let score = (orf_bp as f64) * 0.1 + start_bonus;
                                    let (g_start, g_end) = if strand > 0 {
                                        (st + 1, end_ex)
                                    } else {
                                        (len - end_ex + 1, len - st)
                                    };
                                    cands.push(CandOrf {
                                        start: g_start,
                                        end: g_end,
                                        strand,
                                        score,
                                        aa,
                                    });
                                }
                            }
                        }
                    } else if best_start.is_none() {
                        if let Some(sb) = start_codon_bonus(codon) {
                            let rbs = rbs_score(strand_seq, pos);
                            best_start = Some((pos, sb + rbs));
                        }
                    } else if let Some((cur_st, cur_bonus)) = best_start {
                        // Prefer a slightly downstream ATG with a strong Shine-Dalgarno RBS if very close.
                        if pos - cur_st <= 90 {
                            if let Some(sb) = start_codon_bonus(codon) {
                                let rbs = rbs_score(strand_seq, pos);
                                if sb + rbs > cur_bonus + 8.0 {
                                    best_start = Some((pos, sb + rbs));
                                }
                            }
                        }
                    }
                    pos += 3;
                }
            }
        }

        // Greedy overlap resolution by descending score.
        cands.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.start.cmp(&b.start))
        });

        let mut selected: Vec<CandOrf> = Vec::new();
        for c in cands {
            let overlaps = selected.iter().any(|s| {
                let ov_start = c.start.max(s.start);
                let ov_end = c.end.min(s.end);
                ov_end >= ov_start && (ov_end - ov_start + 1) > MAX_OVERLAP_BP
            });
            if !overlaps {
                selected.push(c);
            }
        }

        selected.sort_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));

        for (i, c) in selected.into_iter().enumerate() {
            all_genes.push(Gene {
                global_id: 0,
                genome_id,
                contig_id: contig_id.clone(),
                contig_gene_idx: i,
                start: c.start,
                end: c.end,
                strand: c.strand,
                locus_tag: format!("{}__{}_{}", genome_name, contig_id, i + 1),
                gene_name: String::new(),
                product: "hypothetical protein".to_string(),
                aa: c.aa,
            });
        }
    }
    all_genes
}

#[inline]
fn is_stop_codon(c: &[u8]) -> bool {
    matches!(c, b"TAA" | b"TAG" | b"TGA")
}

#[inline]
fn start_codon_bonus(c: &[u8]) -> Option<f64> {
    match c {
        b"ATG" => Some(6.0),
        b"GTG" => Some(3.0),
        b"TTG" => Some(1.5),
        _ => None,
    }
}

/// Checks 20 bp upstream of a start codon for bacterial Shine-Dalgarno RBS hexamers/tetramers.
fn rbs_score(seq: &[u8], start_pos: usize) -> f64 {
    if start_pos < 6 {
        return 0.0;
    }
    let win_start = start_pos.saturating_sub(20);
    let win_end = start_pos.saturating_sub(3);
    if win_end <= win_start {
        return 0.0;
    }
    let window = &seq[win_start..win_end];
    if contains_bytes(window, b"AGGAGG") {
        12.0
    } else if contains_bytes(window, b"AGGAG") || contains_bytes(window, b"GGAGG") {
        9.0
    } else if contains_bytes(window, b"GAGG") || contains_bytes(window, b"AGGA") {
        5.0
    } else if contains_bytes(window, b"GGAG") {
        4.0
    } else {
        0.0
    }
}

#[inline]
fn contains_bytes(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

/// Reverse-complements an uppercase ASCII DNA sequence.
pub fn revcomp_dna(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' | b'U' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}

/// Translates a coding nucleotide sequence using bacterial genetic code 11.
/// Start codons (`ATG`, `GTG`, `TTG`, `CTG`, `ATT`, `ATC`, `ATA`) at position 0 translate to `M`.
pub fn translate_code11(nt: &[u8]) -> Vec<u8> {
    let mut aa = Vec::with_capacity(nt.len() / 3);
    let mut i = 0;
    while i + 3 <= nt.len() {
        let codon = &nt[i..i + 3];
        let res = if i == 0 && matches!(codon, b"ATG" | b"GTG" | b"TTG" | b"CTG" | b"ATT" | b"ATC" | b"ATA") {
            b'M'
        } else {
            translate_codon11(codon)
        };
        if res == b'*' && i + 3 >= nt.len() {
            break;
        }
        aa.push(res);
        i += 3;
    }
    aa
}

#[inline]
fn translate_codon11(c: &[u8]) -> u8 {
    match c {
        b"TTT" | b"TTC" => b'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => b'L',
        b"ATT" | b"ATC" | b"ATA" => b'I',
        b"ATG" => b'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => b'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => b'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => b'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => b'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => b'A',
        b"TAT" | b"TAC" => b'Y',
        b"TAA" | b"TAG" | b"TGA" => b'*',
        b"CAT" | b"CAC" => b'H',
        b"CAA" | b"CAG" => b'Q',
        b"AAT" | b"AAC" => b'N',
        b"AAA" | b"AAG" => b'K',
        b"GAT" | b"GAC" => b'D',
        b"GAA" | b"GAG" => b'E',
        b"TGT" | b"TGC" => b'C',
        b"TGG" => b'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => b'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => b'G',
        _ => b'X',
    }
}
