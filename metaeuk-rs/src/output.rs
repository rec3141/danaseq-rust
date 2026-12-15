//! Exact MetaEuk-compatible output writers:
//! - `metaeuk_proteins.fas`: `>target|contig|strand|bitscore|evalue|n_exons|start|end|exon_coords`
//! - `metaeuk_codon.fas`: spliced nucleotide CDS in 5' -> 3' orientation
//! - `metaeuk.gff`: GFF3 `gene` -> `mRNA` -> `exon` -> `CDS` hierarchy
//! - `metaeuk_headers.tsv`: 6-column MetaEuk headersMap TSV

use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Component, Path, PathBuf};

use crate::splice::PredictedGene;

/// Formats a floating-point E-value in compact MetaEuk scientific notation.
pub fn format_evalue(ev: f64) -> String {
    if ev <= 0.0 || ev < 1e-300 {
        "0".to_string()
    } else if ev >= 0.01 {
        format!("{:.4}", ev)
    } else {
        format!("{:.3e}", ev)
    }
}

/// Formats the exact MetaEuk FASTA header (without leading `>`):
/// `target|contig|strand|bitscore|evalue|n_exons|gene_start|gene_end|exon_coords`
///
/// Coordinates are 0-based inclusive. Exons are ordered 5' -> 3' (`start:end:len` on `+`,
/// `end:start:len` on `-`) with matching `[cds_start]:[cds_end]:[cds_len]` brackets.
pub fn format_metaeuk_header(gene: &PredictedGene) -> String {
    let gs = gene.gene_start();
    let ge = gene.gene_end();
    let mut out = format!(
        "{}|{}|{}|{}|{}|{}|{}|{}",
        gene.target_id,
        gene.contig_id,
        gene.strand,
        gene.bitscore,
        format_evalue(gene.evalue),
        gene.exons.len(),
        gs,
        ge
    );

    for ex in &gene.exons {
        let len = ex.end - ex.start + 1;
        if gene.strand == '+' {
            out.push_str(&format!(
                "|{}[{}]:{}[{}]:{}[{}]",
                ex.start, ex.start, ex.end, ex.end, len, len
            ));
        } else {
            out.push_str(&format!(
                "|{}[{}]:{}[{}]:{}[{}]",
                ex.end, ex.end, ex.start, ex.start, len, len
            ));
        }
    }
    out
}

/// Resolves the four MetaEuk output file paths from an output prefix or directory.
pub struct OutputPaths {
    pub proteins: PathBuf,
    pub codons: PathBuf,
    pub gff: PathBuf,
    pub headers: PathBuf,
}

impl OutputPaths {
    /// Resolves the four MetaEuk output paths without creating directories.
    pub fn resolve(out: &Path, is_dir: bool) -> Self {
        if is_dir || out.is_dir() || out.to_string_lossy().ends_with('/') {
            Self {
                proteins: out.join("metaeuk_proteins.fas"),
                codons: out.join("metaeuk_codon.fas"),
                gff: out.join("metaeuk.gff"),
                headers: out.join("metaeuk_headers.tsv"),
            }
        } else {
            let base = out.to_string_lossy();
            Self {
                proteins: PathBuf::from(format!("{}_proteins.fas", base)),
                codons: PathBuf::from(format!("{}_codon.fas", base)),
                gff: PathBuf::from(format!("{}.gff", base)),
                headers: PathBuf::from(format!("{}_headers.tsv", base)),
            }
        }
    }

    /// Returns all four resolved output file paths.
    pub fn as_paths(&self) -> [&Path; 4] {
        [
            self.proteins.as_path(),
            self.codons.as_path(),
            self.gff.as_path(),
            self.headers.as_path(),
        ]
    }

    pub fn from_prefix_or_dir(out: &Path, is_dir: bool) -> io::Result<Self> {
        let resolved = Self::resolve(out, is_dir);
        if is_dir || out.is_dir() || out.to_string_lossy().ends_with('/') {
            std::fs::create_dir_all(out)?;
        } else if let Some(parent) = out.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        Ok(resolved)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum PathId {
    #[cfg(unix)]
    Inode(u64, u64),
    Normalized(PathBuf),
}

fn is_dev_null(path: &Path) -> bool {
    if path == Path::new("/dev/null") {
        return true;
    }
    fs::canonicalize(path)
        .map(|p| p == Path::new("/dev/null"))
        .unwrap_or(false)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn canonicalize_with_suffix(start: &Path) -> Option<PathBuf> {
    let mut suffix: Vec<std::ffi::OsString> = Vec::new();
    let mut probe = start;
    loop {
        if let Ok(canon) = fs::canonicalize(probe) {
            let mut resolved = canon;
            for part in suffix.into_iter().rev() {
                resolved.push(part);
            }
            return Some(resolved);
        }
        match (probe.parent(), probe.file_name()) {
            (Some(parent), Some(name)) if parent != probe => {
                suffix.push(name.to_os_string());
                probe = parent;
            }
            _ => return None,
        }
    }
}

fn resolve_path_id(path: &Path) -> io::Result<PathId> {
    if let Ok(meta) = fs::metadata(path) {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            return Ok(PathId::Inode(meta.dev(), meta.ino()));
        }
        #[cfg(not(unix))]
        {
            let _ = meta;
            if let Ok(canon) = fs::canonicalize(path) {
                return Ok(PathId::Normalized(canon));
            }
        }
    }

    let mut cur = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()?.join(path)
    };

    for _ in 0..16 {
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                if let Ok(target) = fs::read_link(&cur) {
                    cur = if target.is_absolute() {
                        target
                    } else {
                        cur.parent().unwrap_or_else(|| Path::new("/")).join(target)
                    };
                    if let Ok(m) = fs::metadata(&cur) {
                        #[cfg(unix)]
                        {
                            use std::os::unix::fs::MetadataExt;
                            return Ok(PathId::Inode(m.dev(), m.ino()));
                        }
                        #[cfg(not(unix))]
                        {
                            let _ = m;
                            if let Ok(canon) = fs::canonicalize(&cur) {
                                return Ok(PathId::Normalized(canon));
                            }
                        }
                    }
                    continue;
                }
                break;
            }
            _ => break,
        }
    }

    if let Some(resolved) = canonicalize_with_suffix(&cur) {
        return Ok(PathId::Normalized(resolved));
    }
    let cleaned = normalize_lexical(&cur);
    if let Some(resolved) = canonicalize_with_suffix(&cleaned) {
        return Ok(PathId::Normalized(resolved));
    }
    Ok(PathId::Normalized(cleaned))
}

/// Rejects overlapping output paths and output paths that alias any input path.
pub fn validate_io_paths(inputs: &[&Path], outputs: &[&Path]) -> io::Result<()> {
    let mut out_ids: Vec<(&Path, PathId)> = Vec::with_capacity(outputs.len());
    for &out in outputs {
        if is_dev_null(out) {
            continue;
        }
        let id = resolve_path_id(out)?;
        for &(prev_path, ref prev_id) in &out_ids {
            if *prev_id == id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "overlapping output paths: '{}' and '{}' resolve to the same file",
                        prev_path.display(),
                        out.display()
                    ),
                ));
            }
        }
        out_ids.push((out, id));
    }

    for &inp in inputs {
        if is_dev_null(inp) {
            continue;
        }
        let in_id = resolve_path_id(inp)?;
        for &(out_path, ref out_id) in &out_ids {
            if *out_id == in_id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output path '{}' aliases input path '{}'",
                        out_path.display(),
                        inp.display()
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// Writes all four MetaEuk-compatible output files (`proteins.fas`, `codon.fas`, `.gff`, `headers.tsv`).
pub fn write_metaeuk_outputs(genes: &[PredictedGene], paths: &OutputPaths) -> io::Result<()> {
    let mut f_prot = BufWriter::with_capacity(256 * 1024, File::create(&paths.proteins)?);
    let mut f_cod = BufWriter::with_capacity(256 * 1024, File::create(&paths.codons)?);
    let mut f_gff = BufWriter::with_capacity(256 * 1024, File::create(&paths.gff)?);
    let mut f_hdr = BufWriter::with_capacity(256 * 1024, File::create(&paths.headers)?);

    writeln!(f_gff, "##gff-version 3")?;

    for gene in genes {
        let header = format_metaeuk_header(gene);
        let gs0 = gene.gene_start();
        let ge0 = gene.gene_end();
        let gs1 = gs0 + 1;
        let ge1 = ge0 + 1;
        let span = ge0 - gs0 + 1;
        let anchor0 = if gene.strand == '+' { gs0 } else { ge0 };
        let tcs_id = format!(
            "{}|{}|{}|{}",
            gene.target_id, gene.contig_id, gene.strand, anchor0
        );

        // 1. metaeuk_proteins.fas
        writeln!(f_prot, ">{}", header)?;
        f_prot.write_all(&gene.protein_seq)?;
        f_prot.write_all(b"\n")?;

        // 2. metaeuk_codon.fas
        writeln!(f_cod, ">{}", header)?;
        f_cod.write_all(&gene.cds_seq)?;
        f_cod.write_all(b"\n")?;

        // 3. metaeuk.gff (gene -> mRNA -> exon -> CDS hierarchy)
        writeln!(
            f_gff,
            "{}\tMetaEuk\tgene\t{}\t{}\t{}\t{}\t.\tTarget_ID={};TCS_ID={}",
            gene.contig_id, gs1, ge1, gene.bitscore, gene.strand, gene.target_id, tcs_id
        )?;
        writeln!(
            f_gff,
            "{}\tMetaEuk\tmRNA\t{}\t{}\t{}\t{}\t.\tTarget_ID={};TCS_ID={}_mRNA;Parent={}",
            gene.contig_id, gs1, ge1, gene.bitscore, gene.strand, gene.target_id, tcs_id, tcs_id
        )?;
        for (i, ex) in gene.exons.iter().enumerate() {
            let ex_s1 = ex.start + 1;
            let ex_e1 = ex.end + 1;
            let ex_sc = ex.score.round() as i32;
            writeln!(
                f_gff,
                "{}\tMetaEuk\texon\t{}\t{}\t{}\t{}\t.\tTarget_ID={};TCS_ID={}_exon_{};Parent={}_mRNA",
                gene.contig_id,
                ex_s1,
                ex_e1,
                ex_sc,
                gene.strand,
                gene.target_id,
                tcs_id,
                i,
                tcs_id
            )?;
            writeln!(
                f_gff,
                "{}\tMetaEuk\tCDS\t{}\t{}\t{}\t{}\t{}\tTarget_ID={};TCS_ID={}_CDS_{};Parent={}_exon_{}",
                gene.contig_id,
                ex_s1,
                ex_e1,
                ex_sc,
                gene.strand,
                ex.phase,
                gene.target_id,
                tcs_id,
                i,
                tcs_id,
                i
            )?;
        }

        // 4. metaeuk_headers.tsv (6-column MetaEuk headersMap format)
        let strand_sign = if gene.strand == '+' { 1 } else { -1 };
        let coord_span = format!("{}{}{}", anchor0, gene.strand, span);
        writeln!(
            f_hdr,
            "{}\t{}\t0\t{}\t{}\t{}",
            gene.contig_idx, coord_span, gene.target_idx, strand_sign, header
        )?;
    }

    f_prot.flush()?;
    f_cod.flush()?;
    f_gff.flush()?;
    f_hdr.flush()?;
    Ok(())
}
