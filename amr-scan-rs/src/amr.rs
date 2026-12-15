//! AMRFinderPlus-compatible antimicrobial resistance, virulence, efflux,
//! and point-mutation scanner (protein + optional nucleotide 23S rRNA).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::align::{banded_gotoh_align, ProteinIndex, SearchWorkspace};
use crate::blosum::{encode_aa, AA_CHARS};
use crate::builtin_amr::{
    builtin_point_rules, PointMutationRule, BUILTIN_AMR_REFS, BUILTIN_POINT_REFS,
    RRNA_23S_ACCESSION, RRNA_23S_POS2058_OFFSET, RRNA_23S_WINDOW,
};
use crate::io::{
    infer_contig_id, load_bakta_tsv, load_bins_tsv, load_gff3, read_fasta, validate_io_paths,
    FastaRecord, GeneMeta,
};
use crate::zlib::open_maybe_gz;

/// Exact 22-column AMRFinderPlus 4.x TSV header.
pub const AMR_TSV_HEADER: &str = "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description";

/// Configuration for the `amr` subcommand.
#[derive(Clone, Debug)]
pub struct AmrConfig {
    pub protein_fasta: Option<PathBuf>,
    pub nucleotide_fasta: Option<PathBuf>,
    pub gff3: Option<PathBuf>,
    pub bakta_tsv: Option<PathBuf>,
    pub db_fasta: Option<PathBuf>,
    pub mutations_tsv: Option<PathBuf>,
    pub organism: Option<String>,
    pub bins_tsv: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub mag_summary: Option<PathBuf>,
    pub ident_min: f64,
    pub coverage_min: f64,
    pub point_ident_min: f64,
    pub include_plus: bool,
    pub include_builtin: bool,
    pub seq_only: bool,
    pub threads: usize,
}

impl Default for AmrConfig {
    fn default() -> Self {
        Self {
            protein_fasta: None,
            nucleotide_fasta: None,
            gff3: None,
            bakta_tsv: None,
            db_fasta: None,
            mutations_tsv: None,
            organism: None,
            bins_tsv: None,
            output: None,
            mag_summary: None,
            ident_min: 0.90,
            coverage_min: 0.50,
            point_ident_min: 0.80,
            include_plus: true,
            include_builtin: true,
            seq_only: false,
            threads: 2,
        }
    }
}

/// Normalizes an organism or taxgroup name for case-insensitive comparison.
fn normalize_organism(s: &str) -> String {
    s.trim()
        .to_ascii_lowercase()
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect::<String>()
        .trim_matches('_')
        .to_string()
}

/// Returns true when `--organism` selects the built-in Escherichia/E. coli point-mutation catalog.
fn organism_matches_ecoli(requested: &str) -> bool {
    let norm = normalize_organism(requested);
    matches!(
        norm.as_str(),
        "escherichia" | "escherichia_coli" | "e_coli" | "ecoli" | "shigella" | "escherichia_shigella" | "all"
    )
}

/// Returns true when a requested `--organism` matches an NCBI `AMRProt-mutation.tsv` taxgroup.
fn organism_matches_taxgroup(requested: &str, taxgroup: &str) -> bool {
    let req = normalize_organism(requested);
    if req == "all" {
        return true;
    }
    let tg = normalize_organism(taxgroup);
    if req.is_empty() || tg.is_empty() {
        return false;
    }
    if req == tg || req.starts_with(&format!("{}_", tg)) || tg.starts_with(&format!("{}_", req)) {
        return true;
    }
    // Map common E. coli aliases to NCBI's Escherichia taxgroup.
    if matches!(req.as_str(), "e_coli" | "ecoli" | "escherichia_shigella" | "shigella")
        && (tg == "escherichia" || tg == "escherichia_coli")
    {
        return true;
    }
    false
}

/// Internal reference protein record in the AMR search database.
#[derive(Clone, Debug)]
pub struct AmrRefRecord {
    pub accession: String,
    pub gene_symbol: String,
    pub seq_name: String,
    pub scope: String,
    pub element_type: String,
    pub element_subtype: String,
    pub class: String,
    pub subclass: String,
    pub is_allele: bool,
    pub is_point_ref: bool,
    pub sequence: Vec<u8>,
}

/// One row of AMRFinderPlus 4.x 22-column output.
#[derive(Clone, Debug)]
pub struct AmrHit {
    pub protein_id: String,
    pub contig_id: String,
    pub start: String,
    pub stop: String,
    pub strand: String,
    pub gene_symbol: String,
    pub seq_name: String,
    pub scope: String,
    pub element_type: String,
    pub element_subtype: String,
    pub class: String,
    pub subclass: String,
    pub method: String,
    pub target_len: usize,
    pub ref_len: usize,
    pub ref_cov_pct: f64,
    pub pident_pct: f64,
    pub aln_len: usize,
    pub closest_acc: String,
    pub closest_name: String,
    pub hmm_acc: String,
    pub hmm_desc: String,
}

impl AmrHit {
    pub fn to_tsv_line(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}",
            self.protein_id,
            self.contig_id,
            self.start,
            self.stop,
            self.strand,
            self.gene_symbol,
            self.seq_name,
            self.scope,
            self.element_type,
            self.element_subtype,
            self.class,
            self.subclass,
            self.method,
            self.target_len,
            self.ref_len,
            self.ref_cov_pct,
            self.pident_pct,
            self.aln_len,
            self.closest_acc,
            self.closest_name,
            self.hmm_acc,
            self.hmm_desc,
        )
    }
}

/// Summary statistics returned by `run_amr`.
#[derive(Clone, Debug, Default)]
pub struct AmrSummary {
    pub n_queries: usize,
    pub n_refs: usize,
    pub n_point_rules: usize,
    pub n_hits: usize,
    pub by_method: BTreeMap<String, usize>,
    pub by_class: BTreeMap<String, usize>,
    pub by_mag: BTreeMap<String, usize>,
}

/// Builds the combined AMR reference database (built-in catalog + optional external FASTA/mutations).
pub fn build_amr_database(
    cfg: &AmrConfig,
) -> io::Result<(Vec<AmrRefRecord>, HashMap<String, Vec<PointMutationRule>>)> {
    let mut refs: Vec<AmrRefRecord> = Vec::new();
    let mut seen_acc: HashSet<String> = HashSet::new();
    let mut rules_by_acc: HashMap<String, Vec<PointMutationRule>> = HashMap::new();

    if cfg.include_builtin {
        for r in BUILTIN_AMR_REFS {
            if !cfg.include_plus && r.scope != "core" {
                continue;
            }
            seen_acc.insert(r.accession.to_string());
            refs.push(AmrRefRecord {
                accession: r.accession.to_string(),
                gene_symbol: r.gene_symbol.to_string(),
                seq_name: r.seq_name.to_string(),
                scope: r.scope.to_string(),
                element_type: r.element_type.to_string(),
                element_subtype: r.element_subtype.to_string(),
                class: r.class.to_string(),
                subclass: r.subclass.to_string(),
                is_allele: r.is_allele,
                is_point_ref: false,
                sequence: r.sequence.as_bytes().to_vec(),
            });
        }
        let enable_builtin_points = cfg
            .organism
            .as_deref()
            .map_or(false, organism_matches_ecoli);
        if enable_builtin_points {
            for p in BUILTIN_POINT_REFS {
                seen_acc.insert(p.accession.to_string());
                refs.push(AmrRefRecord {
                    accession: p.accession.to_string(),
                    gene_symbol: p.gene_symbol.to_string(),
                    seq_name: p.seq_name.to_string(),
                    scope: "core".to_string(),
                    element_type: "AMR".to_string(),
                    element_subtype: "POINT".to_string(),
                    class: "POINT".to_string(),
                    subclass: "POINT".to_string(),
                    is_allele: false,
                    is_point_ref: true,
                    sequence: p.sequence.as_bytes().to_vec(),
                });
            }
            for rule in builtin_point_rules() {
                rules_by_acc
                    .entry(rule.ref_accession.clone())
                    .or_default()
                    .push(rule);
            }
        }
    }

    if let Some(ref mut_path) = cfg.mutations_tsv {
        let extra_rules = load_mutations_tsv(mut_path, cfg.organism.as_deref())?;
        for rule in extra_rules {
            rules_by_acc
                .entry(rule.ref_accession.clone())
                .or_default()
                .push(rule);
        }
    }

    if let Some(ref db_path) = cfg.db_fasta {
        // Auto-load sibling CARD aro_index.tsv if present.
        let card_meta = db_path
            .parent()
            .map(|p| p.join("aro_index.tsv"))
            .filter(|p| p.exists())
            .and_then(|p| load_card_aro_index(&p).ok())
            .unwrap_or_default();

        // Auto-load sibling NCBI AMRProt-mutation.tsv only when --organism is specified.
        if cfg.mutations_tsv.is_none() && cfg.organism.is_some() {
            if let Some(sib) = db_path
                .parent()
                .map(|p| p.join("AMRProt-mutation.tsv"))
                .filter(|p| p.exists())
            {
                if let Ok(extra_rules) = load_mutations_tsv(&sib, cfg.organism.as_deref()) {
                    for rule in extra_rules {
                        rules_by_acc
                            .entry(rule.ref_accession.clone())
                            .or_default()
                            .push(rule);
                    }
                }
            }
        }

        let db_recs = read_fasta(db_path, true)?;
        for rec in db_recs {
            let parsed = parse_external_amr_header(&rec, &card_meta, &rules_by_acc);
            if !cfg.include_plus && parsed.scope != "core" && !parsed.is_point_ref {
                continue;
            }
            if seen_acc.insert(parsed.accession.clone()) {
                refs.push(parsed);
            }
        }
    }

    // Also allow point-mutation rules keyed by gene symbol to bind to matching references.
    let mut gene_to_accs: HashMap<String, Vec<String>> = HashMap::new();
    for r in &refs {
        gene_to_accs
            .entry(r.gene_symbol.to_ascii_lowercase())
            .or_default()
            .push(r.accession.clone());
    }
    let mut bound_extras: Vec<(String, PointMutationRule)> = Vec::new();
    for (key, list) in &rules_by_acc {
        if !seen_acc.contains(key) {
            if let Some(accs) = gene_to_accs.get(&key.to_ascii_lowercase()) {
                for acc in accs {
                    for rule in list {
                        let mut cloned = rule.clone();
                        cloned.ref_accession = acc.clone();
                        bound_extras.push((acc.clone(), cloned));
                    }
                }
            }
        }
    }
    for (acc, rule) in bound_extras {
        rules_by_acc.entry(acc).or_default().push(rule);
    }

    // Ensure every reference that has mutation rules is flagged as a point reference.
    for r in &mut refs {
        if rules_by_acc.contains_key(&r.accession) && r.element_subtype == "POINT" {
            r.is_point_ref = true;
        }
    }

    Ok((refs, rules_by_acc))
}

/// Scans proteins and optional nucleotide contigs, returning sorted AMRFinderPlus hits and summary.
pub fn run_amr(cfg: &AmrConfig) -> io::Result<(Vec<AmrHit>, AmrSummary)> {
    if !cfg.ident_min.is_finite()
        || !cfg.coverage_min.is_finite()
        || !cfg.point_ident_min.is_finite()
        || !(0.0..=1.0).contains(&cfg.ident_min)
        || !(0.0..=1.0).contains(&cfg.coverage_min)
        || !(0.0..=1.0).contains(&cfg.point_ident_min)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "AMR identity/coverage thresholds must be finite values in [0.0, 1.0]",
        ));
    }
    let mut inputs: Vec<&Path> = Vec::new();
    for opt in [
        &cfg.protein_fasta,
        &cfg.nucleotide_fasta,
        &cfg.gff3,
        &cfg.bakta_tsv,
        &cfg.db_fasta,
        &cfg.mutations_tsv,
        &cfg.bins_tsv,
    ] {
        if let Some(p) = opt.as_deref() {
            inputs.push(p);
        }
    }
    let mut outputs: Vec<&Path> = Vec::new();
    if let Some(p) = cfg.output.as_deref() {
        if p.as_os_str() != "-" {
            outputs.push(p);
        }
    }
    if let Some(p) = cfg.mag_summary.as_deref() {
        outputs.push(p);
    }
    validate_io_paths(&inputs, &outputs)?;

    let mut meta_map: HashMap<String, GeneMeta> = HashMap::new();
    if let Some(ref gff_path) = cfg.gff3 {
        load_gff3(gff_path, &mut meta_map)?;
    }
    if let Some(ref tsv_path) = cfg.bakta_tsv {
        load_bakta_tsv(tsv_path, &mut meta_map)?;
    }
    let bins_map: HashMap<String, String> = match cfg.bins_tsv {
        Some(ref p) => load_bins_tsv(p)?,
        None => HashMap::new(),
    };

    let (refs, rules_by_acc) = build_amr_database(cfg)?;
    let raw_ref_slices: Vec<&[u8]> = refs.iter().map(|r| r.sequence.as_slice()).collect();
    let index = ProteinIndex::build(&raw_ref_slices);

    let mut all_hits: Vec<AmrHit> = Vec::new();
    let mut n_queries = 0usize;

    if let Some(ref prot_path) = cfg.protein_fasta {
        let queries = read_fasta(prot_path, true)?;
        n_queries = queries.len();
        let protein_hits = scan_proteins_parallel(&queries, &refs, &index, &rules_by_acc, &meta_map, cfg);
        all_hits.extend(protein_hits);
    }

    if let Some(ref nuc_path) = cfg.nucleotide_fasta {
        if cfg
            .organism
            .as_deref()
            .map_or(false, organism_matches_ecoli)
        {
            let contigs = read_fasta(nuc_path, false)?;
            let dna_hits = scan_23s_mutations(&contigs);
            all_hits.extend(dna_hits);
        }
    }

    // Deterministic output ordering.
    all_hits.sort_by(|a, b| {
        a.protein_id
            .cmp(&b.protein_id)
            .then_with(|| a.contig_id.cmp(&b.contig_id))
            .then_with(|| a.gene_symbol.cmp(&b.gene_symbol))
            .then_with(|| a.method.cmp(&b.method))
    });

    // Write 20-column AMRFinderPlus TSV.
    write_amr_tsv(&all_hits, cfg.output.as_deref())?;

    // Compute summary statistics and optional per-MAG rollup.
    let mut summary = AmrSummary {
        n_queries,
        n_refs: refs.len(),
        n_point_rules: rules_by_acc.values().map(|v| v.len()).sum(),
        n_hits: all_hits.len(),
        ..Default::default()
    };

    let mut mag_details: BTreeMap<String, Vec<&AmrHit>> = BTreeMap::new();
    for h in &all_hits {
        *summary.by_method.entry(h.method.clone()).or_insert(0) += 1;
        *summary.by_class.entry(h.class.clone()).or_insert(0) += 1;
        if !bins_map.is_empty() {
            let mag = bins_map
                .get(&h.contig_id)
                .cloned()
                .unwrap_or_else(|| "unbinned".to_string());
            *summary.by_mag.entry(mag.clone()).or_insert(0) += 1;
            mag_details.entry(mag).or_default().push(h);
        }
    }

    if let Some(ref mag_out) = cfg.mag_summary {
        write_amr_mag_summary(mag_out, &mag_details)?;
    }

    Ok((all_hits, summary))
}

fn scan_proteins_parallel(
    queries: &[FastaRecord],
    refs: &[AmrRefRecord],
    index: &ProteinIndex,
    rules_by_acc: &HashMap<String, Vec<PointMutationRule>>,
    meta_map: &HashMap<String, GeneMeta>,
    cfg: &AmrConfig,
) -> Vec<AmrHit> {
    let n_threads = cfg.threads.max(1).min(queries.len().max(1));
    let chunk_size = (queries.len() + n_threads - 1) / n_threads;

    let ident_min_pct = cfg.ident_min * 100.0;
    let cov_min_pct = cfg.coverage_min * 100.0;
    let point_ident_min_pct = cfg.point_ident_min * 100.0;
    let has_annot = !meta_map.is_empty() && !cfg.seq_only;

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for chunk in queries.chunks(chunk_size.max(1)) {
            handles.push(s.spawn(move || {
                let mut ws = SearchWorkspace::default();
                let mut local_hits = Vec::new();
                let mut q_enc = Vec::new();

                for qrec in chunk {
                    if qrec.seq.len() < 15 {
                        continue;
                    }
                    q_enc.clear();
                    q_enc.extend(qrec.seq.iter().map(|&b| encode_aa(b)));

                    let cands = index.find_candidates(&q_enc, 50, 8, &mut ws);
                    let mut best_homolog: Option<(f64, f64, usize, crate::align::AlignmentResult)> =
                        None;
                    let mut point_hits: Vec<AmrHit> = Vec::new();
                    let mut seen_muts: HashSet<String> = HashSet::new();

                    let meta = meta_map.get(&qrec.id);
                    let (contig_id, start_s, stop_s, strand_s) = format_coords(&qrec.id, meta);

                    for &(tid, diag, _ungapped) in &cands {
                        let r = &refs[tid];
                        let t_enc = &index.encoded_targets[tid];
                        let len_diff = (q_enc.len() as isize - t_enc.len() as isize).unsigned_abs();
                        let half_band = (len_diff + 24).clamp(24, 96);

                        let need_pairs = r.is_point_ref || rules_by_acc.contains_key(&r.accession);
                        let Some(aln) = banded_gotoh_align(
                            &q_enc,
                            t_enc,
                            diag,
                            half_band,
                            index.total_residues,
                            need_pairs,
                            &mut ws,
                        ) else {
                            continue;
                        };

                        if r.is_point_ref {
                            if aln.pident >= point_ident_min_pct
                                && (aln.ref_cov >= 15.0 || aln.aln_len >= 60)
                            {
                                if let Some(rules) = rules_by_acc.get(&r.accession) {
                                    check_point_mutations(
                                        &qrec.id,
                                        &q_enc,
                                        t_enc,
                                        r,
                                        &aln,
                                        rules,
                                        (&contig_id, &start_s, &stop_s, &strand_s),
                                        &mut seen_muts,
                                        &mut point_hits,
                                    );
                                }
                            }
                        } else if aln.pident >= ident_min_pct && aln.ref_cov >= cov_min_pct {
                            let replace = match best_homolog {
                                None => true,
                                Some((best_bs, best_pid, best_tid, _)) => {
                                    aln.bit_score > best_bs + 1e-6
                                        || ((aln.bit_score - best_bs).abs() <= 1e-6
                                            && (aln.pident > best_pid + 1e-6
                                                || ((aln.pident - best_pid).abs() <= 1e-6
                                                    && r.accession < refs[best_tid].accession)))
                                }
                            };
                            if replace {
                                best_homolog = Some((aln.bit_score, aln.pident, tid, aln));
                            }
                        }
                    }

                    let mut found_homolog = false;
                    if let Some((_, _, tid, aln)) = best_homolog {
                        found_homolog = true;
                        let r = &refs[tid];
                        let is_exact = aln.n_ident == r.sequence.len()
                            && qrec.seq.len() == r.sequence.len()
                            && aln.aln_len == r.sequence.len();
                        let method = if is_exact {
                            if r.is_allele {
                                "ALLELEP"
                            } else {
                                "EXACTP"
                            }
                        } else if aln.ref_cov >= 90.0 {
                            "BLASTP"
                        } else {
                            "PARTIALP"
                        };
                        local_hits.push(AmrHit {
                            protein_id: qrec.id.clone(),
                            contig_id: contig_id.clone(),
                            start: start_s.clone(),
                            stop: stop_s.clone(),
                            strand: strand_s.clone(),
                            gene_symbol: r.gene_symbol.clone(),
                            seq_name: r.seq_name.clone(),
                            scope: r.scope.clone(),
                            element_type: r.element_type.clone(),
                            element_subtype: r.element_subtype.clone(),
                            class: r.class.clone(),
                            subclass: r.subclass.clone(),
                            method: method.to_string(),
                            target_len: qrec.seq.len(),
                            ref_len: r.sequence.len(),
                            ref_cov_pct: aln.ref_cov,
                            pident_pct: aln.pident,
                            aln_len: aln.aln_len,
                            closest_acc: r.accession.clone(),
                            closest_name: r.seq_name.clone(),
                            hmm_acc: "NA".to_string(),
                            hmm_desc: "NA".to_string(),
                        });
                    }

                    local_hits.extend(point_hits);

                    // Curated environmental AMR / efflux annotation fallback when Bakta/GFF3 is provided.
                    if !found_homolog && has_annot {
                        if let Some(m) = meta {
                            if let Some(ann_hit) = classify_annotated_amr(
                                &qrec.id,
                                qrec.seq.len(),
                                m,
                                (&contig_id, &start_s, &stop_s, &strand_s),
                                cfg.include_plus,
                            ) {
                                local_hits.push(ann_hit);
                            }
                        }
                    }
                }
                local_hits
            }));
        }

        let mut out = Vec::new();
        for h in handles {
            out.extend(h.join().expect("amr worker thread panicked"));
        }
        out
    })
}

/// Checks aligned query residues against curated resistance point-mutation rules at reference coordinates.
#[allow(clippy::too_many_arguments)]
fn check_point_mutations(
    query_id: &str,
    q_enc: &[u8],
    t_enc: &[u8],
    r: &AmrRefRecord,
    aln: &crate::align::AlignmentResult,
    rules: &[PointMutationRule],
    coords: (&str, &str, &str, &str),
    seen_muts: &mut HashSet<String>,
    out: &mut Vec<AmrHit>,
) {
    // Build index: target 0-based pos -> column index in `aln.aligned_pairs`.
    let mut tpos_to_col: HashMap<usize, usize> = HashMap::new();
    for (col, &(_q, t)) in aln.aligned_pairs.iter().enumerate() {
        if let Some(tp) = t {
            tpos_to_col.insert(tp as usize, col);
        }
    }

    for rule in rules {
        if rule.ref_pos == 0 || rule.ref_pos > t_enc.len() {
            continue;
        }
        let target_idx = rule.ref_pos - 1;
        let Some(&col) = tpos_to_col.get(&target_idx) else {
            continue;
        };
        let (Some(qi), Some(ti)) = aln.aligned_pairs[col] else {
            continue;
        };
        let q_aa = AA_CHARS[q_enc[qi as usize] as usize];
        let t_aa = AA_CHARS[t_enc[ti as usize] as usize];

        // Verify reference residue matches expected wild-type and query carries the resistant mutant.
        if t_aa != rule.wt_aa || q_aa == rule.wt_aa || q_aa != rule.mut_aa {
            continue;
        }

        // Verify conserved flanking context (±8 columns) to avoid misaligned false calls.
        let win_lo = col.saturating_sub(8);
        let win_hi = (col + 9).min(aln.aligned_pairs.len());
        let mut flank_total = 0usize;
        let mut flank_ident = 0usize;
        for c in win_lo..win_hi {
            if c == col {
                continue;
            }
            flank_total += 1;
            if let (Some(q2), Some(t2)) = aln.aligned_pairs[c] {
                if q_enc[q2 as usize] == t_enc[t2 as usize] {
                    flank_ident += 1;
                }
            }
        }
        if flank_total < 8 || flank_ident * 2 < flank_total {
            continue;
        }

        if seen_muts.insert(rule.mut_symbol.clone()) {
            out.push(AmrHit {
                protein_id: query_id.to_string(),
                contig_id: coords.0.to_string(),
                start: coords.1.to_string(),
                stop: coords.2.to_string(),
                strand: coords.3.to_string(),
                gene_symbol: rule.mut_symbol.clone(),
                seq_name: rule.seq_name.clone(),
                scope: "core".to_string(),
                element_type: "AMR".to_string(),
                element_subtype: "POINT".to_string(),
                class: rule.class.clone(),
                subclass: rule.subclass.clone(),
                method: "POINTP".to_string(),
                target_len: q_enc.len(),
                ref_len: r.sequence.len(),
                ref_cov_pct: aln.ref_cov,
                pident_pct: aln.pident,
                aln_len: aln.aln_len,
                closest_acc: r.accession.clone(),
                closest_name: r.seq_name.clone(),
                hmm_acc: "NA".to_string(),
                hmm_desc: "NA".to_string(),
            });
        }
    }
}

/// Scans nucleotide contigs (both strands) for canonical 23S rRNA macrolide-resistance
/// point mutations (`A2058G`, `A2058T`, `A2058C`, `A2059G`) within the conserved domain V window.
pub fn scan_23s_mutations(contigs: &[FastaRecord]) -> Vec<AmrHit> {
    let win = RRNA_23S_WINDOW;
    let wlen = win.len();
    let pos2058 = RRNA_23S_POS2058_OFFSET;
    let pos2059 = pos2058 + 1;
    // Right conserved anchor (8 nt immediately after 2059: offsets 32..40, `AGACCCCG`).
    let anchor_off = pos2059 + 1;
    let anchor_u64 = u64::from_ne_bytes(win[anchor_off..anchor_off + 8].try_into().unwrap());
    let rc_win = revcomp(win);
    let rc_anchor_off = wlen - (anchor_off + 8);
    let rc_anchor_u64 =
        u64::from_ne_bytes(rc_win[rc_anchor_off..rc_anchor_off + 8].try_into().unwrap());

    let mut hits = Vec::new();
    for rec in contigs {
        let seq = &rec.seq;
        if seq.len() < wlen {
            continue;
        }
        let ptr = seq.as_ptr();
        let limit = seq.len() - wlen + 1;
        for start in 0..limit {
            let fwd_word = unsafe { (ptr.add(start + anchor_off) as *const u64).read_unaligned() };
            if fwd_word == anchor_u64 {
                eval_23s_window(&rec.id, &seq[start..start + wlen], start, '+', &mut hits);
            }
            let rev_word =
                unsafe { (ptr.add(start + rc_anchor_off) as *const u64).read_unaligned() };
            if rev_word == rc_anchor_u64 {
                let rc_slice = revcomp(&seq[start..start + wlen]);
                eval_23s_window(&rec.id, &rc_slice, start, '-', &mut hits);
            }
        }
    }
    hits
}

fn eval_23s_window(contig_id: &str, window: &[u8], start0: usize, strand: char, out: &mut Vec<AmrHit>) {
    let ref_win = RRNA_23S_WINDOW;
    let pos2058 = RRNA_23S_POS2058_OFFSET;
    let pos2059 = pos2058 + 1;

    let mut flank_matches = 0usize;
    let mut total_matches = 0usize;
    for i in 0..ref_win.len() {
        let eq = window[i] == ref_win[i];
        if eq {
            total_matches += 1;
        }
        if i != pos2058 && i != pos2059 && eq {
            flank_matches += 1;
        }
    }

    // Require strong conservation across the 59 flanking bases of domain V (>= 85%).
    if flank_matches < 50 {
        return;
    }

    let pident = 100.0 * total_matches as f64 / ref_win.len() as f64;
    let b2058 = window[pos2058];
    let b2059 = window[pos2059];

    let mut muts: Vec<(&str, &str)> = Vec::new();
    match b2058 {
        b'G' => muts.push(("23S_A2058G", "macrolide resistant 23S rRNA (A2058G)")),
        b'T' => muts.push(("23S_A2058T", "macrolide resistant 23S rRNA (A2058T)")),
        b'C' => muts.push(("23S_A2058C", "macrolide resistant 23S rRNA (A2058C)")),
        _ => {}
    }
    if b2059 == b'G' {
        muts.push(("23S_A2059G", "macrolide resistant 23S rRNA (A2059G)"));
    }

    for (sym, desc) in muts {
        out.push(AmrHit {
            protein_id: "NA".to_string(),
            contig_id: contig_id.to_string(),
            start: (start0 + 1).to_string(),
            stop: (start0 + ref_win.len()).to_string(),
            strand: strand.to_string(),
            gene_symbol: sym.to_string(),
            seq_name: desc.to_string(),
            scope: "core".to_string(),
            element_type: "AMR".to_string(),
            element_subtype: "POINT".to_string(),
            class: "MACROLIDE".to_string(),
            subclass: "AZITHROMYCIN/ERYTHROMYCIN".to_string(),
            method: "POINTN".to_string(),
            target_len: ref_win.len(),
            ref_len: ref_win.len(),
            ref_cov_pct: 100.0,
            pident_pct: pident,
            aln_len: ref_win.len(),
            closest_acc: RRNA_23S_ACCESSION.to_string(),
            closest_name: "23S ribosomal RNA domain V".to_string(),
            hmm_acc: "NA".to_string(),
            hmm_desc: "NA".to_string(),
        });
    }
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            _ => b'N',
        })
        .collect()
}

/// Curated annotation-level classifier for divergent environmental AMR enzymes and efflux pumps
/// in Bakta/GFF3 annotations. Housekeeping targets (`gyrA`, `parC`, `rpoB`, `rpsL`) are never matched.
fn classify_annotated_amr(
    protein_id: &str,
    target_len: usize,
    meta: &GeneMeta,
    coords: (&str, &str, &str, &str),
    include_plus: bool,
) -> Option<AmrHit> {
    let prod_lc = meta.product.to_ascii_lowercase();
    let gene_lc = meta.gene.to_ascii_lowercase();

    // Exclude hypothetical proteins and housekeeping genes.
    if prod_lc.is_empty()
        || prod_lc == "hypothetical protein"
        || gene_lc == "gyra"
        || gene_lc == "gyrb"
        || gene_lc == "parc"
        || gene_lc == "rpob"
        || gene_lc == "rpsl"
        || prod_lc.contains("dna gyrase")
        || prod_lc.contains("rna polymerase")
    {
        return None;
    }

    // Rule table: (gene_symbol, scope, element_type, element_subtype, class, subclass, acc)
    let matched: Option<(&str, &str, &str, &str, &str, &str, &str)> =
        if prod_lc.contains("metallo-beta-lactamase") || prod_lc.contains("subclass b") && prod_lc.contains("lactamase") {
            Some(("blaMBL", "core", "AMR", "AMR", "BETA-LACTAM", "CARBAPENEM/BETA-LACTAM", "PF00753"))
        } else if prod_lc.contains("beta-lactamase") && !prod_lc.contains("repressor") && !prod_lc.contains("regulator") {
            Some(("bla", "core", "AMR", "AMR", "BETA-LACTAM", "BETA-LACTAM", "PF00144"))
        } else if prod_lc.contains("aminoglycoside phosphotransferase") || prod_lc.contains("aminoglycoside o-phosphotransferase") {
            Some(("aph", "core", "AMR", "AMR", "AMINOGLYCOSIDE", "AMINOGLYCOSIDE", "PF01636"))
        } else if prod_lc.contains("aminoglycoside") && prod_lc.contains("acetyltransferase") {
            Some(("aac", "core", "AMR", "AMR", "AMINOGLYCOSIDE", "AMINOGLYCOSIDE", "PF00583"))
        } else if prod_lc.contains("aminoglycoside") && (prod_lc.contains("nucleotidyltransferase") || prod_lc.contains("adenylyltransferase")) {
            Some(("ant", "core", "AMR", "AMR", "AMINOGLYCOSIDE", "AMINOGLYCOSIDE", "PF01909"))
        } else if prod_lc.contains("tetracycline") && (prod_lc.contains("efflux") || prod_lc.contains("resistance") || prod_lc.contains("ribosomal protection")) {
            Some(("tet", "core", "AMR", "AMR", "TETRACYCLINE", "TETRACYCLINE", "CURATED:TET"))
        } else if prod_lc.contains("chloramphenicol acetyltransferase") || prod_lc.contains("chloramphenicol resistance") {
            Some(("cat", "core", "AMR", "AMR", "PHENICOL", "CHLORAMPHENICOL", "PF00302"))
        } else if prod_lc.contains("vancomycin resistance") || prod_lc.contains("d-alanine--d-lactate ligase") {
            Some(("van", "core", "AMR", "AMR", "GLYCOPEPTIDE", "VANCOMYCIN", "CURATED:VAN"))
        } else if prod_lc.contains("macrolide") && (prod_lc.contains("efflux") || prod_lc.contains("phosphotransferase") || prod_lc.contains("export") || prod_lc.contains("resistance")) {
            Some(("macB", "core", "AMR", "AMR", "MACROLIDE", "MACROLIDE", "CURATED:MAC"))
        } else if prod_lc.contains("fosfomycin") && prod_lc.contains("resistance") {
            Some(("fos", "core", "AMR", "AMR", "FOSFOMYCIN", "FOSFOMYCIN", "CURATED:FOS"))
        } else if prod_lc.contains("sulfonamide") && prod_lc.contains("resistance") {
            Some(("sul", "core", "AMR", "AMR", "SULFONAMIDE", "SULFONAMIDE", "CURATED:SUL"))
        } else if prod_lc.contains("trimethoprim") && prod_lc.contains("resistance") {
            Some(("dfr", "core", "AMR", "AMR", "TRIMETHOPRIM", "TRIMETHOPRIM", "CURATED:DFR"))
        } else if prod_lc.contains("colistin") || prod_lc.contains("polymyxin resistance") {
            Some(("mcr", "core", "AMR", "AMR", "COLISTIN", "COLISTIN", "CURATED:MCR"))
        } else if include_plus && (prod_lc.contains("acrb") || prod_lc.contains("mexb")) {
            Some(("acrB", "plus", "AMR", "EFFLUX", "EFFLUX", "MULTIDRUG", "PF00873"))
        } else if include_plus
            && (prod_lc.contains("efflux rnd")
                || prod_lc.contains("multidrug efflux")
                || prod_lc.contains("multidrug-efflux")
                || prod_lc.contains("multidrug export")
                || prod_lc.contains("multidrug resistance efflux")
                || prod_lc.contains("bcr/cfla family efflux")
                || prod_lc.contains("dha2 family efflux")
                || prod_lc.contains("outer membrane efflux")
                || prod_lc.contains("efflux pump membrane transporter")
                || prod_lc.contains("efflux transporter periplasmic adaptor"))
            && !prod_lc.contains("repressor")
            && !prod_lc.contains("regulator")
        {
            if prod_lc.contains("heavy metal") || prod_lc.contains("cusa") || prod_lc.contains("czca") {
                Some(("cusA/czcA", "plus", "STRESS", "METAL", "COPPER/HEAVY_METAL", "COPPER/ZINC/CADMIUM", "PF00873"))
            } else {
                Some(("efflux_MDR", "plus", "AMR", "EFFLUX", "EFFLUX", "MULTIDRUG", "CURATED:EFFLUX"))
            }
        } else if include_plus && gene_lc == "czca" {
            Some(("czcA", "plus", "STRESS", "METAL", "HEAVY_METAL", "COBALT/ZINC/CADMIUM", "PF00873"))
        } else if include_plus && (gene_lc == "cusa" || prod_lc.contains("cation efflux system protein cusa")) {
            Some(("cusA", "plus", "STRESS", "METAL", "COPPER", "COPPER/SILVER", "PF00873"))
        } else {
            None
        };

    let (default_sym, scope, etype, esub, cls, subcls, acc) = matched?;
    let sym = if !meta.gene.is_empty() {
        meta.gene.clone()
    } else {
        default_sym.to_string()
    };

    Some(AmrHit {
        protein_id: protein_id.to_string(),
        contig_id: coords.0.to_string(),
        start: coords.1.to_string(),
        stop: coords.2.to_string(),
        strand: coords.3.to_string(),
        gene_symbol: sym,
        seq_name: meta.product.clone(),
        scope: scope.to_string(),
        element_type: etype.to_string(),
        element_subtype: esub.to_string(),
        class: cls.to_string(),
        subclass: subcls.to_string(),
        method: "HMM".to_string(),
        target_len,
        ref_len: target_len,
        ref_cov_pct: 100.0,
        pident_pct: 0.0,
        aln_len: target_len,
        closest_acc: "NA".to_string(),
        closest_name: "NA".to_string(),
        hmm_acc: acc.to_string(),
        hmm_desc: meta.product.clone(),
    })
}

fn format_coords(protein_id: &str, meta: Option<&GeneMeta>) -> (String, String, String, String) {
    if let Some(m) = meta {
        if !m.contig.is_empty() {
            return (
                m.contig.clone(),
                if m.start > 0 { m.start.to_string() } else { "NA".to_string() },
                if m.stop > 0 { m.stop.to_string() } else { "NA".to_string() },
                if m.strand != '\0' { m.strand.to_string() } else { "NA".to_string() },
            );
        }
    }
    (
        infer_contig_id(protein_id),
        "NA".to_string(),
        "NA".to_string(),
        "NA".to_string(),
    )
}

/// Parses external AMR FASTA headers (NCBI `AMRProt.fa`, CARD `gb|acc|ARO:...|name`, or generic).
fn parse_external_amr_header(
    rec: &FastaRecord,
    card_meta: &HashMap<String, (String, String)>,
    rules_by_acc: &HashMap<String, Vec<PointMutationRule>>,
) -> AmrRefRecord {
    let full = if rec.desc.is_empty() {
        rec.id.clone()
    } else {
        format!("{} {}", rec.id, rec.desc)
    };
    let parts: Vec<&str> = rec.id.split('|').collect();

    // Format 1: NCBI AMRFinderPlus AMRProt.fa (10 pipe-delimited fields).
    if parts.len() >= 10 {
        let acc = parts[0].trim().to_string();
        let gene = parts[3].trim().to_string();
        let mech = parts[5].trim().to_ascii_lowercase();
        let reportable = parts[6].trim();
        let subclass = parts[7].trim();
        let class = parts[8].trim();
        let name = parts[9].replace('_', " ");
        let is_point = mech == "mutation" || rules_by_acc.contains_key(&acc);
        let scope = if reportable == "2" { "core" } else { "plus" };
        let (etype, esub) = if is_point {
            ("AMR", "POINT")
        } else if mech == "efflux" || class.eq_ignore_ascii_case("EFFLUX") {
            ("AMR", "EFFLUX")
        } else if class.eq_ignore_ascii_case("STX2") || class.contains("VIRULENCE") {
            ("VIRULENCE", "VIRULENCE")
        } else {
            ("AMR", "AMR")
        };
        return AmrRefRecord {
            accession: acc,
            gene_symbol: if gene.is_empty() { parts[0].to_string() } else { gene },
            seq_name: name,
            scope: scope.to_string(),
            element_type: etype.to_string(),
            element_subtype: esub.to_string(),
            class: if class.is_empty() { "AMR".to_string() } else { class.to_string() },
            subclass: if subclass.is_empty() {
                if class.is_empty() { "AMR".to_string() } else { class.to_string() }
            } else {
                subclass.to_string()
            },
            is_allele: reportable == "2" && !is_point && (parts[3] != parts[4]),
            is_point_ref: is_point,
            sequence: rec.seq.clone(),
        };
    }

    // Format 2: CARD protein FASTA (`gb|ACC|ARO:300...|GeneName [Organism]`).
    if parts.len() >= 4 && parts[2].starts_with("ARO:") {
        let acc = parts[1].trim().to_string();
        let aro = parts[2].trim();
        let gene = parts[3].trim().to_string();
        let (cls, name) = card_meta
            .get(aro)
            .cloned()
            .unwrap_or_else(|| ("AMR".to_string(), full.clone()));
        let is_point = rules_by_acc.contains_key(&acc);
        return AmrRefRecord {
            accession: acc,
            gene_symbol: gene,
            seq_name: name,
            scope: "core".to_string(),
            element_type: "AMR".to_string(),
            element_subtype: if is_point { "POINT" } else { "AMR" }.to_string(),
            class: cls.clone(),
            subclass: cls,
            is_allele: false,
            is_point_ref: is_point,
            sequence: rec.seq.clone(),
        };
    }

    // Format 3: Generic FASTA (`>id description`).
    let acc = rec.id.clone();
    let is_point = rules_by_acc.contains_key(&acc);
    let cls = infer_amr_class_from_text(&full);
    AmrRefRecord {
        accession: acc.clone(),
        gene_symbol: acc,
        seq_name: if rec.desc.is_empty() { rec.id.clone() } else { rec.desc.clone() },
        scope: "core".to_string(),
        element_type: "AMR".to_string(),
        element_subtype: if is_point { "POINT" } else { "AMR" }.to_string(),
        class: cls.clone(),
        subclass: cls,
        is_allele: false,
        is_point_ref: is_point,
        sequence: rec.seq.clone(),
    }
}

fn infer_amr_class_from_text(text: &str) -> String {
    let lc = text.to_ascii_lowercase();
    if lc.contains("bla") || lc.contains("lactamase") || lc.contains("meca") {
        "BETA-LACTAM".to_string()
    } else if lc.contains("tet") || lc.contains("tetracycline") {
        "TETRACYCLINE".to_string()
    } else if lc.contains("erm") || lc.contains("macrolide") {
        "MACROLIDE".to_string()
    } else if lc.contains("van") || lc.contains("glycopeptide") {
        "GLYCOPEPTIDE".to_string()
    } else if lc.contains("aac") || lc.contains("aph") || lc.contains("ant") || lc.contains("aminoglycoside") {
        "AMINOGLYCOSIDE".to_string()
    } else if lc.contains("sul") || lc.contains("sulfonamide") {
        "SULFONAMIDE".to_string()
    } else if lc.contains("dfr") || lc.contains("trimethoprim") {
        "TRIMETHOPRIM".to_string()
    } else if lc.contains("mcr") || lc.contains("colistin") {
        "COLISTIN".to_string()
    } else if lc.contains("mex") || lc.contains("acr") || lc.contains("efflux") {
        "EFFLUX".to_string()
    } else {
        "AMR".to_string()
    }
}

/// Parses NCBI `AMRProt-mutation.tsv` or a simple custom mutation TSV.
fn load_mutations_tsv(path: &Path, organism: Option<&str>) -> io::Result<Vec<PointMutationRule>> {
    let mut reader = open_maybe_gz(path)?;
    let mut out = Vec::new();
    let mut line = String::new();

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        // NCBI AMRProt-mutation.tsv: 8 columns
        // 0: taxgroup, 1: accession, 2: pos, 3: std_sym (e.g. gyrA_S83L), 4: reported_sym, 5: class, 6: subclass, 7: name
        if cols.len() >= 8 {
            if let Some(org) = organism {
                if !organism_matches_taxgroup(org, cols[0]) {
                    line.clear();
                    continue;
                }
            }
            if let Ok(pos) = cols[2].trim().parse::<usize>() {
                let sym = cols[3].trim();
                if let Some((gene, wt, mut_aa)) = parse_substitution_symbol(sym) {
                    out.push(PointMutationRule {
                        ref_accession: cols[1].trim().to_string(),
                        gene_symbol: gene,
                        ref_pos: pos,
                        wt_aa: wt,
                        mut_aa,
                        mut_symbol: cols[4].trim().to_string(),
                        class: cols[5].trim().to_string(),
                        subclass: cols[6].trim().to_string(),
                        seq_name: cols[7].trim().replace('_', " "),
                    });
                }
            }
        } else if cols.len() >= 6 {
            // Simple TSV: ref_acc_or_gene \t pos \t wt \t mut \t class \t subclass [\t name]
            if let Ok(pos) = cols[1].trim().parse::<usize>() {
                let acc = cols[0].trim();
                let wt = cols[2].trim().as_bytes().first().copied().unwrap_or(0).to_ascii_uppercase();
                let mut_aa = cols[3].trim().as_bytes().first().copied().unwrap_or(0).to_ascii_uppercase();
                if wt.is_ascii_alphabetic() && mut_aa.is_ascii_alphabetic() {
                    let sym = format!("{}_{}{}{}", acc, wt as char, pos, mut_aa as char);
                    let name = cols
                        .get(6)
                        .map(|s| s.trim().to_string())
                        .filter(|s| !s.is_empty())
                        .unwrap_or_else(|| format!("{} point mutation", sym));
                    out.push(PointMutationRule {
                        ref_accession: acc.to_string(),
                        gene_symbol: acc.to_string(),
                        ref_pos: pos,
                        wt_aa: wt,
                        mut_aa,
                        mut_symbol: sym,
                        class: cols[4].trim().to_string(),
                        subclass: cols[5].trim().to_string(),
                        seq_name: name,
                    });
                }
            }
        }
        line.clear();
    }
    Ok(out)
}

/// Parses a single-residue substitution symbol like `gyrA_S83L` into `("gyrA", b'S', b'L')`.
fn parse_substitution_symbol(sym: &str) -> Option<(String, u8, u8)> {
    let (gene, change) = sym.rsplit_once('_')?;
    let bytes = change.as_bytes();
    if bytes.len() < 3 {
        return None;
    }
    let wt = bytes[0].to_ascii_uppercase();
    let mut_aa = bytes[bytes.len() - 1].to_ascii_uppercase();
    if !wt.is_ascii_alphabetic() || !mut_aa.is_ascii_alphabetic() {
        return None;
    }
    let digits = &bytes[1..bytes.len() - 1];
    if digits.is_empty() || !digits.iter().all(|b| b.is_ascii_digit()) {
        return None;
    }
    Some((gene.to_string(), wt, mut_aa))
}

fn load_card_aro_index(path: &Path) -> io::Result<HashMap<String, (String, String)>> {
    let mut reader = open_maybe_gz(path)?;
    let mut map = HashMap::new();
    let mut line = String::new();
    let mut first = true;
    while reader.read_line(&mut line)? > 0 {
        if first {
            first = false;
            line.clear();
            continue;
        }
        let cols: Vec<&str> = line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
        if cols.len() >= 10 {
            let aro = cols[0].trim().to_string();
            let name = cols[5].trim().to_string();
            let cls = cols[9].trim().to_ascii_uppercase();
            map.insert(aro, (cls, name));
        }
        line.clear();
    }
    Ok(map)
}

fn write_amr_tsv(hits: &[AmrHit], output: Option<&Path>) -> io::Result<()> {
    match output {
        Some(p) if p.as_os_str() != "-" => {
            if let Some(parent) = p.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }
            let mut w = BufWriter::new(File::create(p)?);
            writeln!(w, "{}", AMR_TSV_HEADER)?;
            for h in hits {
                writeln!(w, "{}", h.to_tsv_line())?;
            }
            w.flush()
        }
        _ => {
            let stdout = io::stdout();
            let mut w = BufWriter::new(stdout.lock());
            writeln!(w, "{}", AMR_TSV_HEADER)?;
            for h in hits {
                writeln!(w, "{}", h.to_tsv_line())?;
            }
            w.flush()
        }
    }
}

fn write_amr_mag_summary(
    path: &Path,
    mag_details: &BTreeMap<String, Vec<&AmrHit>>,
) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "MAG\tTotal_Hits\tCore_AMR\tPoint_Mutations\tEfflux_Stress\tDrug_Classes\tGenes")?;
    for (mag, hits) in mag_details {
        let mut core = 0usize;
        let mut point = 0usize;
        let mut efflux = 0usize;
        let mut classes: BTreeMap<&str, usize> = BTreeMap::new();
        let mut genes: BTreeMap<&str, usize> = BTreeMap::new();
        for h in hits {
            if h.method.starts_with("POINT") {
                point += 1;
            } else if h.scope == "core" {
                core += 1;
            } else {
                efflux += 1;
            }
            *classes.entry(h.class.as_str()).or_insert(0) += 1;
            *genes.entry(h.gene_symbol.as_str()).or_insert(0) += 1;
        }
        let cls_str = classes
            .iter()
            .map(|(k, v)| format!("{}:{}", k, v))
            .collect::<Vec<_>>()
            .join(";");
        let gene_str = genes
            .iter()
            .map(|(k, v)| format!("{}:{}", k, v))
            .collect::<Vec<_>>()
            .join(";");
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            mag,
            hits.len(),
            core,
            point,
            efflux,
            cls_str,
            gene_str
        )?;
    }
    w.flush()
}
