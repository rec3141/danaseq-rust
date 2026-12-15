//! `consensus` subcommand: applies SNPs and indels to a reference FASTA with overlapping
//! variant conflict resolution, `--haplotype 1|2|R|A`, `--mask <bed>`, and `--chain <out.chain>`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};

use crate::expr::FilterExpr;
use crate::fasta::FastaRef;
use crate::vcf::{parse_gt_alleles, sample_sub, VcfHeader, VcfRecordRef};
use crate::zlib::open_input;

#[derive(Clone, Copy, PartialEq, Eq)]
enum HaplotypeMode {
    SiteAlt,
    Hap1,
    Hap2,
    Hap1IupacUnphased,
    Hap2IupacUnphased,
    Iupac,
    RefOnHet,
    AltOnAny,
}

struct ConsensusOpts {
    input: String,
    fasta_ref: String,
    output: Option<String>,
    haplotype: Option<HaplotypeMode>,
    explicit_haplotype: bool,
    sample: Option<String>,
    mask_bed: Option<String>,
    mask_char: u8,
    chain_out: Option<String>,
    include_expr: Option<FilterExpr>,
    exclude_expr: Option<FilterExpr>,
    threads: usize,
}

impl Default for ConsensusOpts {
    fn default() -> Self {
        Self {
            input: "-".to_string(),
            fasta_ref: String::new(),
            output: None,
            haplotype: None,
            explicit_haplotype: false,
            sample: None,
            mask_bed: None,
            mask_char: b'N',
            chain_out: None,
            include_expr: None,
            exclude_expr: None,
            threads: 1,
        }
    }
}

fn next_arg(args: &[String], idx: usize, flag: &str) -> io::Result<String> {
    args.get(idx).cloned().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("missing argument for {flag}"),
        )
    })
}

fn parse_args(args: &[String]) -> io::Result<ConsensusOpts> {
    let mut opts = ConsensusOpts::default();
    let mut positional = Vec::new();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-f" | "--fasta-ref" => {
                i += 1;
                opts.fasta_ref = next_arg(args, i, a)?;
            }
            "-o" | "--output" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "-H" | "--haplotype" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                opts.explicit_haplotype = true;
                opts.haplotype = Some(match v.as_str() {
                    "1" | "p1" => HaplotypeMode::Hap1,
                    "2" | "p2" => HaplotypeMode::Hap2,
                    "1pIu" => HaplotypeMode::Hap1IupacUnphased,
                    "2pIu" => HaplotypeMode::Hap2IupacUnphased,
                    "I" | "i" => HaplotypeMode::Iupac,
                    "R" | "r" => HaplotypeMode::RefOnHet,
                    "A" | "a" => HaplotypeMode::AltOnAny,
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("unsupported --haplotype '{other}' (expected 1|2|1pIu|2pIu|I|R|A)"),
                        ));
                    }
                });
            }
            "-I" | "--iupac-codes" => {
                opts.haplotype = Some(HaplotypeMode::Iupac);
            }
            "-s" | "--sample" | "--samples" => {
                i += 1;
                opts.sample = Some(next_arg(args, i, a)?);
            }
            "-m" | "--mask" => {
                i += 1;
                opts.mask_bed = Some(next_arg(args, i, a)?);
            }
            "--mask-with" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                opts.mask_char = v.as_bytes().first().copied().unwrap_or(b'N');
            }
            "-c" | "--chain" => {
                i += 1;
                opts.chain_out = Some(next_arg(args, i, a)?);
            }
            "-i" | "--include" => {
                i += 1;
                opts.include_expr = Some(FilterExpr::parse(&next_arg(args, i, a)?)?);
            }
            "-e" | "--exclude" => {
                i += 1;
                opts.exclude_expr = Some(FilterExpr::parse(&next_arg(args, i, a)?)?);
            }
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown consensus option '{s}'"),
                ));
            }
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }
    if opts.fasta_ref.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "consensus requires -f/--fasta-ref <ref.fa[.gz]>",
        ));
    }
    if let Some(p) = positional.first() {
        opts.input = p.clone();
    }
    Ok(opts)
}

/// Loads 0-based half-open BED mask intervals grouped by contig.
fn load_mask_bed(path: &str) -> io::Result<HashMap<String, Vec<(usize, usize)>>> {
    let mut reader = open_input(path, 1)?;
    let mut map: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") {
            continue;
        }
        let mut cols = t.split_whitespace();
        let Some(chrom) = cols.next() else { continue };
        let Some(s_str) = cols.next() else { continue };
        let Some(e_str) = cols.next() else { continue };
        if let (Ok(s), Ok(e)) = (s_str.parse::<usize>(), e_str.parse::<usize>()) {
            if e > s {
                map.entry(chrom.to_string()).or_default().push((s, e));
            }
        }
    }
    Ok(map)
}

/// Returns the IUPAC ambiguity code for a set of A/C/G/T bases.
fn iupac_from_bases(bases: &[u8]) -> u8 {
    let mut mask = 0u8;
    for &b in bases {
        match b.to_ascii_uppercase() {
            b'A' => mask |= 1,
            b'C' => mask |= 2,
            b'G' => mask |= 4,
            b'T' => mask |= 8,
            _ => return b'N',
        }
    }
    match mask {
        1 => b'A',
        2 => b'C',
        4 => b'G',
        8 => b'T',
        3 => b'M',  // A/C
        5 => b'R',  // A/G
        9 => b'W',  // A/T
        6 => b'S',  // C/G
        10 => b'Y', // C/T
        12 => b'K', // G/T
        7 => b'V',  // A/C/G
        11 => b'H', // A/C/T
        13 => b'D', // A/G/T
        14 => b'B', // C/G/T
        _ => b'N',
    }
}

/// Selected allele representation for a VCF record: either a single allele index (`0`=REF, `k`=k-th ALT)
/// or an explicit IUPAC single-base substitution string for heterozygous SNPs.
enum SelectedAllele {
    Index(usize),
    Literal(Vec<u8>),
}

/// Resolves allele sequence slice for index `idx` (`0` = REF, `k` = k-th ALT).
fn allele_seq<'a>(rec: &'a VcfRecordRef<'a>, idx: usize) -> Option<&'a str> {
    if idx == 0 {
        Some(rec.ref_allele)
    } else {
        rec.alt_raw.split(',').nth(idx - 1)
    }
}

/// Attempts to build a per-position IUPAC consensus sequence across heterozygous equal-length alleles.
fn build_iupac_seq(rec: &VcfRecordRef<'_>, called: &[usize]) -> Option<Vec<u8>> {
    let ref_len = rec.ref_allele.len();
    let mut seqs: Vec<&[u8]> = Vec::with_capacity(called.len());
    for &a in called {
        let s = allele_seq(rec, a)?;
        if s == "*" || s == "." || s.starts_with('<') || s.len() != ref_len {
            return None;
        }
        seqs.push(s.as_bytes());
    }
    let mut out = Vec::with_capacity(ref_len);
    for pos in 0..ref_len {
        let bases: Vec<u8> = seqs.iter().map(|s| s[pos]).collect();
        out.push(iupac_from_bases(&bases));
    }
    Some(out)
}

/// Selects the allele (or IUPAC code) directly from a borrowed VCF record across `sample_indices`.
#[inline]
fn select_allele_ref(
    rec: &VcfRecordRef<'_>,
    sample_indices: &[usize],
    hap: HaplotypeMode,
) -> Option<SelectedAllele> {
    if rec.alt_raw == "." || rec.alt_raw.is_empty() {
        return None;
    }
    if hap == HaplotypeMode::SiteAlt {
        return Some(SelectedAllele::Index(1));
    }
    if sample_indices.is_empty() {
        return None;
    }
    let gt_pos = rec.format_idx("GT")?;

    // Multi-sample IUPAC consensus pools called alleles across every selected sample.
    if sample_indices.len() > 1 {
        let mut called: Vec<usize> = Vec::new();
        for (si, sample_s) in rec.samples_iter().enumerate() {
            if !sample_indices.contains(&si) {
                continue;
            }
            if let Some(gt_s) = sample_sub(sample_s, gt_pos) {
                for a in parse_gt_alleles(gt_s).into_iter().flatten() {
                    if !called.contains(&a) {
                        called.push(a);
                    }
                }
            }
        }
        if called.is_empty() {
            return None;
        }
        if called.len() == 1 {
            return Some(SelectedAllele::Index(called[0]));
        }
        if let Some(seq) = build_iupac_seq(rec, &called) {
            return Some(SelectedAllele::Literal(seq));
        }
        if let Some(a) = called.iter().copied().find(|&a| a > 0) {
            return Some(SelectedAllele::Index(a));
        }
        return Some(SelectedAllele::Index(0));
    }

    let si = sample_indices[0];
    let sample_s = rec.samples_iter().nth(si)?;
    let gt_s = sample_sub(sample_s, gt_pos)?;
    let is_phased = gt_s.contains('|');
    let alleles = parse_gt_alleles(gt_s);
    if alleles.is_empty() {
        return None;
    }
    let called: Vec<usize> = alleles.iter().filter_map(|&a| a).collect();
    let is_het = called.len() >= 2 && called.iter().any(|&a| a != called[0]);

    match hap {
        HaplotypeMode::SiteAlt => Some(SelectedAllele::Index(1)),
        HaplotypeMode::Hap1 => alleles[0].map(SelectedAllele::Index),
        HaplotypeMode::Hap2 => alleles.get(1).copied().unwrap_or(alleles[0]).map(SelectedAllele::Index),
        HaplotypeMode::Hap1IupacUnphased => {
            if is_het && !is_phased {
                if let Some(seq) = build_iupac_seq(rec, &called) {
                    return Some(SelectedAllele::Literal(seq));
                }
            }
            alleles[0].map(SelectedAllele::Index)
        }
        HaplotypeMode::Hap2IupacUnphased => {
            if is_het && !is_phased {
                if let Some(seq) = build_iupac_seq(rec, &called) {
                    return Some(SelectedAllele::Literal(seq));
                }
            }
            alleles.get(1).copied().unwrap_or(alleles[0]).map(SelectedAllele::Index)
        }
        HaplotypeMode::Iupac => {
            if called.is_empty() {
                return None;
            }
            if is_het {
                if let Some(seq) = build_iupac_seq(rec, &called) {
                    return Some(SelectedAllele::Literal(seq));
                }
                if let Some(a) = called.iter().copied().find(|&a| a > 0) {
                    return Some(SelectedAllele::Index(a));
                }
                return Some(SelectedAllele::Index(0));
            }
            Some(SelectedAllele::Index(called[0]))
        }
        HaplotypeMode::RefOnHet => {
            if called.is_empty() {
                None
            } else if called[0] > 0 && called.iter().all(|&a| a == called[0]) {
                Some(SelectedAllele::Index(called[0]))
            } else {
                Some(SelectedAllele::Index(0))
            }
        }
        HaplotypeMode::AltOnAny => {
            if let Some(a) = called.iter().copied().find(|&a| a > 0) {
                Some(SelectedAllele::Index(a))
            } else {
                Some(SelectedAllele::Index(0))
            }
        }
    }
}

/// Compact representation of a candidate edit (minimal memory footprint for 500k+ VCFs).
#[derive(Clone)]
struct CandEdit {
    vcf_pos: u64,
    start0: usize,
    ref_len: usize,
    alt_bytes: Vec<u8>,
}

/// Writes one UCSC chain record mapping reference (`target`) coordinates to consensus (`query`).
fn write_chain_entry<W: Write + ?Sized>(
    w: &mut W,
    chain_id: usize,
    chrom: &str,
    ref_len: usize,
    cons_len: usize,
    edits: &[CandEdit],
) -> io::Result<()> {
    writeln!(
        w,
        "chain {ref_len} {chrom} {ref_len} + 0 {ref_len} {chrom} {cons_len} + 0 {cons_len} {chain_id}"
    )?;
    let mut ref_cursor = 0usize;
    let mut ungapped_size = 0usize;

    for e in edits {
        if e.start0 > ref_cursor {
            ungapped_size += e.start0 - ref_cursor;
            ref_cursor = e.start0;
        }
        let alt_len = e.alt_bytes.len();
        if e.ref_len == alt_len {
            ungapped_size += e.ref_len;
            ref_cursor += e.ref_len;
        } else {
            let shared = e.ref_len.min(alt_len);
            ungapped_size += shared;
            let dt = e.ref_len - shared;
            let dq = alt_len - shared;
            writeln!(w, "{ungapped_size}\t{dt}\t{dq}")?;
            ungapped_size = 0;
            ref_cursor += e.ref_len;
        }
    }

    if ref_len > ref_cursor {
        ungapped_size += ref_len - ref_cursor;
    }
    writeln!(w, "{ungapped_size}")?;
    writeln!(w)?;
    Ok(())
}

/// Runs `bcftools-rs consensus`.
pub fn run(args: &[String]) -> io::Result<()> {
    let opts = parse_args(args)?;
    let fasta = FastaRef::load(&opts.fasta_ref, opts.threads)?;
    let mask_map = match &opts.mask_bed {
        Some(p) => Some(load_mask_bed(p)?),
        None => None,
    };

    let mut reader = open_input(&opts.input, opts.threads)?;
    let (header, first_line) = VcfHeader::read_from(&mut reader)?;

    // Respect sample genotypes whenever samples exist in the header; `-s -` or site-only VCFs use site ALT.
    let (sample_indices, hap_mode) = if header.samples.is_empty()
        || opts.sample.as_deref() == Some("-")
    {
        (Vec::new(), HaplotypeMode::SiteAlt)
    } else {
        let selected: Vec<usize> = if let Some(s_list) = &opts.sample {
            let mut idxs = Vec::new();
            for s in s_list.split(',').filter(|x| !x.is_empty()) {
                let si = header.samples.iter().position(|x| x == s).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("sample '{s}' not found in VCF header"),
                    )
                })?;
                if !idxs.contains(&si) {
                    idxs.push(si);
                }
            }
            if idxs.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "empty sample list for -s/--samples",
                ));
            }
            idxs
        } else {
            (0..header.samples.len()).collect()
        };
        if opts.explicit_haplotype && selected.len() > 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "too many samples ({}), only one can be used with -H; select a single sample with -s",
                    selected.len()
                ),
            ));
        }
        // Default to IUPAC codes across selected samples when samples are present (matching bcftools consensus).
        let hm = opts.haplotype.unwrap_or(HaplotypeMode::Iupac);
        (selected, hm)
    };

    // Stream VCF directly into minimal per-contig edit vectors (only selected non-ref edits stored).
    let mut cands_by_contig: HashMap<String, Vec<CandEdit>> = HashMap::new();
    let mut ingest = |trimmed: &str| -> io::Result<()> {
        if trimmed.is_empty() || trimmed.starts_with('#') {
            return Ok(());
        }
        let rec = VcfRecordRef::parse(trimmed)?;
        if let Some(expr) = &opts.include_expr {
            if !expr.eval(&rec) {
                return Ok(());
            }
        }
        if let Some(expr) = &opts.exclude_expr {
            if expr.eval(&rec) {
                return Ok(());
            }
        }
        let Some(selected) = select_allele_ref(&rec, &sample_indices, hap_mode) else {
            return Ok(());
        };
        if rec.pos == 0 {
            return Ok(());
        }
        let alt_owned: Vec<u8>;
        let ab: &[u8] = match selected {
            SelectedAllele::Index(0) => return Ok(()),
            SelectedAllele::Index(allele_idx) => {
                let Some(alt_s) = rec.alt_raw.split(',').nth(allele_idx - 1) else {
                    return Ok(());
                };
                if alt_s == "*" || alt_s == "." || alt_s.starts_with('<') {
                    return Ok(());
                }
                alt_s.as_bytes()
            }
            SelectedAllele::Literal(bytes) => {
                alt_owned = bytes;
                &alt_owned
            }
        };

        // Trim identical leading anchor bases so adjacent deletions and insertions do not falsely overlap.
        let rb = rec.ref_allele.as_bytes();
        let mut lead = 0usize;
        while lead < rb.len() && lead < ab.len() && rb[lead].eq_ignore_ascii_case(&ab[lead]) {
            lead += 1;
        }
        let mut r_end = rb.len();
        let mut a_end = ab.len();
        while r_end > lead && a_end > lead && rb[r_end - 1].eq_ignore_ascii_case(&ab[a_end - 1]) {
            r_end -= 1;
            a_end -= 1;
        }
        if r_end == lead && a_end == lead {
            return Ok(());
        }
        let start0 = (rec.pos - 1) as usize + lead;
        let ref_len = r_end - lead;
        let alt_bytes = ab[lead..a_end].iter().map(|b| b.to_ascii_uppercase()).collect();

        let cand = CandEdit {
            vcf_pos: rec.pos,
            start0,
            ref_len,
            alt_bytes,
        };
        if let Some(v) = cands_by_contig.get_mut(rec.chrom) {
            v.push(cand);
        } else if fasta.seqs.contains_key(rec.chrom) {
            cands_by_contig.insert(rec.chrom.to_string(), vec![cand]);
        }
        Ok(())
    };

    if let Some(fl) = first_line {
        ingest(&fl)?;
    }
    let mut line = String::with_capacity(512);
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        ingest(trimmed)?;
    }

    let mut out: Box<dyn Write> = match opts.output.as_deref() {
        Some(p) if p != "-" => Box::new(BufWriter::with_capacity(256 * 1024, File::create(p)?)),
        _ => Box::new(BufWriter::with_capacity(256 * 1024, io::stdout())),
    };
    let mut chain_w: Option<BufWriter<File>> = match &opts.chain_out {
        Some(cp) => Some(BufWriter::new(File::create(cp)?)),
        None => None,
    };

    let mut total_applied = 0u64;
    let mut total_skipped_overlap = 0u64;

    for (ci, chrom) in fasta.order.iter().enumerate() {
        let orig_seq = fasta.get(chrom).unwrap();
        let mut masked_ref = orig_seq.to_vec();
        let mut mask_bitmap: Vec<bool> = Vec::new();
        if let Some(mm) = &mask_map {
            if let Some(intervals) = mm.get(chrom) {
                mask_bitmap.resize(orig_seq.len(), false);
                for &(s, e) in intervals {
                    let s_clamped = s.min(orig_seq.len());
                    let e_clamped = e.min(orig_seq.len());
                    for p in s_clamped..e_clamped {
                        masked_ref[p] = opts.mask_char;
                        mask_bitmap[p] = true;
                    }
                }
            }
        }

        let mut edits: Vec<CandEdit> = Vec::new();
        if let Some(mut cands) = cands_by_contig.remove(chrom) {
            // Preserve VCF record order on tied positions while ensuring monotonic `vcf_pos`.
            let mut needs_sort = false;
            for w in cands.windows(2) {
                if w[1].vcf_pos < w[0].vcf_pos {
                    needs_sort = true;
                    break;
                }
            }
            if needs_sort {
                cands.sort_by_key(|e| e.vcf_pos);
            }

            let mut last_end0: usize = 0;
            for cand in cands {
                let end0 = cand.start0 + cand.ref_len;
                if end0 > orig_seq.len() {
                    continue;
                }
                if cand.start0 < last_end0 {
                    total_skipped_overlap += 1;
                    continue;
                }
                if !mask_bitmap.is_empty() {
                    let check_end = end0.max(cand.start0 + 1).min(mask_bitmap.len());
                    if mask_bitmap[cand.start0..check_end].iter().any(|&m| m) {
                        continue;
                    }
                }
                last_end0 = end0;
                edits.push(cand);
                total_applied += 1;
            }
        }

        // Reconstruct consensus sequence in a single linear pass.
        let mut cons: Vec<u8> = Vec::with_capacity(masked_ref.len() + 64);
        let mut cursor = 0usize;
        for e in &edits {
            if e.start0 > cursor {
                cons.extend_from_slice(&masked_ref[cursor..e.start0]);
            }
            cons.extend_from_slice(&e.alt_bytes);
            cursor = e.start0 + e.ref_len;
        }
        if cursor < masked_ref.len() {
            cons.extend_from_slice(&masked_ref[cursor..]);
        }

        writeln!(out, ">{chrom}")?;
        for chunk in cons.chunks(60) {
            out.write_all(chunk)?;
            out.write_all(b"\n")?;
        }

        if let Some(cw) = &mut chain_w {
            write_chain_entry(cw, ci + 1, chrom, orig_seq.len(), cons.len(), &edits)?;
        }
    }

    out.flush()?;
    if let Some(cw) = &mut chain_w {
        cw.flush()?;
    }

    if total_skipped_overlap > 0 {
        let _ = writeln!(
            io::stderr(),
            "Skipped {total_skipped_overlap} overlapping variants"
        );
    }
    let _ = writeln!(io::stderr(), "Applied {total_applied} variants");
    Ok(())
}
