//! `norm` subcommand: exact Tan et al. (2015) left-alignment & parsimony normalization,
//! REF allele validation, multiallelic splitting (`-m -any`) and joining (`-m +any`),
//! and duplicate record removal (`-d`).

use std::collections::HashSet;
use std::io::{self, BufRead, Write};

use crate::fasta::FastaRef;
use crate::vcf::{
    classify_allele, parse_gt_alleles, FieldNumber, SiteTypes, VariantType, VcfHeader, VcfRecord,
};
use crate::zlib::{open_input, open_output, OutputMode};

#[derive(Clone, Copy, PartialEq, Eq)]
enum CheckRef {
    Warn,
    Error,
    Set,
    Exclude,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum MultiAction {
    None,
    Split(MultiScope),
    Join(MultiScope),
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum MultiScope {
    Any,
    Both,
    Snps,
    Indels,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum RmDup {
    None,
    Exact,
    Snps,
    Indels,
    Both,
    All,
}

struct NormOpts {
    input: String,
    output: Option<String>,
    out_type: Option<String>,
    fasta_ref: Option<String>,
    check_ref: CheckRef,
    multi: MultiAction,
    rm_dup: RmDup,
    do_not_normalize: bool,
    threads: usize,
}

impl Default for NormOpts {
    fn default() -> Self {
        Self {
            input: "-".to_string(),
            output: None,
            out_type: None,
            fasta_ref: None,
            check_ref: CheckRef::Warn,
            multi: MultiAction::None,
            rm_dup: RmDup::None,
            do_not_normalize: false,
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

fn parse_multi(spec: &str) -> io::Result<MultiAction> {
    let (dir, rest) = if let Some(r) = spec.strip_prefix('-') {
        (-1i8, r)
    } else if let Some(r) = spec.strip_prefix('+') {
        (1i8, r)
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid -m specification '{spec}' (expected -any, +any, -both, +both, etc.)"),
        ));
    };
    let scope = match rest.to_ascii_lowercase().as_str() {
        "" | "any" => MultiScope::Any,
        "both" => MultiScope::Both,
        "snps" => MultiScope::Snps,
        "indels" => MultiScope::Indels,
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unknown -m scope '{rest}'"),
            ));
        }
    };
    Ok(if dir < 0 {
        MultiAction::Split(scope)
    } else {
        MultiAction::Join(scope)
    })
}

fn parse_args(args: &[String]) -> io::Result<NormOpts> {
    let mut opts = NormOpts::default();
    let mut positional = Vec::new();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-f" | "--fasta-ref" => {
                i += 1;
                opts.fasta_ref = Some(next_arg(args, i, a)?);
            }
            "-o" | "--output" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "-O" | "--output-type" => {
                i += 1;
                opts.out_type = Some(next_arg(args, i, a)?);
            }
            "-c" | "--check-ref" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                opts.check_ref = match v.as_str() {
                    "w" => CheckRef::Warn,
                    "e" => CheckRef::Error,
                    "s" | "ws" => CheckRef::Set,
                    "x" | "wx" => CheckRef::Exclude,
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid -c mode '{other}' (expected w|e|s|x)"),
                        ));
                    }
                };
            }
            "-m" | "--multiallelics" => {
                i += 1;
                opts.multi = parse_multi(&next_arg(args, i, a)?)?;
            }
            "-d" | "--rm-dup" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                opts.rm_dup = match v.to_ascii_lowercase().as_str() {
                    "none" => RmDup::None,
                    "exact" => RmDup::Exact,
                    "snps" => RmDup::Snps,
                    "indels" => RmDup::Indels,
                    "both" => RmDup::Both,
                    "all" | "any" => RmDup::All,
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid -d mode '{other}'"),
                        ));
                    }
                };
            }
            "-N" | "--do-not-normalize" => opts.do_not_normalize = true,
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            "--no-version" => {}
            s if s.starts_with("-m") && s.len() > 2 => {
                opts.multi = parse_multi(&s[2..])?;
            }
            s if s.starts_with("-O") && s.len() > 2 => {
                opts.out_type = Some(s[2..].to_string());
            }
            s if s.starts_with("-o") && s.len() > 2 => {
                opts.output = Some(s[2..].to_string());
            }
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown norm option '{s}'"),
                ));
            }
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }
    if let Some(p) = positional.first() {
        opts.input = p.clone();
    }
    Ok(opts)
}

/// Applies Tan et al. (2015) Algorithm 1 (left-alignment and parsimony) to `(pos1, ref, alts)`.
/// Returns `true` if `pos1`, `ref`, or any `alt` changed.
pub fn tan_normalize(
    pos1: &mut u64,
    ref_allele: &mut Vec<u8>,
    alts: &mut [Vec<u8>],
    ref_seq: &[u8],
) -> bool {
    if alts.is_empty() || ref_allele.is_empty() {
        return false;
    }
    // Skip symbolic alleles or missing ALT.
    if alts.iter().any(|a| {
        a.is_empty() || a == b"." || a == b"*" || a[0] == b'<' || a.contains(&b'[') || a.contains(&b']')
    }) {
        return false;
    }
    // Skip if all alleles are identical to REF.
    if alts.iter().all(|a| a.eq_ignore_ascii_case(ref_allele)) {
        return false;
    }

    let orig_pos = *pos1;
    let orig_ref = ref_allele.clone();

    // Normalize case to uppercase for exact nucleotide comparison.
    for b in ref_allele.iter_mut() {
        b.make_ascii_uppercase();
    }
    for a in alts.iter_mut() {
        for b in a.iter_mut() {
            b.make_ascii_uppercase();
        }
    }

    // Step 1: Trim matching rightmost bases, extending left along `ref_seq` whenever an allele empties.
    loop {
        let last_ref = match ref_allele.last() {
            Some(&b) => b,
            None => break,
        };
        if !alts.iter().all(|a| a.last() == Some(&last_ref)) {
            break;
        }
        let min_len = alts
            .iter()
            .map(|a| a.len())
            .fold(ref_allele.len(), usize::min);
        if min_len == 1 && *pos1 <= 1 {
            break;
        }
        ref_allele.pop();
        for a in alts.iter_mut() {
            a.pop();
        }
        if ref_allele.is_empty() || alts.iter().any(|a| a.is_empty()) {
            *pos1 -= 1;
            let prev_idx = (*pos1 - 1) as usize;
            let prev_base = ref_seq.get(prev_idx).copied().unwrap_or(b'N');
            ref_allele.insert(0, prev_base);
            for a in alts.iter_mut() {
                a.insert(0, prev_base);
            }
        }
    }

    // Step 2: Trim redundant matching leftmost bases while all alleles have length >= 2.
    while ref_allele.len() >= 2 && alts.iter().all(|a| a.len() >= 2) {
        let first_ref = ref_allele[0];
        if !alts.iter().all(|a| a[0] == first_ref) {
            break;
        }
        ref_allele.remove(0);
        for a in alts.iter_mut() {
            a.remove(0);
        }
        *pos1 += 1;
    }

    *pos1 != orig_pos || *ref_allele != orig_ref
}

fn should_split_record(rec: &VcfRecord, scope: MultiScope) -> bool {
    if rec.alts.len() <= 1 {
        return false;
    }
    match scope {
        MultiScope::Any => true,
        MultiScope::Snps => rec
            .alts
            .iter()
            .all(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Snp),
        MultiScope::Indels => rec
            .alts
            .iter()
            .all(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Indel),
        MultiScope::Both => {
            let all_snp = rec
                .alts
                .iter()
                .all(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Snp);
            let all_indel = rec
                .alts
                .iter()
                .all(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Indel);
            all_snp || all_indel
        }
    }
}

fn split_info_for_alt(info: &str, alt_idx: usize, header: &VcfHeader) -> String {
    if info == "." || info.is_empty() {
        return info.to_string();
    }
    let mut parts = Vec::new();
    for entry in info.split(';') {
        if let Some((k, v)) = entry.split_once('=') {
            match header.info_number.get(k) {
                Some(FieldNumber::PerAlt) => {
                    let chosen = v.split(',').nth(alt_idx).unwrap_or(".");
                    parts.push(format!("{k}={chosen}"));
                }
                Some(FieldNumber::PerAllAllele) => {
                    let vals: Vec<&str> = v.split(',').collect();
                    let r_val = vals.first().copied().unwrap_or(".");
                    let a_val = vals.get(alt_idx + 1).copied().unwrap_or(".");
                    parts.push(format!("{k}={r_val},{a_val}"));
                }
                _ => parts.push(entry.to_string()),
            }
        } else {
            parts.push(entry.to_string());
        }
    }
    parts.join(";")
}

fn remap_gt_for_split(gt: &str, target_alt_1based: usize) -> String {
    let mut out = String::with_capacity(gt.len());
    let bytes = gt.as_bytes();
    let mut start = 0usize;
    for i in 0..=bytes.len() {
        if i == bytes.len() || bytes[i] == b'/' || bytes[i] == b'|' {
            let tok = &gt[start..i];
            if tok == "." || tok.is_empty() {
                out.push('.');
            } else if let Ok(a) = tok.parse::<usize>() {
                if a == target_alt_1based {
                    out.push('1');
                } else {
                    out.push('0');
                }
            } else {
                out.push_str(tok);
            }
            if i < bytes.len() {
                out.push(bytes[i] as char);
            }
            start = i + 1;
        }
    }
    out
}

fn split_sample_for_alt(
    sample: &str,
    fmt_keys: &[&str],
    alt_idx: usize,
    header: &VcfHeader,
) -> String {
    let vals: Vec<&str> = sample.split(':').collect();
    let mut out = Vec::with_capacity(vals.len());
    for (i, val) in vals.iter().enumerate() {
        let key = fmt_keys.get(i).copied().unwrap_or("");
        if key == "GT" {
            out.push(remap_gt_for_split(val, alt_idx + 1));
        } else {
            match header.format_number.get(key) {
                Some(FieldNumber::PerAlt) => {
                    let chosen = val.split(',').nth(alt_idx).unwrap_or(".");
                    out.push(chosen.to_string());
                }
                Some(FieldNumber::PerAllAllele) => {
                    let toks: Vec<&str> = val.split(',').collect();
                    let r_val = toks.first().copied().unwrap_or(".");
                    let a_val = toks.get(alt_idx + 1).copied().unwrap_or(".");
                    out.push(format!("{r_val},{a_val}"));
                }
                _ => out.push((*val).to_string()),
            }
        }
    }
    out.join(":")
}

fn split_multiallelic(rec: &VcfRecord, header: &VcfHeader) -> Vec<VcfRecord> {
    let fmt_keys: Vec<&str> = if rec.format.is_empty() {
        Vec::new()
    } else {
        rec.format.split(':').collect()
    };
    let mut out = Vec::with_capacity(rec.alts.len());
    for (alt_idx, alt) in rec.alts.iter().enumerate() {
        let info = split_info_for_alt(&rec.info, alt_idx, header);
        let samples = rec
            .samples
            .iter()
            .map(|s| split_sample_for_alt(s, &fmt_keys, alt_idx, header))
            .collect();
        out.push(VcfRecord {
            chrom: rec.chrom.clone(),
            pos: rec.pos,
            id: rec.id.clone(),
            ref_allele: rec.ref_allele.clone(),
            alts: vec![alt.clone()],
            qual: rec.qual,
            qual_raw: rec.qual_raw.clone(),
            filter: rec.filter.clone(),
            info,
            format: rec.format.clone(),
            samples,
        });
    }
    out
}

fn scope_compatible(a: &VcfRecord, b: &VcfRecord, scope: MultiScope) -> bool {
    let type_of = |r: &VcfRecord| -> SiteTypes {
        let mut st = SiteTypes::default();
        for alt in &r.alts {
            st.add(classify_allele(r.ref_allele.as_bytes(), alt.as_bytes()));
        }
        st
    };
    match scope {
        MultiScope::Any => true,
        MultiScope::Snps => {
            let ta = type_of(a);
            let tb = type_of(b);
            ta.0 == SiteTypes::SNP && tb.0 == SiteTypes::SNP
        }
        MultiScope::Indels => {
            let ta = type_of(a);
            let tb = type_of(b);
            ta.0 == SiteTypes::INDEL && tb.0 == SiteTypes::INDEL
        }
        MultiScope::Both => {
            let ta = type_of(a);
            let tb = type_of(b);
            (ta.0 == SiteTypes::SNP && tb.0 == SiteTypes::SNP)
                || (ta.0 == SiteTypes::INDEL && tb.0 == SiteTypes::INDEL)
        }
    }
}

/// Joins a group of records at the same `(chrom, pos)` into a single multiallelic record.
fn join_records(group: Vec<VcfRecord>) -> VcfRecord {
    if group.len() == 1 {
        return group.into_iter().next().unwrap();
    }
    // Longest REF defines the shared span; shorter REF alleles and their ALTs are right-padded.
    let longest_ref = group
        .iter()
        .max_by_key(|r| r.ref_allele.len())
        .unwrap()
        .ref_allele
        .clone();
    let max_ref_len = longest_ref.len();

    let mut merged_alts: Vec<String> = Vec::new();
    let mut alt_map_per_rec: Vec<Vec<usize>> = Vec::with_capacity(group.len());

    for r in &group {
        let pad = if r.ref_allele.len() < max_ref_len {
            &longest_ref[r.ref_allele.len()..]
        } else {
            ""
        };
        let mut amap = Vec::with_capacity(r.alts.len());
        for a in &r.alts {
            let padded_alt = if pad.is_empty() || a == "*" || a.starts_with('<') {
                a.clone()
            } else {
                format!("{a}{pad}")
            };
            let idx = if let Some(pos) = merged_alts.iter().position(|x| x == &padded_alt) {
                pos + 1
            } else {
                merged_alts.push(padded_alt);
                merged_alts.len()
            };
            amap.push(idx);
        }
        alt_map_per_rec.push(amap);
    }

    let first = &group[0];
    // Combine sample genotypes across joined records (prefer non-ref alleles from any record).
    let n_samples = first.samples.len();
    let fmt = first.format.clone();
    let gt_idx = fmt.split(':').position(|k| k == "GT");
    let mut merged_samples = first.samples.clone();

    if let Some(gi) = gt_idx {
        for si in 0..n_samples {
            let mut combined_alleles: Vec<Option<usize>> = Vec::new();
            let mut sep = '/';
            for (ri, r) in group.iter().enumerate() {
                let s = match r.samples.get(si) {
                    Some(x) => x,
                    None => continue,
                };
                let gt_str = s.split(':').nth(gi).unwrap_or("./.");
                if gt_str.contains('|') {
                    sep = '|';
                }
                let alleles = parse_gt_alleles(gt_str);
                if combined_alleles.is_empty() {
                    combined_alleles = alleles
                        .into_iter()
                        .map(|oa| {
                            oa.map(|a| {
                                if a == 0 {
                                    0
                                } else {
                                    alt_map_per_rec[ri].get(a - 1).copied().unwrap_or(0)
                                }
                            })
                        })
                        .collect();
                } else {
                    for (pi, oa) in alleles.into_iter().enumerate() {
                        if let Some(a) = oa {
                            if a > 0 {
                                let mapped = alt_map_per_rec[ri].get(a - 1).copied().unwrap_or(0);
                                if pi < combined_alleles.len() {
                                    if matches!(combined_alleles[pi], None | Some(0)) {
                                        combined_alleles[pi] = Some(mapped);
                                    } else if let Some(slot) = combined_alleles
                                        .iter_mut()
                                        .find(|x| matches!(x, None | Some(0)))
                                    {
                                        *slot = Some(mapped);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let gt_out: String = combined_alleles
                .iter()
                .map(|oa| match oa {
                    Some(a) => a.to_string(),
                    None => ".".to_string(),
                })
                .collect::<Vec<_>>()
                .join(&sep.to_string());
            let mut fields: Vec<String> = merged_samples[si]
                .split(':')
                .map(|x| x.to_string())
                .collect();
            if gi < fields.len() {
                fields[gi] = gt_out;
            }
            merged_samples[si] = fields.join(":");
        }
    }

    // Keep maximum QUAL across joined sites.
    let mut best_qual = first.qual;
    let mut best_qual_raw = first.qual_raw.clone();
    for r in &group[1..] {
        if let Some(q) = r.qual {
            if best_qual.map(|b| q > b).unwrap_or(true) {
                best_qual = Some(q);
                best_qual_raw = r.qual_raw.clone();
            }
        }
    }

    VcfRecord {
        chrom: first.chrom.clone(),
        pos: first.pos,
        id: first.id.clone(),
        ref_allele: longest_ref,
        alts: merged_alts,
        qual: best_qual,
        qual_raw: best_qual_raw,
        filter: first.filter.clone(),
        info: first.info.clone(),
        format: fmt,
        samples: merged_samples,
    }
}

fn dup_key(rec: &VcfRecord, mode: RmDup) -> Option<String> {
    match mode {
        RmDup::None => None,
        RmDup::Exact => Some(format!(
            "{}\t{}\t{}\t{}",
            rec.chrom,
            rec.pos,
            rec.ref_allele.to_ascii_uppercase(),
            rec.alts
                .iter()
                .map(|a| a.to_ascii_uppercase())
                .collect::<Vec<_>>()
                .join(",")
        )),
        RmDup::All => Some(format!("{}\t{}", rec.chrom, rec.pos)),
        RmDup::Snps => {
            let is_snp = rec
                .alts
                .iter()
                .any(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Snp);
            if is_snp {
                Some(format!("{}\t{}\tS", rec.chrom, rec.pos))
            } else {
                None
            }
        }
        RmDup::Indels => {
            let is_indel = rec
                .alts
                .iter()
                .any(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Indel);
            if is_indel {
                Some(format!("{}\t{}\tI", rec.chrom, rec.pos))
            } else {
                None
            }
        }
        RmDup::Both => {
            let has_indel = rec
                .alts
                .iter()
                .any(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) == VariantType::Indel);
            let tag = if has_indel { 'I' } else { 'S' };
            Some(format!("{}\t{}\t{tag}", rec.chrom, rec.pos))
        }
    }
}

/// Swaps allele `0` and `swap_allele` in a GT string while preserving phasing separators.
fn swap_gt_allele_zero(gt: &str, swap_allele: usize) -> String {
    let mut out = String::with_capacity(gt.len());
    let bytes = gt.as_bytes();
    let mut start = 0usize;
    for i in 0..=bytes.len() {
        if i == bytes.len() || bytes[i] == b'/' || bytes[i] == b'|' {
            let tok = &gt[start..i];
            if let Ok(a) = tok.parse::<usize>() {
                if a == 0 {
                    out.push_str(&swap_allele.to_string());
                } else if a == swap_allele {
                    out.push('0');
                } else {
                    out.push_str(tok);
                }
            } else {
                out.push_str(tok);
            }
            if i < bytes.len() {
                out.push(bytes[i] as char);
            }
            start = i + 1;
        }
    }
    out
}

/// Applies `bcftools norm -c s` REF correction: if `expected_ref` matches an ALT allele, swaps
/// REF with that ALT, recodes sample genotypes (`0 <-> k`), and updates INFO/AC when present.
fn set_ref_from_fasta(rec: &mut VcfRecord, expected_ref: &str) {
    if let Some(alt_idx) = rec
        .alts
        .iter()
        .position(|a| a.eq_ignore_ascii_case(expected_ref))
    {
        let old_ref = std::mem::replace(&mut rec.ref_allele, expected_ref.to_string());
        rec.alts[alt_idx] = old_ref;
        let swap_allele = alt_idx + 1;

        if let Some(gt_pos) = rec.format.split(':').position(|k| k == "GT") {
            let mut ac = vec![0u64; rec.alts.len()];
            for s in &mut rec.samples {
                let mut toks: Vec<String> = s.split(':').map(|x| x.to_string()).collect();
                if let Some(gt) = toks.get_mut(gt_pos) {
                    *gt = swap_gt_allele_zero(gt, swap_allele);
                    for a in parse_gt_alleles(gt).into_iter().flatten() {
                        if a > 0 && a <= ac.len() {
                            ac[a - 1] += 1;
                        }
                    }
                }
                *s = toks.join(":");
            }
            if !rec.samples.is_empty() && rec.info != "." && !rec.info.is_empty() {
                let ac_str = ac
                    .iter()
                    .map(|v| v.to_string())
                    .collect::<Vec<_>>()
                    .join(",");
                let mut changed_info = false;
                let parts: Vec<String> = rec
                    .info
                    .split(';')
                    .map(|tok| {
                        if tok.starts_with("AC=") {
                            changed_info = true;
                            format!("AC={ac_str}")
                        } else {
                            tok.to_string()
                        }
                    })
                    .collect();
                if changed_info {
                    rec.info = parts.join(";");
                }
            }
        }
    } else {
        rec.ref_allele = expected_ref.to_string();
    }
}

/// Runs `bcftools-rs norm`.
pub fn run(args: &[String]) -> io::Result<()> {
    let opts = parse_args(args)?;
    let out_mode = OutputMode::from_flag_and_path(opts.out_type.as_deref(), opts.output.as_deref())?;

    let fasta = match &opts.fasta_ref {
        Some(p) => Some(FastaRef::load(p, opts.threads)?),
        None => None,
    };

    let mut reader = open_input(&opts.input, opts.threads)?;
    let (header, first_line) = VcfHeader::read_from(&mut reader)?;
    let mut writer = open_output(opts.output.as_deref(), out_mode, opts.threads)?;
    header.write_to(&mut *writer, None)?;

    let mut total = 0u64;
    let mut split_cnt = 0u64;
    let mut joined_cnt = 0u64;
    let mut realigned_cnt = 0u64;
    let mut mismatch_removed = 0u64;
    let mut dup_removed = 0u64;

    // Buffer records per contig so left-shifts maintain coordinate order and `-m +` / `-d` work accurately.
    let mut cur_chrom: Option<String> = None;
    let mut contig_buf: Vec<VcfRecord> = Vec::new();
    let mut seen_dups: HashSet<String> = HashSet::new();

    let flush_contig = |buf: &mut Vec<VcfRecord>,
                        writer: &mut Box<dyn Write>,
                        seen_dups: &mut HashSet<String>,
                        joined_cnt: &mut u64,
                        dup_removed: &mut u64|
     -> io::Result<()> {
        if buf.is_empty() {
            return Ok(());
        }
        // Maintain coordinate order if left-alignment shifted a record earlier than a neighbor.
        let mut needs_sort = false;
        for w in buf.windows(2) {
            if w[1].pos < w[0].pos {
                needs_sort = true;
                break;
            }
        }
        if needs_sort {
            buf.sort_by_key(|r| r.pos);
        }

        // Apply `-m +` joining if configured.
        let records = match opts.multi {
            MultiAction::Join(scope) => {
                let mut joined = Vec::with_capacity(buf.len());
                let mut idx = 0usize;
                while idx < buf.len() {
                    let mut group = vec![buf[idx].clone()];
                    let mut j = idx + 1;
                    while j < buf.len()
                        && buf[j].pos == group[0].pos
                        && scope_compatible(&group[0], &buf[j], scope)
                    {
                        group.push(buf[j].clone());
                        j += 1;
                    }
                    if group.len() > 1 {
                        *joined_cnt += (group.len() - 1) as u64;
                        joined.push(join_records(group));
                    } else {
                        joined.push(group.into_iter().next().unwrap());
                    }
                    idx = j;
                }
                joined
            }
            _ => std::mem::take(buf),
        };
        buf.clear();
        seen_dups.clear();

        // Emit records while enforcing `-d` duplicate removal.
        for rec in records {
            if let Some(key) = dup_key(&rec, opts.rm_dup) {
                if !seen_dups.insert(key) {
                    *dup_removed += 1;
                    continue;
                }
            }
            rec.write_to(&mut **writer)?;
        }
        Ok(())
    };

    let mut handle_line = |trimmed: &str| -> io::Result<()> {
        if trimmed.is_empty() || trimmed.starts_with('#') {
            return Ok(());
        }
        total += 1;
        let mut rec = VcfRecord::parse_line(trimmed)?;

        if cur_chrom.as_deref() != Some(rec.chrom.as_str()) {
            flush_contig(
                &mut contig_buf,
                &mut writer,
                &mut seen_dups,
                &mut joined_cnt,
                &mut dup_removed,
            )?;
            cur_chrom = Some(rec.chrom.clone());
        }

        // Validate REF against FASTA reference when `-f` is provided.
        let mut ref_ok = true;
        if let Some(fa) = &fasta {
            if let Some(expected) = fa.slice_1based(&rec.chrom, rec.pos, rec.ref_allele.len()) {
                if !expected.eq_ignore_ascii_case(rec.ref_allele.as_bytes()) {
                    ref_ok = false;
                    match opts.check_ref {
                        CheckRef::Error => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!(
                                    "REF mismatch at {}:{}: VCF='{}' vs FASTA='{}'",
                                    rec.chrom,
                                    rec.pos,
                                    rec.ref_allele,
                                    String::from_utf8_lossy(expected)
                                ),
                            ));
                        }
                        CheckRef::Exclude => {
                            mismatch_removed += 1;
                            return Ok(());
                        }
                        CheckRef::Set => {
                            let expected_s = String::from_utf8_lossy(expected).to_string();
                            set_ref_from_fasta(&mut rec, &expected_s);
                            ref_ok = true;
                        }
                        CheckRef::Warn => {}
                    }
                }
            } else {
                ref_ok = false;
                if opts.check_ref == CheckRef::Error {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "contig/position {}:{} out of reference bounds",
                            rec.chrom, rec.pos
                        ),
                    ));
                }
                if opts.check_ref == CheckRef::Exclude {
                    mismatch_removed += 1;
                    return Ok(());
                }
            }
        }

        // Split multiallelics when `-m -...` is set.
        let mut emitted = match opts.multi {
            MultiAction::Split(scope) if should_split_record(&rec, scope) => {
                split_cnt += 1;
                split_multiallelic(&rec, &header)
            }
            _ => vec![rec],
        };

        // Run Tan et al. (2015) left-alignment & parsimony normalization against reference.
        if !opts.do_not_normalize && ref_ok {
            if let Some(fa) = &fasta {
                for r in &mut emitted {
                    if let Some(seq) = fa.get(&r.chrom) {
                        let mut ref_b = r.ref_allele.as_bytes().to_vec();
                        let mut alts_b: Vec<Vec<u8>> =
                            r.alts.iter().map(|a| a.as_bytes().to_vec()).collect();
                        if tan_normalize(&mut r.pos, &mut ref_b, &mut alts_b, seq) {
                            realigned_cnt += 1;
                            r.ref_allele = String::from_utf8(ref_b).unwrap();
                            r.alts = alts_b
                                .into_iter()
                                .map(|v| String::from_utf8(v).unwrap())
                                .collect();
                        }
                    }
                }
            }
        }

        contig_buf.extend(emitted);
        Ok(())
    };

    if let Some(fl) = first_line {
        handle_line(&fl)?;
    }

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        handle_line(trimmed)?;
    }

    flush_contig(
        &mut contig_buf,
        &mut writer,
        &mut seen_dups,
        &mut joined_cnt,
        &mut dup_removed,
    )?;
    writer.flush()?;

    // Emit bcftools-compatible summary to stderr.
    let _ = writeln!(
        io::stderr(),
        "Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:\t{total}/{split_cnt}/{joined_cnt}/{realigned_cnt}/{mismatch_removed}/{dup_removed}/0"
    );
    Ok(())
}
