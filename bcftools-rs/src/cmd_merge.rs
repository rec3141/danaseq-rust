//! `merge` subcommand: streaming k-way multi-sample cohort VCF merger with ALT union,
//! REF span harmonization, GT index remapping, and missing genotype fill.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};

use crate::vcf::{FieldNumber, VcfHeader, VcfRecord};
use crate::zlib::{open_input, open_output, OutputMode};

struct MergeOpts {
    inputs: Vec<String>,
    output: Option<String>,
    out_type: Option<String>,
    missing_to_ref: bool,
    force_samples: bool,
    merge_rule: String,
    threads: usize,
}

impl Default for MergeOpts {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            output: None,
            out_type: None,
            missing_to_ref: false,
            force_samples: false,
            merge_rule: "both".to_string(),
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

fn parse_args(args: &[String]) -> io::Result<MergeOpts> {
    let mut opts = MergeOpts::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-o" | "--output" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "-O" | "--output-type" => {
                i += 1;
                opts.out_type = Some(next_arg(args, i, a)?);
            }
            "-0" | "--missing-to-ref" => opts.missing_to_ref = true,
            "--force-samples" => opts.force_samples = true,
            "-m" | "--merge" => {
                i += 1;
                opts.merge_rule = next_arg(args, i, a)?;
            }
            "-l" | "--file-list" => {
                i += 1;
                let list_path = next_arg(args, i, a)?;
                let f = File::open(&list_path)?;
                for line in BufReader::new(f).lines() {
                    let l = line?;
                    let t = l.trim();
                    if !t.is_empty() && !t.starts_with('#') {
                        opts.inputs.push(t.to_string());
                    }
                }
            }
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            "--no-version" => {}
            s if s.starts_with("-O") && s.len() > 2 => {
                opts.out_type = Some(s[2..].to_string());
            }
            s if s.starts_with("-o") && s.len() > 2 => {
                opts.output = Some(s[2..].to_string());
            }
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown merge option '{s}'"),
                ));
            }
            _ => opts.inputs.push(a.to_string()),
        }
        i += 1;
    }
    if opts.inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "merge requires at least 1 input VCF file",
        ));
    }
    Ok(opts)
}

struct InputStream {
    reader: Box<dyn BufRead>,
    pending_first: Option<String>,
    n_samples: usize,
    line_buf: String,
}

impl InputStream {
    fn next_record(&mut self) -> io::Result<Option<VcfRecord>> {
        if let Some(fl) = self.pending_first.take() {
            if !fl.is_empty() && !fl.starts_with('#') {
                return Ok(Some(VcfRecord::parse_line(&fl)?));
            }
        }
        loop {
            self.line_buf.clear();
            let n = self.reader.read_line(&mut self.line_buf)?;
            if n == 0 {
                return Ok(None);
            }
            let trimmed = self.line_buf.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            return Ok(Some(VcfRecord::parse_line(trimmed)?));
        }
    }
}

fn remap_gt_string(gt: &str, alt_map: &[usize]) -> String {
    let mut out = String::with_capacity(gt.len() + 2);
    let bytes = gt.as_bytes();
    let mut start = 0usize;
    for i in 0..=bytes.len() {
        if i == bytes.len() || bytes[i] == b'/' || bytes[i] == b'|' {
            let tok = &gt[start..i];
            if tok == "." || tok.is_empty() {
                out.push('.');
            } else if let Ok(a) = tok.parse::<usize>() {
                if a == 0 {
                    out.push('0');
                } else {
                    let mapped = alt_map.get(a - 1).copied().unwrap_or(a);
                    out.push_str(&mapped.to_string());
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

/// Remaps a per-sample FORMAT field value according to its VCF `Number=` cardinality (`R`, `A`, `G`).
fn remap_format_value(
    raw: &str,
    tag: &str,
    header: &VcfHeader,
    amap: &[usize],
    merged_n_alt: usize,
) -> String {
    if raw == "." || raw.is_empty() {
        return ".".to_string();
    }
    let num = header
        .format_number
        .get(tag)
        .cloned()
        .unwrap_or_else(|| match tag {
            "AD" | "ADF" | "ADR" => FieldNumber::PerAllAllele,
            "PL" | "GL" => FieldNumber::PerGenotype,
            _ => FieldNumber::Other,
        });
    match num {
        FieldNumber::PerAllAllele => {
            let parts: Vec<&str> = raw.split(',').collect();
            let mut out = vec!["."; 1 + merged_n_alt];
            if let Some(&r0) = parts.first() {
                out[0] = r0;
            }
            for (ai, &mapped) in amap.iter().enumerate() {
                if let Some(&v) = parts.get(ai + 1) {
                    if mapped < out.len() {
                        out[mapped] = v;
                    }
                }
            }
            out.join(",")
        }
        FieldNumber::PerAlt => {
            if merged_n_alt == 0 {
                return ".".to_string();
            }
            let parts: Vec<&str> = raw.split(',').collect();
            let mut out = vec!["."; merged_n_alt];
            for (ai, &mapped) in amap.iter().enumerate() {
                if let Some(&v) = parts.get(ai) {
                    if mapped > 0 && mapped <= merged_n_alt {
                        out[mapped - 1] = v;
                    }
                }
            }
            out.join(",")
        }
        FieldNumber::PerGenotype => {
            let old_n = 1 + amap.len();
            let new_n = 1 + merged_n_alt;
            let parts: Vec<&str> = raw.split(',').collect();
            if parts.len() == old_n * (old_n + 1) / 2 {
                let mut out = vec!["."; new_n * (new_n + 1) / 2];
                for b in 0..old_n {
                    for a in 0..=b {
                        let old_idx = b * (b + 1) / 2 + a;
                        let na = if a == 0 { 0 } else { amap[a - 1] };
                        let nb = if b == 0 { 0 } else { amap[b - 1] };
                        let (lo, hi) = if na <= nb { (na, nb) } else { (nb, na) };
                        let new_idx = hi * (hi + 1) / 2 + lo;
                        if new_idx < out.len() {
                            out[new_idx] = parts[old_idx];
                        }
                    }
                }
                out.join(",")
            } else if parts.len() == old_n {
                let mut out = vec!["."; new_n];
                out[0] = parts[0];
                for (ai, &mapped) in amap.iter().enumerate() {
                    if mapped < out.len() {
                        out[mapped] = parts[ai + 1];
                    }
                }
                out.join(",")
            } else {
                raw.to_string()
            }
        }
        _ => raw.to_string(),
    }
}

/// Merges a cohort of records sharing the same `(chrom, pos)` into one unified VCF record.
fn merge_site_group(
    present: &[(usize, VcfRecord)],
    n_files: usize,
    samples_per_file: &[usize],
    missing_to_ref: bool,
    header: &VcfHeader,
) -> io::Result<VcfRecord> {
    // Longest REF determines the common reference span at this position.
    let longest_ref = present
        .iter()
        .map(|(_, r)| r.ref_allele.as_str())
        .max_by_key(|s| s.len())
        .unwrap()
        .to_string();
    let max_ref_len = longest_ref.len();

    // Every participating record's REF must match the prefix of `longest_ref`.
    for (_, rec) in present {
        let rlen = rec.ref_allele.len();
        if rlen == 0
            || !longest_ref.as_bytes()[..rlen].eq_ignore_ascii_case(rec.ref_allele.as_bytes())
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "incompatible REF alleles at {}:{}: '{}' vs '{}'",
                    rec.chrom, rec.pos, rec.ref_allele, longest_ref
                ),
            ));
        }
    }

    let mut merged_alts: Vec<String> = Vec::new();
    let mut file_to_present_idx: Vec<Option<usize>> = vec![None; n_files];
    let mut alt_maps: Vec<Vec<usize>> = Vec::with_capacity(present.len());

    // Union FORMAT tags across participating records, keeping GT first.
    let mut format_keys: Vec<String> = vec!["GT".to_string()];
    let mut fmt_set: HashSet<String> = HashSet::new();
    fmt_set.insert("GT".to_string());

    for (pi, (fi, rec)) in present.iter().enumerate() {
        file_to_present_idx[*fi] = Some(pi);
        let pad = if rec.ref_allele.len() < max_ref_len {
            &longest_ref[rec.ref_allele.len()..]
        } else {
            ""
        };
        let mut amap = Vec::with_capacity(rec.alts.len());
        for alt in &rec.alts {
            let padded = if pad.is_empty() || alt == "*" || alt.starts_with('<') {
                alt.clone()
            } else {
                format!("{alt}{pad}")
            };
            let idx = if let Some(p) = merged_alts.iter().position(|x| x == &padded) {
                p + 1
            } else {
                merged_alts.push(padded);
                merged_alts.len()
            };
            amap.push(idx);
        }
        alt_maps.push(amap);

        if !rec.format.is_empty() {
            for k in rec.format.split(':') {
                if !k.is_empty() && fmt_set.insert(k.to_string()) {
                    format_keys.push(k.to_string());
                }
            }
        }
    }

    // Build merged sample columns in input file order.
    let total_samples: usize = samples_per_file.iter().sum();
    let mut merged_samples: Vec<String> = Vec::with_capacity(total_samples);
    let absent_gt = if missing_to_ref { "0/0" } else { "./." };
    let absent_col = if format_keys.len() == 1 {
        absent_gt.to_string()
    } else {
        let mut s = String::from(absent_gt);
        for _ in 1..format_keys.len() {
            s.push_str(":.");
        }
        s
    };

    for (fi, &n_s) in samples_per_file.iter().enumerate() {
        if let Some(pi) = file_to_present_idx[fi] {
            let rec = &present[pi].1;
            let amap = &alt_maps[pi];
            let rec_fmt: Vec<&str> = if rec.format.is_empty() {
                Vec::new()
            } else {
                rec.format.split(':').collect()
            };
            // Precompute mapping from merged format_keys index -> rec format index.
            let key_pos: Vec<Option<usize>> = format_keys
                .iter()
                .map(|fk| rec_fmt.iter().position(|&rk| rk == fk))
                .collect();

            for si in 0..n_s {
                if let Some(raw_s) = rec.samples.get(si) {
                    let toks: Vec<&str> = raw_s.split(':').collect();
                    let mut out_toks = Vec::with_capacity(format_keys.len());
                    for (ki, opt_pos) in key_pos.iter().enumerate() {
                        if ki == 0 {
                            let gt_raw = opt_pos
                                .and_then(|p| toks.get(p).copied())
                                .unwrap_or(absent_gt);
                            out_toks.push(remap_gt_string(gt_raw, amap));
                        } else {
                            let val = opt_pos.and_then(|p| toks.get(p).copied()).unwrap_or(".");
                            out_toks.push(remap_format_value(
                                val,
                                &format_keys[ki],
                                header,
                                amap,
                                merged_alts.len(),
                            ));
                        }
                    }
                    merged_samples.push(out_toks.join(":"));
                } else {
                    merged_samples.push(absent_col.clone());
                }
            }
        } else {
            for _ in 0..n_s {
                merged_samples.push(absent_col.clone());
            }
        }
    }

    // Merge site metadata: ID, max QUAL, FILTER, and all INFO fields.
    let first = &present[0].1;
    let mut id_parts: Vec<&str> = Vec::new();
    let mut best_qual: Option<f64> = None;
    let mut best_qual_raw = ".".to_string();
    let mut any_pass = false;
    let mut non_pass_filters: Vec<&str> = Vec::new();

    // Collect INFO entries per participating record in first-seen key order.
    let mut info_key_order: Vec<String> = Vec::new();
    let mut info_key_seen: HashSet<String> = HashSet::new();
    let mut per_rec_info: Vec<HashMap<&str, Option<&str>>> = Vec::with_capacity(present.len());

    for (_, r) in present {
        if r.id != "." && !id_parts.contains(&r.id.as_str()) {
            id_parts.push(&r.id);
        }
        if let Some(q) = r.qual {
            if best_qual.map(|b| q > b).unwrap_or(true) {
                best_qual = Some(q);
                best_qual_raw = r.qual_raw.clone();
            }
        }
        if r.filter == "PASS" {
            any_pass = true;
        } else if r.filter != "." {
            for f in r.filter.split(';') {
                if f != "PASS" && !non_pass_filters.contains(&f) {
                    non_pass_filters.push(f);
                }
            }
        }
        let mut kv_map: HashMap<&str, Option<&str>> = HashMap::new();
        if r.info != "." && !r.info.is_empty() {
            for tok in r.info.split(';') {
                if tok.is_empty() {
                    continue;
                }
                let (k, v_opt) = match tok.split_once('=') {
                    Some((k, v)) => (k, Some(v)),
                    None => (tok, None),
                };
                if info_key_seen.insert(k.to_string()) {
                    info_key_order.push(k.to_string());
                }
                kv_map.insert(k, v_opt);
            }
        }
        per_rec_info.push(kv_map);
    }

    let merged_id = if id_parts.is_empty() {
        ".".to_string()
    } else {
        id_parts.join(";")
    };
    let merged_filter = if any_pass {
        "PASS".to_string()
    } else if !non_pass_filters.is_empty() {
        non_pass_filters.join(";")
    } else {
        ".".to_string()
    };

    // Compute cohort AN and AC from merged GTs (used only if AN/AC appear in input INFO).
    let mut an = 0u64;
    let mut ac = vec![0u64; merged_alts.len()];
    for s in &merged_samples {
        let gt = s.split(':').next().unwrap_or("./.");
        for tok in gt.split(|c| c == '/' || c == '|') {
            if let Ok(a) = tok.parse::<usize>() {
                an += 1;
                if a > 0 && a <= ac.len() {
                    ac[a - 1] += 1;
                }
            }
        }
    }

    let mut info_parts = Vec::with_capacity(info_key_order.len());
    for key in &info_key_order {
        if key == "DP" {
            let mut dp_sum = 0u64;
            let mut any_num = false;
            let mut first_raw: Option<&str> = None;
            for kv in &per_rec_info {
                if let Some(Some(v)) = kv.get("DP") {
                    if first_raw.is_none() && *v != "." {
                        first_raw = Some(*v);
                    }
                    if let Ok(dp) = v.parse::<u64>() {
                        dp_sum += dp;
                        any_num = true;
                    }
                }
            }
            if any_num {
                info_parts.push(format!("DP={dp_sum}"));
            } else if let Some(v) = first_raw {
                info_parts.push(format!("DP={v}"));
            }
            continue;
        }
        if key == "AN" {
            info_parts.push(format!("AN={an}"));
            continue;
        }
        if key == "AC" {
            if !ac.is_empty() {
                let ac_str = ac
                    .iter()
                    .map(|v| v.to_string())
                    .collect::<Vec<_>>()
                    .join(",");
                info_parts.push(format!("AC={ac_str}"));
            }
            continue;
        }

        let num = header
            .info_number
            .get(key.as_str())
            .cloned()
            .unwrap_or_else(|| {
                if key == "AF" {
                    FieldNumber::PerAlt
                } else {
                    FieldNumber::Other
                }
            });

        // Flag INFO tags (no `=` value).
        let is_flag = num == FieldNumber::Flag
            || per_rec_info
                .iter()
                .filter_map(|kv| kv.get(key.as_str()))
                .all(|v| v.is_none());
        if is_flag {
            info_parts.push(key.clone());
            continue;
        }

        match num {
            FieldNumber::PerAlt => {
                if !merged_alts.is_empty() {
                    let mut slots = vec!["."; merged_alts.len()];
                    for (pi, kv) in per_rec_info.iter().enumerate() {
                        if let Some(Some(v)) = kv.get(key.as_str()) {
                            let amap = &alt_maps[pi];
                            for (ai, tok) in v.split(',').enumerate() {
                                if tok != "." && !tok.is_empty() {
                                    if let Some(&mapped) = amap.get(ai) {
                                        if mapped > 0 && mapped <= slots.len() && slots[mapped - 1] == "." {
                                            slots[mapped - 1] = tok;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    info_parts.push(format!("{key}={}", slots.join(",")));
                }
            }
            FieldNumber::PerAllAllele => {
                let mut slots = vec!["."; 1 + merged_alts.len()];
                for (pi, kv) in per_rec_info.iter().enumerate() {
                    if let Some(Some(v)) = kv.get(key.as_str()) {
                        let amap = &alt_maps[pi];
                        let parts: Vec<&str> = v.split(',').collect();
                        if let Some(&r0) = parts.first() {
                            if r0 != "." && !r0.is_empty() && slots[0] == "." {
                                slots[0] = r0;
                            }
                        }
                        for (ai, &mapped) in amap.iter().enumerate() {
                            if let Some(&tok) = parts.get(ai + 1) {
                                if tok != "." && !tok.is_empty() && mapped < slots.len() && slots[mapped] == "." {
                                    slots[mapped] = tok;
                                }
                            }
                        }
                    }
                }
                info_parts.push(format!("{key}={}", slots.join(",")));
            }
            _ => {
                if let Some(val) = per_rec_info
                    .iter()
                    .filter_map(|kv| kv.get(key.as_str()).and_then(|v| *v))
                    .find(|v| !v.is_empty() && *v != ".")
                {
                    info_parts.push(format!("{key}={val}"));
                }
            }
        }
    }
    let merged_info = if info_parts.is_empty() {
        ".".to_string()
    } else {
        info_parts.join(";")
    };

    Ok(VcfRecord {
        chrom: first.chrom.clone(),
        pos: first.pos,
        id: merged_id,
        ref_allele: longest_ref,
        alts: merged_alts,
        qual: best_qual,
        qual_raw: best_qual_raw,
        filter: merged_filter,
        info: merged_info,
        format: if merged_samples.is_empty() {
            String::new()
        } else {
            format_keys.join(":")
        },
        samples: merged_samples,
    })
}

/// Runs `bcftools-rs merge`.
pub fn run(args: &[String]) -> io::Result<()> {
    let opts = parse_args(args)?;
    let out_mode = OutputMode::from_flag_and_path(opts.out_type.as_deref(), opts.output.as_deref())?;
    let n_files = opts.inputs.len();
    // Use per-reader single thread when merging many files to avoid oversubscribing threads.
    let reader_threads = if n_files <= 2 { opts.threads } else { 1 };

    let mut streams: Vec<InputStream> = Vec::with_capacity(n_files);
    let mut merged_header = VcfHeader::default();
    let mut contig_order: HashMap<String, usize> = HashMap::new();
    let mut seen_samples: HashMap<String, usize> = HashMap::new();
    let mut samples_per_file: Vec<usize> = Vec::with_capacity(n_files);

    for (fi, path) in opts.inputs.iter().enumerate() {
        let mut reader = open_input(path, reader_threads)?;
        let (hdr, first_line) = VcfHeader::read_from(&mut reader)?;
        if fi == 0 {
            merged_header.meta_lines = hdr.meta_lines.clone();
            merged_header.contigs = hdr.contigs.clone();
            merged_header.info_number = hdr.info_number.clone();
            merged_header.format_number = hdr.format_number.clone();
        } else {
            for m in &hdr.meta_lines {
                if !m.starts_with("##fileformat=") {
                    merged_header.add_meta_if_missing(m);
                }
            }
        }
        for (cid, _) in &hdr.contigs {
            let next_id = contig_order.len();
            contig_order.entry(cid.clone()).or_insert(next_id);
        }
        samples_per_file.push(hdr.samples.len());
        for s in &hdr.samples {
            let cnt = seen_samples.entry(s.clone()).or_insert(0);
            *cnt += 1;
            if *cnt > 1 {
                if opts.force_samples {
                    merged_header.samples.push(format!("{cnt}:{s}"));
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "duplicate sample name '{s}' across inputs (pass --force-samples to rename)"
                        ),
                    ));
                }
            } else {
                merged_header.samples.push(s.clone());
            }
        }
        streams.push(InputStream {
            reader,
            pending_first: first_line,
            n_samples: hdr.samples.len(),
            line_buf: String::new(),
        });
    }

    if merged_header.meta_lines.is_empty() {
        merged_header.add_meta_if_missing("##fileformat=VCFv4.2");
    }
    merged_header.add_meta_if_missing(
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    );

    let mut writer = open_output(opts.output.as_deref(), out_mode, opts.threads)?;
    merged_header.write_to(&mut *writer, None)?;

    // Initialize k-way min-heap with the first record from each stream.
    let mut current_recs: Vec<Option<VcfRecord>> = vec![None; n_files];
    let mut heap: BinaryHeap<Reverse<(usize, u64, usize)>> = BinaryHeap::new();

    for fi in 0..n_files {
        if let Some(rec) = streams[fi].next_record()? {
            let next_id = contig_order.len();
            let c_ord = *contig_order.entry(rec.chrom.clone()).or_insert(next_id);
            let pos = rec.pos;
            current_recs[fi] = Some(rec);
            heap.push(Reverse((c_ord, pos, fi)));
        }
    }

    let merge_none = opts.merge_rule.eq_ignore_ascii_case("none");

    while let Some(Reverse((c_ord, pos, first_fi))) = heap.pop() {
        let mut group: Vec<(usize, VcfRecord)> = Vec::new();
        let rec0 = current_recs[first_fi].take().unwrap();
        group.push((first_fi, rec0));

        // Advance `first_fi` immediately.
        if let Some(nxt) = streams[first_fi].next_record()? {
            let next_id = contig_order.len();
            let n_ord = *contig_order.entry(nxt.chrom.clone()).or_insert(next_id);
            let n_pos = nxt.pos;
            current_recs[first_fi] = Some(nxt);
            heap.push(Reverse((n_ord, n_pos, first_fi)));
        }

        if !merge_none {
            // Pull all other streams positioned at the exact same `(c_ord, pos)`.
            while let Some(&Reverse((top_c, top_p, top_fi))) = heap.peek() {
                if top_c != c_ord || top_p != pos {
                    break;
                }
                // If `top_fi` is already in `group` (e.g. duplicate position within same file), stop.
                if group.iter().any(|(f, _)| *f == top_fi) {
                    break;
                }
                heap.pop();
                let r = current_recs[top_fi].take().unwrap();
                group.push((top_fi, r));
                if let Some(nxt) = streams[top_fi].next_record()? {
                    let next_id = contig_order.len();
                    let n_ord = *contig_order.entry(nxt.chrom.clone()).or_insert(next_id);
                    let n_pos = nxt.pos;
                    current_recs[top_fi] = Some(nxt);
                    heap.push(Reverse((n_ord, n_pos, top_fi)));
                }
            }
        }

        let merged = merge_site_group(
            &group,
            n_files,
            &samples_per_file,
            opts.missing_to_ref,
            &merged_header,
        )?;
        merged.write_to(&mut *writer)?;
    }

    let _ = streams.iter().map(|s| s.n_samples).sum::<usize>();
    writer.flush()?;
    Ok(())
}
