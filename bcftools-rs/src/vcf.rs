//! Core VCF 4.2/4.3 data structures, header metadata, fast record parsing, and allele typing.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};

/// Variant allele class matching htslib `bcf_get_variant_type` semantics.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum VariantType {
    Ref,
    Snp,
    Mnp,
    Indel,
    Other,
}

impl VariantType {
    pub fn as_str(self) -> &'static str {
        match self {
            VariantType::Ref => "ref",
            VariantType::Snp => "snp",
            VariantType::Mnp => "mnp",
            VariantType::Indel => "indel",
            VariantType::Other => "other",
        }
    }
}

/// Bitmask of variant types present across all ALT alleles of a VCF site.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SiteTypes(pub u8);

impl SiteTypes {
    pub const REF: u8 = 1 << 0;
    pub const SNP: u8 = 1 << 1;
    pub const MNP: u8 = 1 << 2;
    pub const INDEL: u8 = 1 << 3;
    pub const OTHER: u8 = 1 << 4;

    #[inline]
    pub fn add(&mut self, vt: VariantType) {
        self.0 |= match vt {
            VariantType::Ref => Self::REF,
            VariantType::Snp => Self::SNP,
            VariantType::Mnp => Self::MNP,
            VariantType::Indel => Self::INDEL,
            VariantType::Other => Self::OTHER,
        };
    }

    #[inline]
    pub fn has(&self, mask: u8) -> bool {
        (self.0 & mask) != 0
    }
}

/// Classifies a single `(ref, alt)` allele pair matching htslib `bcf_set_variant_types`.
#[inline]
pub fn classify_allele(ref_a: &[u8], alt_a: &[u8]) -> VariantType {
    if alt_a.is_empty() || alt_a == b"." {
        return VariantType::Ref;
    }
    if alt_a == b"*" || alt_a[0] == b'<' || alt_a.contains(&b'[') || alt_a.contains(&b']') {
        return VariantType::Other;
    }
    if ref_a.len() == alt_a.len() {
        if ref_a.len() == 1 {
            let r = ref_a[0].to_ascii_uppercase();
            let a = alt_a[0].to_ascii_uppercase();
            if r == a {
                return VariantType::Ref;
            }
            if matches!(r, b'A' | b'C' | b'G' | b'T' | b'N')
                && matches!(a, b'A' | b'C' | b'G' | b'T' | b'N')
            {
                return VariantType::Snp;
            }
            return VariantType::Other;
        }
        // Trim identical prefix and suffix to distinguish padded SNPs from MNPs.
        let mut s = 0usize;
        let mut e = ref_a.len();
        while s < e && ref_a[s].eq_ignore_ascii_case(&alt_a[s]) {
            s += 1;
        }
        while e > s && ref_a[e - 1].eq_ignore_ascii_case(&alt_a[e - 1]) {
            e -= 1;
        }
        match e - s {
            0 => VariantType::Ref,
            1 => VariantType::Snp,
            _ => VariantType::Mnp,
        }
    } else {
        VariantType::Indel
    }
}

/// Extracts a single-base SNP `(ref_base, alt_base)` (uppercase A/C/G/T) if the allele is a SNP.
#[inline]
pub fn extract_snp_bases(ref_a: &[u8], alt_a: &[u8]) -> Option<(u8, u8)> {
    if ref_a.len() != alt_a.len() || alt_a.is_empty() || alt_a == b"." || alt_a == b"*" {
        return None;
    }
    if alt_a[0] == b'<' || alt_a.contains(&b'[') || alt_a.contains(&b']') {
        return None;
    }
    let mut s = 0usize;
    let mut e = ref_a.len();
    while s < e && ref_a[s].eq_ignore_ascii_case(&alt_a[s]) {
        s += 1;
    }
    while e > s && ref_a[e - 1].eq_ignore_ascii_case(&alt_a[e - 1]) {
        e -= 1;
    }
    if e - s != 1 {
        return None;
    }
    let r = ref_a[s].to_ascii_uppercase();
    let a = alt_a[s].to_ascii_uppercase();
    if matches!(r, b'A' | b'C' | b'G' | b'T') && matches!(a, b'A' | b'C' | b'G' | b'T') && r != a {
        Some((r, a))
    } else {
        None
    }
}

/// Returns `true` if `(r, a)` is a purine-purine or pyrimidine-pyrimidine transition.
#[inline]
pub fn is_transition(r: u8, a: u8) -> bool {
    matches!(
        (r.to_ascii_uppercase(), a.to_ascii_uppercase()),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

/// Maps a SNP substitution `(r, a)` into the 12-entry `bcftools stats` ST table index (0..12).
#[inline]
pub fn sub12_index(r: u8, a: u8) -> Option<usize> {
    match (r.to_ascii_uppercase(), a.to_ascii_uppercase()) {
        (b'A', b'C') => Some(0),
        (b'A', b'G') => Some(1),
        (b'A', b'T') => Some(2),
        (b'C', b'A') => Some(3),
        (b'C', b'G') => Some(4),
        (b'C', b'T') => Some(5),
        (b'G', b'A') => Some(6),
        (b'G', b'C') => Some(7),
        (b'G', b'T') => Some(8),
        (b'T', b'A') => Some(9),
        (b'T', b'C') => Some(10),
        (b'T', b'G') => Some(11),
        _ => None,
    }
}

pub const SUB12_LABELS: [&str; 12] = [
    "A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G",
];

/// Header metadata cardinality (`Number=` attribute) for INFO/FORMAT fields.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FieldNumber {
    One,
    PerAlt,       // A
    PerAllAllele, // R
    PerGenotype,  // G
    Flag,         // 0
    Other,
}

/// Parsed VCF header containing meta-information lines, contigs, field metadata, and sample names.
#[derive(Clone, Debug, Default)]
pub struct VcfHeader {
    pub meta_lines: Vec<String>,
    pub samples: Vec<String>,
    pub contigs: Vec<(String, Option<u64>)>,
    pub info_number: HashMap<String, FieldNumber>,
    pub format_number: HashMap<String, FieldNumber>,
}

impl VcfHeader {
    /// Parses VCF header lines from `reader`, returning the header and optional first body line.
    pub fn read_from<R: BufRead>(reader: &mut R) -> io::Result<(Self, Option<String>)> {
        let mut hdr = Self::default();
        let mut line = String::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                return Ok((hdr, None));
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.starts_with("##") {
                hdr.parse_meta_line(trimmed);
                hdr.meta_lines.push(trimmed.to_string());
            } else if trimmed.starts_with("#CHROM") {
                let cols: Vec<&str> = trimmed.split('\t').collect();
                if cols.len() > 9 {
                    hdr.samples = cols[9..].iter().map(|s| (*s).to_string()).collect();
                }
                return Ok((hdr, None));
            } else if trimmed.is_empty() {
                continue;
            } else {
                // Headerless VCF body line encountered directly.
                return Ok((hdr, Some(trimmed.to_string())));
            }
        }
    }

    fn parse_meta_line(&mut self, line: &str) {
        if let Some(rest) = line.strip_prefix("##contig=<").and_then(|s| s.strip_suffix('>')) {
            let mut id = None;
            let mut len = None;
            for part in rest.split(',') {
                if let Some(v) = part.strip_prefix("ID=") {
                    id = Some(v.to_string());
                } else if let Some(v) = part.strip_prefix("length=") {
                    len = v.parse::<u64>().ok();
                }
            }
            if let Some(cid) = id {
                self.contigs.push((cid, len));
            }
        } else if let Some(rest) = line.strip_prefix("##INFO=<").and_then(|s| s.strip_suffix('>')) {
            if let Some((id, num)) = parse_id_and_number(rest) {
                self.info_number.insert(id, num);
            }
        } else if let Some(rest) = line.strip_prefix("##FORMAT=<").and_then(|s| s.strip_suffix('>'))
        {
            if let Some((id, num)) = parse_id_and_number(rest) {
                self.format_number.insert(id, num);
            }
        }
    }

    /// Appends a meta-header line if an identical line is not already present.
    pub fn add_meta_if_missing(&mut self, line: &str) {
        if !self.meta_lines.iter().any(|l| l == line) {
            self.parse_meta_line(line);
            self.meta_lines.push(line.to_string());
        }
    }

    /// Writes the header (with an optional subset of sample indices) to `writer`.
    pub fn write_to<W: Write + ?Sized>(
        &self,
        writer: &mut W,
        sample_indices: Option<&[usize]>,
    ) -> io::Result<()> {
        for m in &self.meta_lines {
            writer.write_all(m.as_bytes())?;
            writer.write_all(b"\n")?;
        }
        writer.write_all(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
        match sample_indices {
            Some(idxs) => {
                if !idxs.is_empty() {
                    writer.write_all(b"\tFORMAT")?;
                    for &i in idxs {
                        writer.write_all(b"\t")?;
                        writer.write_all(self.samples[i].as_bytes())?;
                    }
                }
            }
            None => {
                if !self.samples.is_empty() {
                    writer.write_all(b"\tFORMAT")?;
                    for s in &self.samples {
                        writer.write_all(b"\t")?;
                        writer.write_all(s.as_bytes())?;
                    }
                }
            }
        }
        writer.write_all(b"\n")
    }
}

fn split_meta_fields(inside: &str) -> Vec<&str> {
    let mut parts = Vec::new();
    let bytes = inside.as_bytes();
    let mut start = 0usize;
    let mut in_quotes = false;
    let mut escaped = false;
    for (i, &b) in bytes.iter().enumerate() {
        if escaped {
            escaped = false;
            continue;
        }
        if b == b'\\' && in_quotes {
            escaped = true;
            continue;
        }
        if b == b'"' {
            in_quotes = !in_quotes;
        } else if b == b',' && !in_quotes {
            parts.push(&inside[start..i]);
            start = i + 1;
        }
    }
    if start <= inside.len() {
        parts.push(&inside[start..]);
    }
    parts
}

fn parse_id_and_number(inside: &str) -> Option<(String, FieldNumber)> {
    let mut id = None;
    let mut num = FieldNumber::Other;
    for part in split_meta_fields(inside) {
        if let Some(v) = part.strip_prefix("ID=") {
            id = Some(v.to_string());
        } else if let Some(v) = part.strip_prefix("Number=") {
            num = match v {
                "1" => FieldNumber::One,
                "A" => FieldNumber::PerAlt,
                "R" => FieldNumber::PerAllAllele,
                "G" => FieldNumber::PerGenotype,
                "0" => FieldNumber::Flag,
                _ => FieldNumber::Other,
            };
        }
    }
    id.map(|k| (k, num))
}

/// Zero-copy view of a single VCF record line for high-throughput streaming operations.
#[derive(Debug, Clone)]
pub struct VcfRecordRef<'a> {
    pub raw_line: &'a str,
    pub chrom: &'a str,
    pub pos: u64,
    pub id: &'a str,
    pub ref_allele: &'a str,
    pub alt_raw: &'a str,
    pub qual_raw: &'a str,
    pub qual: Option<f64>,
    pub filter: &'a str,
    pub info: &'a str,
    pub format: Option<&'a str>,
    pub samples_raw: Option<&'a str>,
}

impl<'a> VcfRecordRef<'a> {
    /// Parses a tab-delimited VCF body line without heap allocation.
    #[inline]
    pub fn parse(line: &'a str) -> io::Result<Self> {
        let mut it = line.splitn(10, '\t');
        let chrom = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing CHROM"))?;
        let pos_s = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing POS"))?;
        let pos = pos_s.parse::<u64>().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid POS '{pos_s}'"),
            )
        })?;
        let id = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing ID"))?;
        let ref_allele = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing REF"))?;
        let alt_raw = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing ALT"))?;
        let qual_raw = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing QUAL"))?;
        let qual = if qual_raw == "." {
            None
        } else {
            qual_raw.parse::<f64>().ok()
        };
        let filter = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing FILTER"))?;
        let info = it
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing INFO"))?;
        let format = it.next();
        let samples_raw = it.next();

        Ok(Self {
            raw_line: line,
            chrom,
            pos,
            id,
            ref_allele,
            alt_raw,
            qual_raw,
            qual,
            filter,
            info,
            format,
            samples_raw,
        })
    }

    /// Returns the 1-based inclusive end position of the REF allele.
    #[inline]
    pub fn end_pos(&self) -> u64 {
        self.pos + self.ref_allele.len().saturating_sub(1) as u64
    }

    /// Returns the number of ALT alleles (0 if ALT is `"."`).
    #[inline]
    pub fn n_alt(&self) -> usize {
        if self.alt_raw == "." || self.alt_raw.is_empty() {
            0
        } else {
            self.alt_raw.as_bytes().iter().filter(|&&b| b == b',').count() + 1
        }
    }

    /// Computes the bitmask of variant types across all ALT alleles.
    #[inline]
    pub fn site_types(&self) -> SiteTypes {
        let mut st = SiteTypes::default();
        if self.alt_raw == "." || self.alt_raw.is_empty() {
            st.add(VariantType::Ref);
            return st;
        }
        let r = self.ref_allele.as_bytes();
        for alt in self.alt_raw.split(',') {
            st.add(classify_allele(r, alt.as_bytes()));
        }
        st
    }

    /// Looks up an INFO key value (`None` if absent; `Some("")` for boolean flags).
    #[inline]
    pub fn info_get(&self, key: &str) -> Option<&'a str> {
        info_get_str(self.info, key)
    }

    /// Finds the colon-delimited index of `key` in FORMAT.
    #[inline]
    pub fn format_idx(&self, key: &str) -> Option<usize> {
        let fmt = self.format?;
        fmt.split(':').position(|k| k == key)
    }

    /// Iterates over raw sample strings.
    #[inline]
    pub fn samples_iter(&self) -> impl Iterator<Item = &'a str> {
        self.samples_raw.into_iter().flat_map(|s| s.split('\t'))
    }

    /// Converts into an owned `VcfRecord`.
    pub fn to_owned_record(&self) -> VcfRecord {
        let alts = if self.alt_raw == "." || self.alt_raw.is_empty() {
            Vec::new()
        } else {
            self.alt_raw.split(',').map(|s| s.to_string()).collect()
        };
        let samples = self
            .samples_raw
            .map(|s| s.split('\t').map(|x| x.to_string()).collect())
            .unwrap_or_default();
        VcfRecord {
            chrom: self.chrom.to_string(),
            pos: self.pos,
            id: self.id.to_string(),
            ref_allele: self.ref_allele.to_string(),
            alts,
            qual: self.qual,
            qual_raw: self.qual_raw.to_string(),
            filter: self.filter.to_string(),
            info: self.info.to_string(),
            format: self.format.unwrap_or("").to_string(),
            samples,
        }
    }
}

/// Owned mutable VCF record for `norm`, `merge`, `isec`, and `consensus`.
#[derive(Clone, Debug)]
pub struct VcfRecord {
    pub chrom: String,
    pub pos: u64,
    pub id: String,
    pub ref_allele: String,
    pub alts: Vec<String>,
    pub qual: Option<f64>,
    pub qual_raw: String,
    pub filter: String,
    pub info: String,
    pub format: String,
    pub samples: Vec<String>,
}

impl VcfRecord {
    pub fn parse_line(line: &str) -> io::Result<Self> {
        Ok(VcfRecordRef::parse(line)?.to_owned_record())
    }

    pub fn write_to<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        write!(
            writer,
            "{}\t{}\t{}\t{}\t",
            self.chrom, self.pos, self.id, self.ref_allele
        )?;
        if self.alts.is_empty() {
            writer.write_all(b".")?;
        } else {
            for (i, a) in self.alts.iter().enumerate() {
                if i > 0 {
                    writer.write_all(b",")?;
                }
                writer.write_all(a.as_bytes())?;
            }
        }
        write!(
            writer,
            "\t{}\t{}\t{}",
            self.qual_raw, self.filter, self.info
        )?;
        if !self.format.is_empty() || !self.samples.is_empty() {
            writer.write_all(b"\t")?;
            writer.write_all(self.format.as_bytes())?;
            for s in &self.samples {
                writer.write_all(b"\t")?;
                writer.write_all(s.as_bytes())?;
            }
        }
        writer.write_all(b"\n")
    }

    pub fn alt_string(&self) -> String {
        if self.alts.is_empty() {
            ".".to_string()
        } else {
            self.alts.join(",")
        }
    }
}

/// Fast INFO field lookup without allocation. Returns `Some("")` for present boolean flags.
#[inline]
pub fn info_get_str<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    if info == "." || info.is_empty() {
        return None;
    }
    let kb = key.as_bytes();
    for entry in info.split(';') {
        let eb = entry.as_bytes();
        if eb.len() >= kb.len() && &eb[..kb.len()] == kb {
            if eb.len() == kb.len() {
                return Some("");
            }
            if eb[kb.len()] == b'=' {
                return Some(&entry[kb.len() + 1..]);
            }
        }
    }
    None
}

/// Extracts the `idx`-th colon-delimited sub-field of a sample column.
#[inline]
pub fn sample_sub<'a>(sample: &'a str, idx: usize) -> Option<&'a str> {
    if idx == 0 {
        return sample.split(':').next();
    }
    sample.split(':').nth(idx)
}

/// Genomic interval `chrom:start-end` (1-based inclusive).
#[derive(Clone, Debug)]
pub struct Region {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
}

impl Region {
    /// Parses a comma-separated region list (`chr1`, `chr1:100`, `chr1:100-500`).
    pub fn parse_list(spec: &str) -> io::Result<Vec<Self>> {
        let mut out = Vec::new();
        for item in spec.split(',') {
            let item = item.trim();
            if item.is_empty() {
                continue;
            }
            if let Some((c, rest)) = item.rsplit_once(':') {
                if let Some((s, e)) = rest.split_once('-') {
                    let start = s.parse::<u64>().map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid region start in '{item}'"),
                        )
                    })?;
                    let end = if e.is_empty() {
                        u64::MAX
                    } else {
                        e.parse::<u64>().map_err(|_| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!("invalid region end in '{item}'"),
                            )
                        })?
                    };
                    out.push(Self {
                        chrom: c.to_string(),
                        start,
                        end,
                    });
                } else {
                    let pos = rest.parse::<u64>().map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid region position in '{item}'"),
                        )
                    })?;
                    out.push(Self {
                        chrom: c.to_string(),
                        start: pos,
                        end: pos,
                    });
                }
            } else {
                out.push(Self {
                    chrom: item.to_string(),
                    start: 1,
                    end: u64::MAX,
                });
            }
        }
        Ok(out)
    }

    #[inline]
    pub fn overlaps(&self, chrom: &str, pos: u64, end_pos: u64) -> bool {
        self.chrom == chrom && pos <= self.end && end_pos >= self.start
    }
}

/// Resolves `-s <samples>` specification (comma list or `^excluded` prefix) to sample indices.
pub fn resolve_sample_indices(all_samples: &[String], spec: &str) -> io::Result<Vec<usize>> {
    if spec == "-" {
        return Ok((0..all_samples.len()).collect());
    }
    let (exclude, body) = if let Some(rest) = spec.strip_prefix('^') {
        (true, rest)
    } else {
        (false, spec)
    };
    let names: Vec<&str> = body
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .collect();
    if exclude {
        let mut idxs = Vec::new();
        for (i, s) in all_samples.iter().enumerate() {
            if !names.iter().any(|&n| n == s) {
                idxs.push(i);
            }
        }
        Ok(idxs)
    } else {
        let mut idxs = Vec::with_capacity(names.len());
        for &n in &names {
            if let Some(pos) = all_samples.iter().position(|s| s == n) {
                idxs.push(pos);
            } else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("sample '{n}' not found in VCF header"),
                ));
            }
        }
        Ok(idxs)
    }
}

/// Parses a genotype string (`0/1`, `1|2`, `./.`, `1`) into allele indices (`None` for `.`).
#[inline]
pub fn parse_gt_alleles(gt: &str) -> Vec<Option<usize>> {
    let mut out = Vec::with_capacity(2);
    for tok in gt.split(|c| c == '/' || c == '|') {
        if tok == "." || tok.is_empty() {
            out.push(None);
        } else {
            out.push(tok.parse::<usize>().ok());
        }
    }
    out
}

/// Parses `-v`/`-V` variant type list (`snps,indels,mnps,other,ref`).
pub fn parse_type_mask(spec: &str) -> io::Result<u8> {
    let mut mask = 0u8;
    for tok in spec.split(',') {
        match tok.trim().to_ascii_lowercase().as_str() {
            "snp" | "snps" => mask |= SiteTypes::SNP,
            "indel" | "indels" => mask |= SiteTypes::INDEL,
            "mnp" | "mnps" => mask |= SiteTypes::MNP,
            "other" | "others" => mask |= SiteTypes::OTHER,
            "ref" => mask |= SiteTypes::REF,
            "" => {}
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown variant type '{other}'"),
                ));
            }
        }
    }
    Ok(mask)
}
