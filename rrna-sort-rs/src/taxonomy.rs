//! SILVA/Rfam header parsing, prefix-trie LCA taxonomy, and Yarza 2014 rank classification.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::path::Path;

/// Canonical rRNA subunit categories matching barrnap and danaSeq conventions.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum RrnaType {
    R16S = 0,
    R23S = 1,
    R18S = 2,
    R28S = 3,
    R5S = 4,
    R5_8S = 5,
    Unknown = 6,
}

impl RrnaType {
    #[inline]
    pub fn from_u8(v: u8) -> Self {
        match v {
            0 => RrnaType::R16S,
            1 => RrnaType::R23S,
            2 => RrnaType::R18S,
            3 => RrnaType::R28S,
            4 => RrnaType::R5S,
            5 => RrnaType::R5_8S,
            _ => RrnaType::Unknown,
        }
    }

    #[inline]
    pub fn bit(self) -> u8 {
        1u8 << (self as u8)
    }

    pub fn name(self) -> &'static str {
        match self {
            RrnaType::R16S => "16S_rRNA",
            RrnaType::R23S => "23S_rRNA",
            RrnaType::R18S => "18S_rRNA",
            RrnaType::R28S => "28S_rRNA",
            RrnaType::R5S => "5S_rRNA",
            RrnaType::R5_8S => "5.8S_rRNA",
            RrnaType::Unknown => "rRNA",
        }
    }

    pub fn product(self) -> &'static str {
        match self {
            RrnaType::R16S => "16S ribosomal RNA",
            RrnaType::R23S => "23S ribosomal RNA",
            RrnaType::R18S => "18S ribosomal RNA",
            RrnaType::R28S => "28S ribosomal RNA",
            RrnaType::R5S => "5S ribosomal RNA",
            RrnaType::R5_8S => "5.8S ribosomal RNA",
            RrnaType::Unknown => "ribosomal RNA",
        }
    }

    /// Expected full-length gene size in bp (matches danaSeq `parse_rrna_results.py`).
    pub fn expected_len(self) -> usize {
        match self {
            RrnaType::R16S => 1542,
            RrnaType::R23S => 2904,
            RrnaType::R18S => 1800,
            RrnaType::R28S => 3400,
            RrnaType::R5S => 120,
            RrnaType::R5_8S => 157,
            RrnaType::Unknown => 1500,
        }
    }

    pub fn is_ssu(self) -> bool {
        matches!(self, RrnaType::R16S | RrnaType::R18S)
    }

    pub fn is_lsu(self) -> bool {
        matches!(self, RrnaType::R23S | RrnaType::R28S)
    }
}

/// Taxonomic domain / kingdom categories matching barrnap.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Kingdom {
    Bacteria = 0,
    Archaea = 1,
    Eukaryota = 2,
    Unknown = 3,
}

impl Kingdom {
    #[inline]
    pub fn from_u8(v: u8) -> Self {
        match v {
            0 => Kingdom::Bacteria,
            1 => Kingdom::Archaea,
            2 => Kingdom::Eukaryota,
            _ => Kingdom::Unknown,
        }
    }

    #[inline]
    pub fn bit(self) -> u8 {
        match self {
            Kingdom::Bacteria => 1,
            Kingdom::Archaea => 2,
            Kingdom::Eukaryota => 4,
            Kingdom::Unknown => 0,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Kingdom::Bacteria => "Bacteria",
            Kingdom::Archaea => "Archaea",
            Kingdom::Eukaryota => "Eukaryota",
            Kingdom::Unknown => "Unknown",
        }
    }
}

/// Parse accession, taxonomy lineage, rRNA subunit type, and kingdom from a reference header.
pub fn parse_ref_header(
    header: &str,
    source_filename: &str,
    seq_len: usize,
) -> (String, String, RrnaType, Kingdom) {
    let trimmed = header.trim();
    let (acc, rest) = match trimmed.find(|c: char| c.is_ascii_whitespace()) {
        Some(idx) => (&trimmed[..idx], trimmed[idx..].trim()),
        None => (trimmed, ""),
    };

    // Detect semicolon-delimited SILVA/PR2/GTDB-style taxonomy lineage.
    let lineage = if rest.contains(';') {
        // Strip leading descriptor tokens if present before "Bacteria;"/"Archaea;"/"Eukaryota;"
        if let Some(pos) = rest
            .find("Bacteria;")
            .or_else(|| rest.find("Archaea;"))
            .or_else(|| rest.find("Eukaryota;"))
            .or_else(|| rest.find("d__"))
        {
            rest[pos..].trim().to_string()
        } else {
            rest.to_string()
        }
    } else {
        String::new()
    };

    let lower_all = format!("{trimmed} {source_filename}").to_ascii_lowercase();
    let kingdom = if lineage.starts_with("Bacteria")
        || lineage.starts_with("d__Bacteria")
        || lower_all.contains("bacteria")
        || lower_all.contains("_bac")
    {
        Kingdom::Bacteria
    } else if lineage.starts_with("Archaea")
        || lineage.starts_with("d__Archaea")
        || lower_all.contains("archaea")
        || lower_all.contains("_arc")
    {
        Kingdom::Archaea
    } else if lineage.starts_with("Eukaryota")
        || lineage.starts_with("d__Eukaryota")
        || lower_all.contains("eukaryot")
        || lower_all.contains("_euk")
    {
        Kingdom::Eukaryota
    } else {
        Kingdom::Unknown
    };

    let rrna_type = if lower_all.contains("5.8s") || lower_all.contains("5_8s") || lower_all.contains("rf00002") {
        RrnaType::R5_8S
    } else if lower_all.contains("5s_rrna")
        || lower_all.contains("5s ribosomal")
        || lower_all.contains("rf00001")
        || lower_all.contains("5s.")
        || lower_all.contains("_5s")
        || (90..=145).contains(&seq_len)
    {
        RrnaType::R5S
    } else if lower_all.contains("16s") {
        RrnaType::R16S
    } else if lower_all.contains("18s") {
        RrnaType::R18S
    } else if lower_all.contains("23s") {
        RrnaType::R23S
    } else if lower_all.contains("28s") {
        RrnaType::R28S
    } else if lower_all.contains("ssuref") || lower_all.contains("ssu_") || lower_all.contains("_ssu") {
        if kingdom == Kingdom::Eukaryota {
            RrnaType::R18S
        } else {
            RrnaType::R16S
        }
    } else if lower_all.contains("lsuref") || lower_all.contains("lsu_") || lower_all.contains("_lsu") {
        if kingdom == Kingdom::Eukaryota {
            RrnaType::R28S
        } else {
            RrnaType::R23S
        }
    } else if (146..=180).contains(&seq_len) {
        RrnaType::R5_8S
    } else if (700..=2100).contains(&seq_len) {
        if kingdom == Kingdom::Eukaryota {
            RrnaType::R18S
        } else {
            RrnaType::R16S
        }
    } else if (2101..=5500).contains(&seq_len) {
        if kingdom == Kingdom::Eukaryota {
            RrnaType::R28S
        } else {
            RrnaType::R23S
        }
    } else {
        RrnaType::Unknown
    };

    (acc.to_string(), lineage, rrna_type, kingdom)
}

/// Compact prefix-trie taxonomy table supporting O(depth) online LCA queries.
#[derive(Clone, Debug)]
pub struct TaxNode {
    pub parent: u32,
    pub depth: u8,
    pub name: String,
}

#[derive(Clone, Debug)]
pub struct TaxonomyTree {
    pub nodes: Vec<TaxNode>,
    child_map: HashMap<(u32, String), u32>,
}

impl TaxonomyTree {
    pub fn new() -> Self {
        Self {
            nodes: vec![TaxNode {
                parent: 0,
                depth: 0,
                name: String::new(),
            }],
            child_map: HashMap::new(),
        }
    }

    /// Intern a semicolon-delimited lineage and return its leaf taxonomy node ID.
    /// Returns `0` for empty lineages.
    pub fn intern_lineage(&mut self, lineage: &str) -> u32 {
        let mut cur = 0u32;
        for raw_tok in lineage.split(';') {
            let tok = raw_tok.trim();
            if tok.is_empty() {
                continue;
            }
            if let Some(&child) = self.child_map.get(&(cur, tok.to_string())) {
                cur = child;
            } else {
                // Guard against exceeding 20-bit tax_id space (1,048,575 nodes)
                if self.nodes.len() >= (1 << 20) - 2 {
                    break;
                }
                let id = self.nodes.len() as u32;
                let depth = self.nodes[cur as usize].depth.saturating_add(1);
                let name = tok.to_string();
                self.nodes.push(TaxNode {
                    parent: cur,
                    depth,
                    name: name.clone(),
                });
                self.child_map.insert((cur, name), id);
                cur = id;
            }
        }
        cur
    }

    /// Compute the Lowest Common Ancestor of two taxonomy node IDs.
    /// Returns the known node if the other is `0` (unclassified); returns `0` if both are `0`.
    #[inline]
    pub fn lca(&self, mut a: u32, mut b: u32) -> u32 {
        if a == 0 {
            return b;
        }
        if b == 0 {
            return a;
        }
        if a == b {
            return a;
        }
        let mut da = self.nodes[a as usize].depth;
        let mut db = self.nodes[b as usize].depth;
        while da > db {
            a = self.nodes[a as usize].parent;
            da -= 1;
        }
        while db > da {
            b = self.nodes[b as usize].parent;
            db -= 1;
        }
        while a != b {
            a = self.nodes[a as usize].parent;
            b = self.nodes[b as usize].parent;
        }
        a
    }

    /// Reconstruct the lineage token path from domain down to `tax_id`.
    pub fn lineage_tokens(&self, mut tax_id: u32) -> Vec<&str> {
        let mut rev = Vec::new();
        while tax_id != 0 && (tax_id as usize) < self.nodes.len() {
            let n = &self.nodes[tax_id as usize];
            rev.push(n.name.as_str());
            if n.parent == tax_id {
                break;
            }
            tax_id = n.parent;
        }
        rev.reverse();
        rev
    }

    /// Reconstruct semicolon-delimited lineage string (`"unclassified"` for node 0).
    pub fn lineage_string(&self, tax_id: u32) -> String {
        let toks = self.lineage_tokens(tax_id);
        if toks.is_empty() {
            "unclassified".to_string()
        } else {
            toks.join(";")
        }
    }

    pub fn write_binary<W: Write>(&self, w: &mut W) -> io::Result<()> {
        w.write_all(&(self.nodes.len() as u32).to_le_bytes())?;
        for node in &self.nodes {
            w.write_all(&node.parent.to_le_bytes())?;
            w.write_all(&[node.depth])?;
            let nb = node.name.as_bytes();
            w.write_all(&(nb.len() as u16).to_le_bytes())?;
            w.write_all(nb)?;
        }
        Ok(())
    }

    pub fn read_binary<R: Read>(r: &mut R) -> io::Result<Self> {
        let mut u32_buf = [0u8; 4];
        r.read_exact(&mut u32_buf)?;
        let n = u32::from_le_bytes(u32_buf) as usize;
        let mut nodes = Vec::with_capacity(n);
        for _ in 0..n {
            r.read_exact(&mut u32_buf)?;
            let parent = u32::from_le_bytes(u32_buf);
            let mut d_buf = [0u8; 1];
            r.read_exact(&mut d_buf)?;
            let mut len_buf = [0u8; 2];
            r.read_exact(&mut len_buf)?;
            let slen = u16::from_le_bytes(len_buf) as usize;
            let mut sb = vec![0u8; slen];
            r.read_exact(&mut sb)?;
            let name = String::from_utf8(sb)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            nodes.push(TaxNode {
                parent,
                depth: d_buf[0],
                name,
            });
        }
        Ok(Self {
            nodes,
            child_map: HashMap::new(),
        })
    }
}

/// Yarza et al. (2014) rank classification matching danaSeq `classify_rrna.py`.
pub const RANKS: [&str; 6] = ["domain", "phylum", "class", "order", "family", "genus"];
pub const RANK_CUTOFFS: [f64; 6] = [0.0, 75.0, 78.5, 82.0, 86.5, 94.5];

/// Normalize SILVA lineage tokens to the 6 standard ranks (matching `classify_rrna.py`).
pub fn ranks_of<'a>(lineage: &[&'a str]) -> Vec<&'a str> {
    if lineage.is_empty() {
        return Vec::new();
    }
    if lineage[0] == "Bacteria" || lineage[0] == "Archaea" {
        return lineage.iter().take(6).copied().collect();
    }
    if lineage.len() <= 6 {
        return lineage.to_vec();
    }
    let mut out: Vec<&str> = lineage.iter().take(5).copied().collect();
    out.push(lineage[lineage.len() - 2]);
    out
}

/// Accumulates per-rank taxonomic read counts for `--tax-out`.
#[derive(Default)]
pub struct RrnaTaxAccumulator {
    pub total_reads: u64,
    pub unclassified: u64,
    pub counts: [HashMap<String, u64>; 6],
}

impl RrnaTaxAccumulator {
    pub fn record_classified(&mut self, lineage: &[&str], identity_pct: f64) {
        self.total_reads += 1;
        let lin = ranks_of(lineage);
        if lin.is_empty() {
            self.unclassified += 1;
            return;
        }
        for i in 0..6 {
            if i >= lin.len() || identity_pct < RANK_CUTOFFS[i] {
                let label = if i == 0 {
                    "unclassified".to_string()
                } else {
                    format!("{};unclassified", lin[..i].join(";"))
                };
                for r in i..6 {
                    *self.counts[r].entry(label.clone()).or_insert(0) += 1;
                }
                return;
            }
            let prefix = lin[..=i].join(";");
            *self.counts[i].entry(prefix).or_insert(0) += 1;
        }
    }

    pub fn record_unclassified(&mut self) {
        self.total_reads += 1;
        self.unclassified += 1;
    }

    pub fn write_tsv<P: AsRef<Path>>(&self, path: P, sample: &str) -> io::Result<()> {
        let mut w = BufWriter::new(File::create(path)?);
        writeln!(w, "# sample\t{sample}")?;
        writeln!(w, "# reads\t{}", self.total_reads)?;
        writeln!(w, "# unclassified\t{}", self.unclassified)?;
        writeln!(w, "rank\tlineage\treads")?;
        for (i, rank) in RANKS.iter().enumerate() {
            let mut entries: Vec<(&String, &u64)> = self.counts[i].iter().collect();
            entries.sort_by(|a, b| b.1.cmp(a.1).then_with(|| a.0.cmp(b.0)));
            for (lin, c) in entries {
                writeln!(w, "{rank}\t{lin}\t{c}")?;
            }
        }
        w.flush()
    }
}
