use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

pub const RANK_PREFIXES: [&str; 7] = ["d", "p", "c", "o", "f", "g", "s"];

/// Seven-rank GTDB taxonomic lineage (`d, p, c, o, f, g, s`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Lineage {
    pub ranks: [String; 7],
}

impl Lineage {
    /// Parses a GTDB lineage in either `d__...;p__...` or `d:...;p:...` form.
    /// Drops non-standard ranks such as `k:` (kingdom) to match danaSeq conventions.
    pub fn parse(raw: &str) -> Self {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.eq_ignore_ascii_case("unclassified") {
            return Self::default();
        }
        let mut out = Self::default();
        for token in trimmed.split(';') {
            let tok = token.trim();
            if tok.is_empty() {
                continue;
            }
            let (prefix, name) = if let Some((p, n)) = tok.split_once("__") {
                (p.trim(), n.trim())
            } else if let Some((p, n)) = tok.split_once(':') {
                (p.trim(), n.trim())
            } else {
                continue;
            };
            if name.is_empty() {
                continue;
            }
            if let Some(idx) = rank_index(prefix) {
                out.ranks[idx] = name.to_string();
            }
        }
        out
    }

    pub fn is_empty(&self) -> bool {
        self.ranks.iter().all(|r| r.is_empty())
    }

    /// Formats all seven ranks as `d__...;p__...;c__...;o__...;f__...;g__...;s__...`,
    /// or `"Unclassified"` if no ranks are populated.
    pub fn format_gtdb(&self) -> String {
        if self.is_empty() {
            return "Unclassified".to_string();
        }
        let mut out = String::with_capacity(96);
        for (i, prefix) in RANK_PREFIXES.iter().enumerate() {
            if i > 0 {
                out.push(';');
            }
            out.push_str(prefix);
            out.push_str("__");
            out.push_str(&self.ranks[i]);
        }
        out
    }

    /// Returns the deepest populated taxon name and its rank index (`0=d..6=s`).
    pub fn deepest(&self) -> Option<(usize, &str)> {
        for i in (0..7).rev() {
            if !self.ranks[i].is_empty() {
                return Some((i, self.ranks[i].as_str()));
            }
        }
        None
    }

    /// Computes the Lowest Common Ancestor across one or more lineages.
    /// Stops at the first rank where any lineage differs or is empty.
    pub fn lca(lineages: &[&Lineage]) -> Self {
        if lineages.is_empty() {
            return Self::default();
        }
        let mut out = Self::default();
        for rank_idx in 0..7 {
            let first = &lineages[0].ranks[rank_idx];
            if first.is_empty() {
                break;
            }
            if lineages[1..].iter().all(|lin| &lin.ranks[rank_idx] == first) {
                out.ranks[rank_idx] = first.clone();
            } else {
                break;
            }
        }
        out
    }
}

fn rank_index(prefix: &str) -> Option<usize> {
    match prefix {
        "d" | "D" => Some(0),
        "p" | "P" => Some(1),
        "c" | "C" => Some(2),
        "o" | "O" => Some(3),
        "f" | "F" => Some(4),
        "g" | "G" => Some(5),
        "s" | "S" => Some(6),
        _ => None,
    }
}

/// Loads a `genome_id\tlineage` (or optional 3-column `genome_id\tref_name\tlineage`) TSV.
pub fn load_taxonomy_tsv(
    path: &Path,
) -> Result<(HashMap<String, Lineage>, HashMap<String, String>), String> {
    let f = File::open(path)
        .map_err(|e| format!("Failed to open taxonomy TSV {}: {}", path.display(), e))?;
    let reader = BufReader::new(f);
    let mut lineages = HashMap::new();
    let mut names = HashMap::new();

    for (line_no, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("Taxonomy read error: {}", e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        if line_no == 0
            && (cols[0].eq_ignore_ascii_case("genome_id")
                || cols[0].eq_ignore_ascii_case("id")
                || cols[0].eq_ignore_ascii_case("genome"))
        {
            continue;
        }
        let gid = cols[0].trim().to_string();
        if cols.len() >= 3 {
            let display = cols[1].trim();
            if !display.is_empty() {
                names.insert(gid.clone(), display.to_string());
            }
            lineages.insert(gid, Lineage::parse(cols[2]));
        } else {
            lineages.insert(gid, Lineage::parse(cols[1]));
        }
    }
    Ok((lineages, names))
}
