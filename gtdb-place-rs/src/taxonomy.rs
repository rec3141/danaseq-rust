//! 7-rank GTDB taxonomy representation, LCA computation, and RED rank calibration.

/// GTDB standard 7-rank prefixes from domain (`0`) to species (`6`).
pub const RANK_PREFIXES: [&str; 7] = ["d__", "p__", "c__", "o__", "f__", "g__", "s__"];

/// Median RED values by taxonomic rank from GTDB r232 (`bac120`).
pub const RED_BAC_R232: [f64; 7] = [
    0.0000, // d__
    0.3400, // p__
    0.4764, // c__
    0.6467, // o__
    0.7973, // f__
    0.9438, // g__
    1.0000, // s__
];

/// Median RED values by taxonomic rank from GTDB r232 (`ar53`).
pub const RED_ARC_R232: [f64; 7] = [
    0.0000, // d__
    0.2859, // p__
    0.4285, // c__
    0.5692, // o__
    0.7588, // f__
    0.9251, // g__
    1.0000, // s__
];

/// Top-level biological domain.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Domain {
    Bacteria = 0,
    Archaea = 1,
    Eukaryota = 2,
    Unknown = 3,
}

impl Domain {
    pub fn as_u8(self) -> u8 {
        self as u8
    }

    pub fn from_u8(v: u8) -> Self {
        match v {
            0 => Domain::Bacteria,
            1 => Domain::Archaea,
            2 => Domain::Eukaryota,
            _ => Domain::Unknown,
        }
    }

    pub fn gtdb_label(self) -> &'static str {
        match self {
            Domain::Bacteria => "d__Bacteria",
            Domain::Archaea => "d__Archaea",
            Domain::Eukaryota => "d__Eukaryota",
            Domain::Unknown => "Unclassified",
        }
    }

    pub fn empty_lineage_string(self) -> String {
        match self {
            Domain::Unknown => "Unclassified".to_string(),
            _ => format!("{};p__;c__;o__;f__;g__;s__", self.gtdb_label()),
        }
    }
}

/// Parsed 7-rank GTDB lineage (`d__`, `p__`, `c__`, `o__`, `f__`, `g__`, `s__`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TaxLineage {
    pub ranks: [String; 7],
}

impl TaxLineage {
    /// Parses a semicolon-delimited 7-rank GTDB taxonomy string.
    pub fn parse(raw: &str) -> Result<Self, String> {
        let mut ranks = [
            "d__".to_string(),
            "p__".to_string(),
            "c__".to_string(),
            "o__".to_string(),
            "f__".to_string(),
            "g__".to_string(),
            "s__".to_string(),
        ];
        let parts: Vec<&str> = raw.trim().split(';').map(|s| s.trim()).collect();
        if parts.is_empty() || parts[0].is_empty() {
            return Err(format!("empty taxonomy string: '{}'", raw));
        }
        for (i, part) in parts.iter().enumerate() {
            if i >= 7 {
                break;
            }
            if part.starts_with(RANK_PREFIXES[i]) {
                ranks[i] = (*part).to_string();
            } else if part.is_empty() {
                ranks[i] = RANK_PREFIXES[i].to_string();
            } else {
                ranks[i] = format!("{}{}", RANK_PREFIXES[i], part);
            }
        }
        Ok(Self { ranks })
    }

    /// Returns the domain encoded in rank 0.
    pub fn domain(&self) -> Domain {
        match self.ranks[0].as_str() {
            "d__Bacteria" => Domain::Bacteria,
            "d__Archaea" => Domain::Archaea,
            "d__Eukaryota" => Domain::Eukaryota,
            _ => Domain::Unknown,
        }
    }

    /// Formats the full 7-rank semicolon-delimited taxonomy string.
    pub fn to_gtdb_string(&self) -> String {
        self.ranks.join(";")
    }

    /// Truncates the lineage to `max_rank` (`0..=6`), leaving lower ranks as empty prefixes
    /// (e.g., `max_rank = 5` yields `...;g__Escherichia;s__`).
    pub fn truncate_to_rank(&self, max_rank: usize) -> String {
        let mut out = Vec::with_capacity(7);
        for i in 0..7 {
            if i <= max_rank {
                out.push(self.ranks[i].as_str());
            } else {
                out.push(RANK_PREFIXES[i]);
            }
        }
        out.join(";")
    }

    /// Returns whether rank `idx` carries a non-empty taxon name.
    pub fn has_rank(&self, idx: usize) -> bool {
        idx < 7 && self.ranks[idx].len() > RANK_PREFIXES[idx].len()
    }

    /// Returns the deepest rank index shared identically between `self` and `other`.
    pub fn lca_rank(&self, other: &Self) -> Option<usize> {
        let mut deepest = None;
        for i in 0..7 {
            if self.has_rank(i) && self.ranks[i] == other.ranks[i] {
                deepest = Some(i);
            } else {
                break;
            }
        }
        deepest
    }
}

/// Calibrated AAI rank thresholds used for Tier-2 marker/proteome placement.
#[derive(Debug, Clone, Copy)]
pub struct RankThresholds {
    pub genus_aai: f64,
    pub family_aai: f64,
    pub order_aai: f64,
    pub class_aai: f64,
    pub phylum_aai: f64,
}

impl Default for RankThresholds {
    fn default() -> Self {
        Self {
            genus_aai: 65.0,
            family_aai: 50.0,
            order_aai: 42.0,
            class_aai: 38.0,
            phylum_aai: 32.0,
        }
    }
}

impl RankThresholds {
    /// Returns the highest supported rank index (`0=d__, 1=p__, 2=c__, 3=o__, 4=f__, 5=g__`)
    /// for a Tier-2 AAI value. Species (`6`) is reserved exclusively for Tier-1 ANI placement.
    pub fn max_rank_for_aai(&self, aai: f64) -> usize {
        if aai >= self.genus_aai {
            5
        } else if aai >= self.family_aai {
            4
        } else if aai >= self.order_aai {
            3
        } else if aai >= self.class_aai {
            2
        } else if aai >= self.phylum_aai {
            1
        } else {
            0
        }
    }

    /// Estimates a RED value in `[0.0, 1.0]` by piecewise-linear interpolation between
    /// GTDB r232 median RED rank anchors mapped to the calibrated AAI cutoffs.
    pub fn estimate_red(&self, aai: f64, domain: Domain) -> f64 {
        let red_anchors = match domain {
            Domain::Archaea => &RED_ARC_R232,
            _ => &RED_BAC_R232,
        };
        let aai_anchors = [
            25.0,
            self.phylum_aai,
            self.class_aai,
            self.order_aai,
            self.family_aai,
            self.genus_aai,
            95.0,
        ];
        if aai <= aai_anchors[0] {
            return 0.0;
        }
        if aai >= aai_anchors[6] {
            return 1.0;
        }
        for i in 0..6 {
            if aai >= aai_anchors[i] && aai <= aai_anchors[i + 1] {
                let span = (aai_anchors[i + 1] - aai_anchors[i]).max(1e-6);
                let frac = (aai - aai_anchors[i]) / span;
                return (red_anchors[i] + frac * (red_anchors[i + 1] - red_anchors[i]))
                    .clamp(0.0, 1.0);
            }
        }
        0.0
    }
}
