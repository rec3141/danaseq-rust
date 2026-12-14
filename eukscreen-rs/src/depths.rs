//! Optional per-contig depth table for organelle high-copy-number detection.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct DepthTable {
    pub depths: HashMap<String, f64>,
    pub median_depth: f64,
}

impl DepthTable {
    /// Parses either MetaBAT2 `depths.txt` (`contigName\tcontigLen\ttotalAvgDepth\t...`)
    /// or a generic 2-column TSV (`contig\tdepth`).
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let file = File::open(path)
            .map_err(|e| format!("failed to open depths {}: {}", path.display(), e))?;
        let reader = BufReader::new(file);
        let mut depths = HashMap::new();
        let mut depth_col = 1usize;

        for (idx, line_res) in reader.lines().enumerate() {
            let line = line_res.map_err(|e| format!("error reading depths: {}", e))?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if idx == 0 {
                // Detect header row by checking whether column 1 or 2 parses as a number.
                if cols.len() >= 3 && cols[0].eq_ignore_ascii_case("contigName") {
                    depth_col = 2;
                    continue;
                }
                if cols.len() >= 2 && cols[1].parse::<f64>().is_err() {
                    if cols.len() >= 3 && cols[2].to_ascii_lowercase().contains("depth") {
                        depth_col = 2;
                    }
                    continue;
                }
            }
            if cols.len() > depth_col {
                if let Ok(d) = cols[depth_col].parse::<f64>() {
                    if d.is_finite() && d >= 0.0 {
                        depths.insert(cols[0].to_string(), d);
                    }
                }
            }
        }

        let mut vals: Vec<f64> = depths.values().copied().filter(|&v| v > 0.0).collect();
        vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let median_depth = if vals.is_empty() {
            1.0
        } else {
            vals[vals.len() / 2].max(1e-3)
        };

        Ok(Self {
            depths,
            median_depth,
        })
    }

    /// Returns contig depth normalized by assembly median depth, if present.
    pub fn relative_depth(&self, contig_id: &str) -> Option<f64> {
        self.depths
            .get(contig_id)
            .map(|&d| d / self.median_depth.max(1e-3))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn parses_metabat2_and_two_col_depths() {
        let p1 = std::env::temp_dir().join("eukscreen_test_metabat_depths.txt");
        {
            let mut f = File::create(&p1).unwrap();
            writeln!(f, "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var").unwrap();
            writeln!(f, "c1\t5000\t10.0\t10.0\t1.0").unwrap();
            writeln!(f, "c2\t6000\t20.0\t20.0\t2.0").unwrap();
            writeln!(f, "c3\t7000\t100.0\t100.0\t5.0").unwrap();
        }
        let dt = DepthTable::from_file(&p1).unwrap();
        assert!((dt.median_depth - 20.0).abs() < 1e-6);
        assert!((dt.relative_depth("c3").unwrap() - 5.0).abs() < 1e-6);
        let _ = std::fs::remove_file(&p1);

        let p2 = std::env::temp_dir().join("eukscreen_test_twocol_depths.tsv");
        {
            let mut f = File::create(&p2).unwrap();
            writeln!(f, "contig\tdepth").unwrap();
            writeln!(f, "x1\t5.0").unwrap();
            writeln!(f, "x2\t15.0").unwrap();
            writeln!(f, "x3\t75.0").unwrap();
        }
        let dt2 = DepthTable::from_file(&p2).unwrap();
        assert!((dt2.median_depth - 15.0).abs() < 1e-6);
        assert!((dt2.relative_depth("x3").unwrap() - 5.0).abs() < 1e-6);
        let _ = std::fs::remove_file(&p2);
    }
}
