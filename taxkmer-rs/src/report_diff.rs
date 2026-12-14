//! Kraken2 6-column `--report` parser and differential comparison utility.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct ReportRow {
    pub pct: f64,
    pub clade_reads: u64,
    pub taxon_reads: u64,
    pub rank_code: String,
    pub taxid: u32,
    pub name: String,
    pub depth: usize,
}

pub fn parse_kraken_report(path: &Path) -> io::Result<Vec<ReportRow>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut rows = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        let pct: f64 = cols[0].trim().parse().unwrap_or(0.0);
        let clade_reads: u64 = cols[1].trim().parse().unwrap_or(0);
        let taxon_reads: u64 = cols[2].trim().parse().unwrap_or(0);
        let rank_code = cols[3].trim().to_string();
        let taxid: u32 = cols[4].trim().parse().unwrap_or(0);
        let raw_name = cols[5];
        let trimmed = raw_name.trim_start_matches(' ');
        let spaces = raw_name.len() - trimmed.len();
        rows.push(ReportRow {
            pct,
            clade_reads,
            taxon_reads,
            rank_code,
            taxid,
            name: trimmed.trim().to_string(),
            depth: spaces / 2,
        });
    }
    Ok(rows)
}

#[derive(Clone, Debug)]
pub struct RankDiffSummary {
    pub rank: String,
    pub l1_pct: f64,
    pub bray_curtis: f64,
    pub jsd_bits: f64,
    pub taxa_a: usize,
    pub taxa_b: usize,
    pub shared_taxa: usize,
}

#[derive(Clone, Debug)]
pub struct TaxonDelta {
    pub rank: String,
    pub taxid: u32,
    pub name: String,
    pub pct_a: f64,
    pub pct_b: f64,
    pub delta_pct: f64,
    pub clade_a: u64,
    pub clade_b: u64,
}

pub fn compare_reports(
    rows_a: &[ReportRow],
    rows_b: &[ReportRow],
    ranks: &[&str],
) -> (Vec<RankDiffSummary>, Vec<TaxonDelta>) {
    let mut summaries = Vec::new();
    let mut all_deltas = Vec::new();

    for &rank in ranks {
        let mut map_a: HashMap<u32, &ReportRow> = HashMap::new();
        let mut map_b: HashMap<u32, &ReportRow> = HashMap::new();
        for r in rows_a {
            if r.rank_code == rank {
                map_a.insert(r.taxid, r);
            }
        }
        for r in rows_b {
            if r.rank_code == rank {
                map_b.insert(r.taxid, r);
            }
        }

        let mut union_keys: BTreeMap<u32, String> = BTreeMap::new();
        for (&tid, r) in &map_a {
            union_keys.insert(tid, r.name.clone());
        }
        for (&tid, r) in &map_b {
            union_keys.entry(tid).or_insert_with(|| r.name.clone());
        }

        let sum_a: f64 = map_a.values().map(|r| r.pct).sum();
        let sum_b: f64 = map_b.values().map(|r| r.pct).sum();

        let mut l1_pct = 0.0f64;
        let mut min_sum = 0.0f64;
        let mut shared = 0usize;
        let mut jsd = 0.0f64;

        for (tid, name) in union_keys {
            let ra = map_a.get(&tid).copied();
            let rb = map_b.get(&tid).copied();
            let pa = ra.map(|r| r.pct).unwrap_or(0.0);
            let pb = rb.map(|r| r.pct).unwrap_or(0.0);
            let ca = ra.map(|r| r.clade_reads).unwrap_or(0);
            let cb = rb.map(|r| r.clade_reads).unwrap_or(0);
            if ra.is_some() && rb.is_some() {
                shared += 1;
            }
            l1_pct += (pa - pb).abs();
            min_sum += pa.min(pb);

            let qa = if sum_a > 0.0 { pa / sum_a } else { 0.0 };
            let qb = if sum_b > 0.0 { pb / sum_b } else { 0.0 };
            let m = 0.5 * (qa + qb);
            if qa > 0.0 && m > 0.0 {
                jsd += 0.5 * qa * (qa / m).log2();
            }
            if qb > 0.0 && m > 0.0 {
                jsd += 0.5 * qb * (qb / m).log2();
            }

            if (pa - pb).abs() > 1e-9 || ca != cb {
                all_deltas.push(TaxonDelta {
                    rank: rank.to_string(),
                    taxid: tid,
                    name,
                    pct_a: pa,
                    pct_b: pb,
                    delta_pct: pb - pa,
                    clade_a: ca,
                    clade_b: cb,
                });
            }
        }

        let bc = if sum_a + sum_b > 0.0 {
            1.0 - (2.0 * min_sum) / (sum_a + sum_b)
        } else {
            0.0
        };

        summaries.push(RankDiffSummary {
            rank: rank.to_string(),
            l1_pct,
            bray_curtis: bc.clamp(0.0, 1.0),
            jsd_bits: jsd.max(0.0),
            taxa_a: map_a.len(),
            taxa_b: map_b.len(),
            shared_taxa: shared,
        });
    }

    all_deltas.sort_by(|a, b| {
        b.delta_pct
            .abs()
            .partial_cmp(&a.delta_pct.abs())
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.taxid.cmp(&b.taxid))
    });

    (summaries, all_deltas)
}

pub fn run_report_diff<W: Write>(
    path_a: &Path,
    path_b: &Path,
    top_n: usize,
    out: &mut W,
) -> io::Result<()> {
    let rows_a = parse_kraken_report(path_a)?;
    let rows_b = parse_kraken_report(path_b)?;
    let ranks = ["U", "D", "P", "C", "O", "F", "G", "S", "S1"];
    let (summaries, deltas) = compare_reports(&rows_a, &rows_b, &ranks);

    writeln!(
        out,
        "# Rank summary ({} vs {})",
        path_a.display(),
        path_b.display()
    )?;
    writeln!(
        out,
        "rank\ttaxa_a\ttaxa_b\tshared\tl1_pct\tbray_curtis\tjsd_bits"
    )?;
    for s in &summaries {
        if s.taxa_a == 0 && s.taxa_b == 0 {
            continue;
        }
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{:.4}\t{:.6}\t{:.6}",
            s.rank, s.taxa_a, s.taxa_b, s.shared_taxa, s.l1_pct, s.bray_curtis, s.jsd_bits
        )?;
    }

    writeln!(out, "\n# Top taxon deltas (max {top_n})")?;
    writeln!(
        out,
        "rank\ttaxid\tname\tpct_a\tpct_b\tdelta_pct\tclade_a\tclade_b"
    )?;
    for d in deltas.iter().take(top_n) {
        writeln!(
            out,
            "{}\t{}\t{}\t{:.2}\t{:.2}\t{:+.2}\t{}\t{}",
            d.rank, d.taxid, d.name, d.pct_a, d.pct_b, d.delta_pct, d.clade_a, d.clade_b
        )?;
    }
    Ok(())
}
