//! Output writers for `cluster` (`_cluster.tsv`, `_rep.fa`, `_summary.json`) and
//! `derep-genes` (`gene_catalog.fa`, `sample_to_cluster.tsv`, `derep_summary.json`),
//! plus Linux peak RSS reporting.

use crate::fasta::SeqDb;
use crate::linclust::{ClusterOutput, LinclustConfig};
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// Summary metrics computed from a clustering result.
#[derive(Debug, Clone)]
pub struct ClusterStats {
    pub input_seqs: usize,
    pub num_clusters: usize,
    pub compression_ratio: f64,
    pub reduction_pct: f64,
    pub singleton_count: usize,
    pub largest_cluster_size: usize,
    pub largest_cluster_rep: String,
    pub clusters: Vec<(u32, Vec<u32>)>,
}

/// Groups sequence indices by representative, ordered deterministically by descending
/// cluster size and ascending representative index.
pub fn summarize_clusters(db: &SeqDb, out: &ClusterOutput) -> ClusterStats {
    let n = db.len();
    let mut by_rep: HashMap<u32, Vec<u32>> = HashMap::new();
    for (i, &r) in out.rep_of.iter().enumerate() {
        by_rep.entry(r).or_default().push(i as u32);
    }

    let mut clusters: Vec<(u32, Vec<u32>)> = by_rep
        .into_iter()
        .map(|(rep, mut members)| {
            // Put representative first, followed by members in ascending seq_id order.
            members.sort_unstable();
            if let Some(pos) = members.iter().position(|&x| x == rep) {
                members.swap(0, pos);
                members[1..].sort_unstable();
            }
            (rep, members)
        })
        .collect();

    clusters.sort_unstable_by(|a, b| b.1.len().cmp(&a.1.len()).then_with(|| a.0.cmp(&b.0)));

    let num_clusters = clusters.len();
    let compression_ratio = if num_clusters > 0 {
        n as f64 / num_clusters as f64
    } else {
        0.0
    };
    let reduction_pct = if n > 0 {
        100.0 * (1.0 - num_clusters as f64 / n as f64)
    } else {
        0.0
    };
    let singleton_count = clusters.iter().filter(|(_, m)| m.len() == 1).count();
    let (largest_cluster_size, largest_cluster_rep) = clusters
        .first()
        .map(|(rep, m)| (m.len(), db.ids[*rep as usize].clone()))
        .unwrap_or_else(|| (0, String::new()));

    ClusterStats {
        input_seqs: n,
        num_clusters,
        compression_ratio,
        reduction_pct,
        singleton_count,
        largest_cluster_size,
        largest_cluster_rep,
        clusters,
    }
}

/// Reads process peak resident set size (`VmHWM`) in MiB from `/proc/self/status`.
pub fn peak_rss_mb() -> f64 {
    if let Ok(text) = fs::read_to_string("/proc/self/status") {
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(kb_str) = rest.split_whitespace().next() {
                    if let Ok(kb) = kb_str.parse::<f64>() {
                        return kb / 1024.0;
                    }
                }
            }
        }
    }
    0.0
}

/// Escapes a string for JSON emission.
fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Writes FASTA records wrapped at 80 characters per line.
fn write_fasta_record<W: Write>(w: &mut W, header: &str, seq: &[u8]) -> io::Result<()> {
    w.write_all(b">")?;
    w.write_all(header.as_bytes())?;
    w.write_all(b"\n")?;
    for chunk in seq.chunks(80) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// Writes `<prefix>_cluster.tsv`, `<prefix>_rep.fa`, and `<prefix>_summary.json`.
pub fn write_cluster_outputs(
    out_prefix: &str,
    input_paths: &[String],
    db: &SeqDb,
    cfg: &LinclustConfig,
    out: &ClusterOutput,
    stats: &ClusterStats,
    wall_time_s: f64,
) -> io::Result<()> {
    if let Some(parent) = Path::new(out_prefix).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }

    let tsv_path = format!("{}_cluster.tsv", out_prefix);
    let rep_path = format!("{}_rep.fa", out_prefix);
    let json_path = format!("{}_summary.json", out_prefix);

    // 1. `<prefix>_cluster.tsv` (`rep_id\tmember_id`, MMseqs2 createtsv format).
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&tsv_path)?);
        for (rep, members) in &stats.clusters {
            let rep_id = db.ids[*rep as usize].as_bytes();
            for &m in members {
                w.write_all(rep_id)?;
                w.write_all(b"\t")?;
                w.write_all(db.ids[m as usize].as_bytes())?;
                w.write_all(b"\n")?;
            }
        }
        w.flush()?;
    }

    // 2. `<prefix>_rep.fa` (representative sequences FASTA).
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&rep_path)?);
        for (rep, _) in &stats.clusters {
            let idx = *rep as usize;
            write_fasta_record(&mut w, &db.headers[idx], db.raw_seq(idx))?;
        }
        w.flush()?;
    }

    // 3. `<prefix>_summary.json`.
    let rss_mb = peak_rss_mb();
    let first_input = input_paths.first().map(|s| s.as_str()).unwrap_or("");
    let inputs_json = input_paths
        .iter()
        .map(|s| json_escape(s))
        .collect::<Vec<_>>()
        .join(", ");
    let json = format!(
        concat!(
            "{{\n",
            "  \"input\": {},\n",
            "  \"inputs\": [{}],\n",
            "  \"seq_type\": {},\n",
            "  \"min_seq_id\": {:.4},\n",
            "  \"min_cov\": {:.4},\n",
            "  \"cov_mode\": {},\n",
            "  \"cluster_mode\": {},\n",
            "  \"kmer_per_seq\": {},\n",
            "  \"cascaded\": {},\n",
            "  \"threads\": {},\n",
            "  \"input_seqs\": {},\n",
            "  \"dropped_empty_seqs\": {},\n",
            "  \"total_residues\": {},\n",
            "  \"num_clusters\": {},\n",
            "  \"compression_ratio\": {:.4},\n",
            "  \"reduction_pct\": {:.2},\n",
            "  \"singleton_count\": {},\n",
            "  \"largest_cluster_size\": {},\n",
            "  \"largest_cluster_rep\": {},\n",
            "  \"exact_dups_collapsed\": {},\n",
            "  \"pass1_kmers\": {},\n",
            "  \"pass1_candidates\": {},\n",
            "  \"pass1_verified_edges\": {},\n",
            "  \"pass1_clusters\": {},\n",
            "  \"pass2_kmers\": {},\n",
            "  \"pass2_candidates\": {},\n",
            "  \"pass2_verified_edges\": {},\n",
            "  \"wall_time_s\": {:.4},\n",
            "  \"peak_rss_mb\": {:.2}\n",
            "}}\n"
        ),
        json_escape(first_input),
        inputs_json,
        json_escape(db.seq_type.as_str()),
        cfg.min_seq_id,
        cfg.min_cov,
        cfg.cov_mode.as_u8(),
        json_escape(cfg.cluster_mode.as_str()),
        cfg.kmer_per_seq,
        cfg.cascaded,
        cfg.threads,
        stats.input_seqs,
        db.dropped_empty,
        db.total_residues(),
        stats.num_clusters,
        stats.compression_ratio,
        stats.reduction_pct,
        stats.singleton_count,
        stats.largest_cluster_size,
        json_escape(&stats.largest_cluster_rep),
        out.exact_dups_collapsed,
        out.pass1_kmers,
        out.pass1_candidates,
        out.pass1_verified_edges,
        out.pass1_clusters,
        out.pass2_kmers,
        out.pass2_candidates,
        out.pass2_verified_edges,
        wall_time_s,
        rss_mb,
    );
    fs::write(&json_path, json)?;

    Ok(())
}

/// Writes `gene_catalog.fa`, `sample_to_cluster.tsv`, and `derep_summary.json` into `out_dir`.
pub fn write_derep_outputs(
    out_dir: &Path,
    sample_names: &[String],
    db: &SeqDb,
    cfg: &LinclustConfig,
    out: &ClusterOutput,
    stats: &ClusterStats,
    wall_time_s: f64,
) -> io::Result<()> {
    fs::create_dir_all(out_dir)?;

    let catalog_path = out_dir.join("gene_catalog.fa");
    let map_path = out_dir.join("sample_to_cluster.tsv");
    let summary_path = out_dir.join("derep_summary.json");

    // Assign stable catalog cluster IDs `GC_00000001`.. and map rep_idx -> catalog_id.
    let mut rep_to_cat: HashMap<u32, String> = HashMap::with_capacity(stats.clusters.len());
    for (rank, (rep, _)) in stats.clusters.iter().enumerate() {
        rep_to_cat.insert(*rep, format!("GC_{:08}", rank + 1));
    }

    // 1. `gene_catalog.fa`
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&catalog_path)?);
        for (rank, (rep, members)) in stats.clusters.iter().enumerate() {
            let idx = *rep as usize;
            let cat_id = format!("GC_{:08}", rank + 1);
            let sample = &sample_names[db.sample_ids[idx] as usize];
            let hdr = format!(
                "{} rep={} sample={} size={} {}",
                cat_id,
                db.ids[idx],
                sample,
                members.len(),
                db.headers[idx]
                    .split_once(char::is_whitespace)
                    .map(|(_, d)| d.trim())
                    .unwrap_or("")
            );
            write_fasta_record(&mut w, hdr.trim_end(), db.raw_seq(idx))?;
        }
        w.flush()?;
    }

    // 2. `sample_to_cluster.tsv` + per-sample and cross-sample sharing statistics.
    let mut per_sample_genes = vec![0usize; sample_names.len()];
    let mut per_sample_clusters: Vec<HashSet<u32>> = vec![HashSet::new(); sample_names.len()];
    let mut shared_clusters = 0usize;
    let mut core_clusters = 0usize;

    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&map_path)?);
        w.write_all(b"sample\tgene_id\tcluster_id\trep_gene_id\tis_rep\n")?;
        for (rep, members) in &stats.clusters {
            let cat_id = &rep_to_cat[rep];
            let rep_gene = &db.ids[*rep as usize];
            let mut seen_samples = HashSet::new();
            for &m in members {
                let m_idx = m as usize;
                let s_idx = db.sample_ids[m_idx] as usize;
                per_sample_genes[s_idx] += 1;
                per_sample_clusters[s_idx].insert(*rep);
                seen_samples.insert(s_idx);

                w.write_all(sample_names[s_idx].as_bytes())?;
                w.write_all(b"\t")?;
                w.write_all(db.ids[m_idx].as_bytes())?;
                w.write_all(b"\t")?;
                w.write_all(cat_id.as_bytes())?;
                w.write_all(b"\t")?;
                w.write_all(rep_gene.as_bytes())?;
                w.write_all(if m == *rep { b"\t1\n" } else { b"\t0\n" })?;
            }
            if seen_samples.len() >= 2 {
                shared_clusters += 1;
            }
            if seen_samples.len() == sample_names.len() && sample_names.len() > 1 {
                core_clusters += 1;
            }
        }
        w.flush()?;
    }

    // 3. `derep_summary.json`
    let rss_mb = peak_rss_mb();
    let mut sample_entries = Vec::with_capacity(sample_names.len());
    for (i, name) in sample_names.iter().enumerate() {
        sample_entries.push(format!(
            "    {{\"sample\": {}, \"input_genes\": {}, \"clusters_represented\": {}}}",
            json_escape(name),
            per_sample_genes[i],
            per_sample_clusters[i].len()
        ));
    }

    let json = format!(
        concat!(
            "{{\n",
            "  \"seq_type\": {},\n",
            "  \"min_seq_id\": {:.4},\n",
            "  \"min_cov\": {:.4},\n",
            "  \"cov_mode\": {},\n",
            "  \"cluster_mode\": {},\n",
            "  \"cascaded\": {},\n",
            "  \"threads\": {},\n",
            "  \"num_samples\": {},\n",
            "  \"input_seqs\": {},\n",
            "  \"catalog_clusters\": {},\n",
            "  \"compression_ratio\": {:.4},\n",
            "  \"reduction_pct\": {:.2},\n",
            "  \"singleton_count\": {},\n",
            "  \"largest_cluster_size\": {},\n",
            "  \"shared_clusters_ge2_samples\": {},\n",
            "  \"core_clusters_all_samples\": {},\n",
            "  \"exact_dups_collapsed\": {},\n",
            "  \"wall_time_s\": {:.4},\n",
            "  \"peak_rss_mb\": {:.2},\n",
            "  \"samples\": [\n{}\n  ]\n",
            "}}\n"
        ),
        json_escape(db.seq_type.as_str()),
        cfg.min_seq_id,
        cfg.min_cov,
        cfg.cov_mode.as_u8(),
        json_escape(cfg.cluster_mode.as_str()),
        cfg.cascaded,
        cfg.threads,
        sample_names.len(),
        stats.input_seqs,
        stats.num_clusters,
        stats.compression_ratio,
        stats.reduction_pct,
        stats.singleton_count,
        stats.largest_cluster_size,
        shared_clusters,
        core_clusters,
        out.exact_dups_collapsed,
        wall_time_s,
        rss_mb,
        sample_entries.join(",\n"),
    );
    fs::write(&summary_path, json)?;

    Ok(())
}
