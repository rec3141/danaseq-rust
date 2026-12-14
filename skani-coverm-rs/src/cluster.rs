use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

use crate::ani::{AniPairResult, GenomeSketch};

/// Linkage algorithm for ANI-based genome clustering.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LinkageMethod {
    Single,
    Average,
}

/// Aligned-fraction criterion for admitting a pairwise clustering edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AfCriterion {
    /// Either `AF_ref >= min_af` or `AF_query >= min_af` (default skani/dRep behavior).
    Max,
    /// Both `AF_ref >= min_af` and `AF_query >= min_af`.
    Both,
}

/// Configuration for genome dereplication and clustering (`ani-cluster`).
#[derive(Clone, Debug)]
pub struct ClusterConfig {
    pub ani_threshold: f64,
    pub af_threshold: f64,
    pub method: LinkageMethod,
    pub af_criterion: AfCriterion,
}

impl Default for ClusterConfig {
    fn default() -> Self {
        Self {
            ani_threshold: 95.0,
            af_threshold: 10.0,
            method: LinkageMethod::Average,
            af_criterion: AfCriterion::Max,
        }
    }
}

/// Optional CheckM2 / checkm-rs quality entry used for representative selection.
#[derive(Clone, Copy, Debug)]
pub struct GenomeQuality {
    pub completeness: f64,
    pub contamination: f64,
}

/// Cluster membership record for one genome.
#[derive(Clone, Debug)]
pub struct ClusterAssignment {
    pub cluster_id: usize,
    pub genome_idx: usize,
    pub is_representative: bool,
    pub cluster_size: usize,
    pub quality_score: f64,
    pub representative_idx: usize,
    pub ani_to_rep: f64,
    pub af_to_rep: f64,
}

/// Strips directory and standard FASTA extensions (`.fa`, `.fna`, `.fasta`, `.gz`) to match quality tables.
pub fn genome_stem(path: &str) -> String {
    let fname = Path::new(path)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(path);
    let stripped = fname.strip_suffix(".gz").unwrap_or(fname);
    for ext in [".fasta", ".fna", ".fa", ".fas"] {
        if let Some(stem) = stripped.strip_suffix(ext) {
            return stem.to_string();
        }
    }
    stripped.to_string()
}

/// Parses a CheckM2 / checkm-rs quality TSV (`Name`/`Genome`, `Completeness`, `Contamination`).
pub fn load_quality_tsv(path: &Path) -> io::Result<HashMap<String, GenomeQuality>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut map = HashMap::new();
    let mut name_col: Option<usize> = None;
    let mut comp_col: Option<usize> = None;
    let mut cont_col: Option<usize> = None;

    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if line_idx == 0 {
            for (i, &c) in cols.iter().enumerate() {
                let lc = c.trim().to_ascii_lowercase();
                if matches!(lc.as_str(), "name" | "genome" | "bin" | "bin_id" | "mag") {
                    name_col = Some(i);
                } else if lc.starts_with("completeness") {
                    comp_col = Some(i);
                } else if lc.starts_with("contamination") {
                    cont_col = Some(i);
                }
            }
            if name_col.is_some() && comp_col.is_some() && cont_col.is_some() {
                continue;
            }
            // Headerless 3-column fallback: genome, completeness, contamination.
            name_col = Some(0);
            comp_col = Some(1);
            cont_col = Some(2);
        }

        let (nc, cc, tc) = match (name_col, comp_col, cont_col) {
            (Some(a), Some(b), Some(c)) => (a, b, c),
            _ => continue,
        };
        if cols.len() <= nc.max(cc).max(tc) {
            continue;
        }
        let Ok(completeness) = cols[cc].trim().parse::<f64>() else {
            continue;
        };
        let Ok(contamination) = cols[tc].trim().parse::<f64>() else {
            continue;
        };
        let raw_name = cols[nc].trim();
        let q = GenomeQuality {
            completeness,
            contamination,
        };
        map.insert(raw_name.to_string(), q);
        map.insert(genome_stem(raw_name), q);
    }

    Ok(map)
}

/// Computes dRep/galah-compatible quality score for representative selection.
pub fn compute_quality_score(
    sk: &GenomeSketch,
    quality_map: Option<&HashMap<String, GenomeQuality>>,
) -> f64 {
    let n50_bonus = if sk.n50 > 0 {
        0.5 * (sk.n50 as f64).log10()
    } else {
        0.0
    };
    if let Some(qmap) = quality_map {
        let stem = genome_stem(&sk.file_path);
        let q_opt = qmap.get(&sk.file_path).or_else(|| qmap.get(&stem));
        if let Some(q) = q_opt {
            return q.completeness - 5.0 * q.contamination + n50_bonus;
        }
    }
    // Without CheckM2 quality, favor higher N50 and larger total assembly length.
    (sk.n50 as f64) + 0.01 * (sk.total_len as f64)
}

struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        if self.rank[ra] < self.rank[rb] {
            self.parent[ra] = rb;
        } else if self.rank[ra] > self.rank[rb] {
            self.parent[rb] = ra;
        } else {
            self.parent[rb] = ra;
            self.rank[ra] += 1;
        }
    }
}

/// Clusters genomes using single-linkage or average-linkage (UPGMA) over pairwise ANI/AF results.
pub fn cluster_genomes(
    sketches: &[GenomeSketch],
    pairs: &[AniPairResult],
    cfg: &ClusterConfig,
    quality_map: Option<&HashMap<String, GenomeQuality>>,
) -> Vec<ClusterAssignment> {
    let n = sketches.len();
    if n == 0 {
        return Vec::new();
    }

    // Store symmetric pairwise ANI and AF for lookup and average-linkage merges.
    let mut pair_map: HashMap<(usize, usize), (f64, f64)> = HashMap::new();
    for p in pairs {
        if p.ref_idx == p.query_idx {
            continue;
        }
        let af_ok = match cfg.af_criterion {
            AfCriterion::Max => p.af_ref.max(p.af_query) >= cfg.af_threshold,
            AfCriterion::Both => p.af_ref >= cfg.af_threshold && p.af_query >= cfg.af_threshold,
        };
        let key = if p.ref_idx < p.query_idx {
            (p.ref_idx, p.query_idx)
        } else {
            (p.query_idx, p.ref_idx)
        };
        let sym_af = p.af_ref.max(p.af_query);
        if af_ok {
            pair_map
                .entry(key)
                .and_modify(|cur| {
                    if p.ani > cur.0 {
                        *cur = (p.ani, sym_af);
                    }
                })
                .or_insert((p.ani, sym_af));
        }
    }

    let raw_clusters: Vec<Vec<usize>> = match cfg.method {
        LinkageMethod::Single => {
            let mut uf = UnionFind::new(n);
            for (&(i, j), &(ani, _af)) in &pair_map {
                if ani >= cfg.ani_threshold {
                    uf.union(i, j);
                }
            }
            let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
            for i in 0..n {
                let r = uf.find(i);
                groups.entry(r).or_default().push(i);
            }
            groups.into_values().collect()
        }
        LinkageMethod::Average => {
            // Pre-partition genomes into connected components over edges with `ani >= ani_threshold`
            // (when `ani_threshold > 0`): any cross-component pair has `ani < ani_threshold`, so
            // average linkage can never merge clusters across components. Within each component,
            // run exact UPGMA using all `af_ok` edges (including sub-threshold edges) in `pair_map`.
            let components: Vec<Vec<usize>> = if cfg.ani_threshold > 0.0 {
                let mut uf = UnionFind::new(n);
                for (&(i, j), &(ani, _af)) in &pair_map {
                    if ani >= cfg.ani_threshold {
                        uf.union(i, j);
                    }
                }
                let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
                for i in 0..n {
                    let r = uf.find(i);
                    groups.entry(r).or_default().push(i);
                }
                groups.into_values().collect()
            } else {
                vec![(0..n).collect()]
            };

            let mut out_clusters: Vec<Vec<usize>> = Vec::with_capacity(components.len());
            for mut comp in components {
                let m = comp.len();
                if m <= 1 {
                    out_clusters.push(comp);
                    continue;
                }
                comp.sort_unstable();
                if m == 2 {
                    let key = (comp[0], comp[1]);
                    let ani = pair_map.get(&key).map(|&(a, _)| a).unwrap_or(0.0);
                    if ani >= cfg.ani_threshold {
                        out_clusters.push(comp);
                    } else {
                        out_clusters.push(vec![comp[0]]);
                        out_clusters.push(vec![comp[1]]);
                    }
                    continue;
                }

                // Exact UPGMA within this component using an incremental pairwise ANI-sum matrix.
                let mut sum_mat = vec![0.0f64; m * m];
                for a in 0..m {
                    for b in (a + 1)..m {
                        let key = (comp[a], comp[b]);
                        if let Some(&(ani, _)) = pair_map.get(&key) {
                            sum_mat[a * m + b] = ani;
                            sum_mat[b * m + a] = ani;
                        }
                    }
                }

                let mut members: Vec<Vec<usize>> = comp.iter().map(|&g| vec![g]).collect();
                let mut alive = vec![true; m];
                let mut n_alive = m;

                while n_alive > 1 {
                    let mut best_ani = -1.0f64;
                    let mut best_pair = (0usize, 0usize);

                    for a in 0..m {
                        if !alive[a] {
                            continue;
                        }
                        let len_a = members[a].len() as f64;
                        let row = a * m;
                        for b in (a + 1)..m {
                            if !alive[b] {
                                continue;
                            }
                            let mean_ani = sum_mat[row + b] / (len_a * (members[b].len() as f64));
                            if mean_ani > best_ani {
                                best_ani = mean_ani;
                                best_pair = (a, b);
                            }
                        }
                    }

                    if best_ani < cfg.ani_threshold {
                        break;
                    }

                    let (a, b) = best_pair;
                    for c in 0..m {
                        if alive[c] && c != a && c != b {
                            let merged_sum = sum_mat[a * m + c] + sum_mat[b * m + c];
                            sum_mat[a * m + c] = merged_sum;
                            sum_mat[c * m + a] = merged_sum;
                        }
                    }
                    let mut moved = std::mem::take(&mut members[b]);
                    members[a].append(&mut moved);
                    alive[b] = false;
                    n_alive -= 1;
                }

                for (idx, is_alive) in alive.into_iter().enumerate() {
                    if is_alive {
                        out_clusters.push(std::mem::take(&mut members[idx]));
                    }
                }
            }
            out_clusters
        }
    };

    let scores: Vec<f64> = sketches
        .iter()
        .map(|sk| compute_quality_score(sk, quality_map))
        .collect();

    // Sort clusters deterministically by descending size, then representative quality, then path.
    let mut prepared: Vec<(usize, Vec<usize>)> = raw_clusters
        .into_iter()
        .map(|mut members| {
            members.sort_unstable_by(|&a, &b| {
                scores[b]
                    .total_cmp(&scores[a])
                    .then_with(|| sketches[b].n50.cmp(&sketches[a].n50))
                    .then_with(|| sketches[a].file_path.cmp(&sketches[b].file_path))
            });
            let rep = members[0];
            (rep, members)
        })
        .collect();

    prepared.sort_unstable_by(|(rep_a, mem_a), (rep_b, mem_b)| {
        mem_b
            .len()
            .cmp(&mem_a.len())
            .then_with(|| scores[*rep_b].total_cmp(&scores[*rep_a]))
            .then_with(|| sketches[*rep_a].file_path.cmp(&sketches[*rep_b].file_path))
    });

    let mut assignments = Vec::with_capacity(n);
    for (cid_zero, (rep_idx, members)) in prepared.into_iter().enumerate() {
        let cluster_id = cid_zero + 1;
        let cluster_size = members.len();
        for g_idx in members {
            let (ani_to_rep, af_to_rep) = if g_idx == rep_idx {
                (100.0, 100.0)
            } else {
                let key = if g_idx < rep_idx {
                    (g_idx, rep_idx)
                } else {
                    (rep_idx, g_idx)
                };
                pair_map.get(&key).copied().unwrap_or((0.0, 0.0))
            };
            assignments.push(ClusterAssignment {
                cluster_id,
                genome_idx: g_idx,
                is_representative: g_idx == rep_idx,
                cluster_size,
                quality_score: scores[g_idx],
                representative_idx: rep_idx,
                ani_to_rep,
                af_to_rep,
            });
        }
    }

    assignments
}

/// Formats cluster assignments as a TSV table.
pub fn format_clusters_tsv<W: Write>(
    writer: &mut W,
    sketches: &[GenomeSketch],
    assignments: &[ClusterAssignment],
) -> io::Result<()> {
    writeln!(
        writer,
        "cluster_id\tgenome\tis_representative\tcluster_size\tquality_score\tn50\tgenome_len\trepresentative_genome\tani_to_rep\taf_to_rep"
    )?;
    for a in assignments {
        let sk = &sketches[a.genome_idx];
        let rep = &sketches[a.representative_idx];
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{:.2}\t{:.2}",
            a.cluster_id,
            sk.file_path,
            if a.is_representative { "true" } else { "false" },
            a.cluster_size,
            a.quality_score,
            sk.n50,
            sk.total_len,
            rep.file_path,
            a.ani_to_rep,
            a.af_to_rep
        )?;
    }
    Ok(())
}
