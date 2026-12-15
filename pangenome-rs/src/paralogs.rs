//! Stage 2: Panaroo / Roary synteny-aware paralog splitting.
//! For any gene cluster occurring >= 2 times within a single genome, compares the 2-gene
//! flanking synteny neighborhood on each contig and splits distinct paralogous loci into
//! single-copy orthologous clusters (`gene_1`, `gene_2`, ...).

use std::collections::{BTreeMap, HashMap, HashSet};

use crate::cluster::{deduplicate_cluster_name, GeneCluster};
use crate::io::{Gene, Genome};

/// Summary of Stage 2 synteny-aware paralog splitting.
#[derive(Clone, Debug)]
pub struct ParalogSplitResult {
    pub clusters: Vec<GeneCluster>,
    pub gene_to_cluster: Vec<usize>,
    pub paralog_clusters_detected: usize,
    pub paralog_clusters_split: usize,
    pub subclusters_created: usize,
}

/// Compact weighted flanking neighborhood of a gene (up to 2 flanking clusters on each side).
#[derive(Clone, Debug)]
struct FlankProfile {
    /// Sorted `(flanking_cluster_id, weight)` pairs (weight 2 for ±1 neighbor, 1 for ±2 neighbor).
    neighbors: Vec<(usize, u32)>,
    total_weight: u32,
}

impl FlankProfile {
    /// Computes weighted overlap + Dice similarity between two flanking neighborhoods.
    fn similarity(&self, other: &Self) -> f64 {
        if self.total_weight == 0 || other.total_weight == 0 {
            return 0.0;
        }
        let mut i = 0;
        let mut j = 0;
        let mut shared = 0u32;
        while i < self.neighbors.len() && j < other.neighbors.len() {
            let (ca, wa) = self.neighbors[i];
            let (cb, wb) = other.neighbors[j];
            if ca == cb {
                shared += wa.min(wb);
                i += 1;
                j += 1;
            } else if ca < cb {
                i += 1;
            } else {
                j += 1;
            }
        }
        if shared == 0 {
            return 0.0;
        }
        let min_w = self.total_weight.min(other.total_weight) as f64;
        let max_w = self.total_weight.max(other.total_weight) as f64;
        0.7 * (shared as f64 / min_w) + 0.3 * (shared as f64 / max_w)
    }
}

/// Extracts the 2-gene flanking neighborhood on both sides of a gene along its contig.
/// Skips immediate tandem copies belonging to `self_cluster` (up to 4 positions away).
fn extract_flank_profile(
    contig_genes: &[usize],
    pos: usize,
    self_cluster: usize,
    gene_to_cluster: &[usize],
) -> FlankProfile {
    let mut weights: HashMap<usize, u32> = HashMap::with_capacity(4);

    // Left flank: up to 2 distinct non-self neighboring genes within 4 steps left.
    let mut found = 0usize;
    let mut step = 1usize;
    while found < 2 && step <= 4 && pos >= step {
        let nb_gid = contig_genes[pos - step];
        let nb_cid = gene_to_cluster[nb_gid];
        if nb_cid != self_cluster {
            let w = if found == 0 { 2 } else { 1 };
            *weights.entry(nb_cid).or_insert(0) += w;
            found += 1;
        }
        step += 1;
    }

    // Right flank: up to 2 distinct non-self neighboring genes within 4 steps right.
    let mut found = 0usize;
    let mut step = 1usize;
    while found < 2 && step <= 4 && pos + step < contig_genes.len() {
        let nb_gid = contig_genes[pos + step];
        let nb_cid = gene_to_cluster[nb_gid];
        if nb_cid != self_cluster {
            let w = if found == 0 { 2 } else { 1 };
            *weights.entry(nb_cid).or_insert(0) += w;
            found += 1;
        }
        step += 1;
    }

    let mut neighbors: Vec<(usize, u32)> = weights.into_iter().collect();
    neighbors.sort_unstable_by_key(|&(c, _)| c);
    let total_weight: u32 = neighbors.iter().map(|&(_, w)| w).sum();
    FlankProfile {
        neighbors,
        total_weight,
    }
}

/// Splits paralogous gene clusters using the 2-gene synteny neighborhood graph.
pub fn split_paralogs_by_synteny(
    genomes: &[Genome],
    genes: &[Gene],
    clusters: &[GeneCluster],
    gene_to_cluster: &[usize],
) -> ParalogSplitResult {
    // Map each global gene ID to `(genome_id, contig_idx, position_on_contig)`.
    let mut gene_loc: Vec<(usize, usize, usize)> = vec![(0, 0, 0); genes.len()];
    for genome in genomes {
        for (c_idx, (_, gids)) in genome.contigs.iter().enumerate() {
            for (pos, &gid) in gids.iter().enumerate() {
                gene_loc[gid] = (genome.id, c_idx, pos);
            }
        }
    }

    let mut new_clusters: Vec<GeneCluster> = Vec::with_capacity(clusters.len());
    let mut paralog_clusters_detected = 0usize;
    let mut paralog_clusters_split = 0usize;
    let mut subclusters_created = 0usize;
    let mut used_names: HashMap<String, usize> = HashMap::with_capacity(clusters.len() * 2);

    for cl in clusters {
        if !has_intra_genome_paralogs(&cl.members, genes) {
            let name = deduplicate_cluster_name(&cl.name, &mut used_names);
            new_clusters.push(GeneCluster {
                id: 0,
                name,
                annotation: cl.annotation.clone(),
                members: cl.members.clone(),
                rep_gene_id: cl.rep_gene_id,
            });
            continue;
        }

        paralog_clusters_detected += 1;
        let sub_groups = split_single_paralog_cluster(
            cl,
            genomes,
            genes,
            &gene_loc,
            gene_to_cluster,
        );

        if sub_groups.len() >= 2 {
            paralog_clusters_split += 1;
            subclusters_created += sub_groups.len();
            for (idx, mems) in sub_groups.into_iter().enumerate() {
                let raw_name = format!("{}_{}", cl.name, idx + 1);
                let name = deduplicate_cluster_name(&raw_name, &mut used_names);
                let rep_gene_id = pick_representative(&mems, genes);
                new_clusters.push(GeneCluster {
                    id: 0,
                    name,
                    annotation: cl.annotation.clone(),
                    members: mems,
                    rep_gene_id,
                });
            }
        } else {
            let name = deduplicate_cluster_name(&cl.name, &mut used_names);
            new_clusters.push(GeneCluster {
                id: 0,
                name,
                annotation: cl.annotation.clone(),
                members: cl.members.clone(),
                rep_gene_id: cl.rep_gene_id,
            });
        }
    }

    // Re-sort all clusters deterministically by `(n_genomes desc, n_members desc, name asc)`.
    new_clusters.sort_by(|a, b| {
        let ga = distinct_genome_count(&a.members, genes);
        let gb = distinct_genome_count(&b.members, genes);
        gb.cmp(&ga)
            .then_with(|| b.members.len().cmp(&a.members.len()))
            .then_with(|| a.name.cmp(&b.name))
    });

    let mut new_gene_to_cluster = vec![0usize; genes.len()];
    for (cid, cl) in new_clusters.iter_mut().enumerate() {
        cl.id = cid;
        for &gid in &cl.members {
            new_gene_to_cluster[gid] = cid;
        }
    }

    ParalogSplitResult {
        clusters: new_clusters,
        gene_to_cluster: new_gene_to_cluster,
        paralog_clusters_detected,
        paralog_clusters_split,
        subclusters_created,
    }
}

fn has_intra_genome_paralogs(members: &[usize], genes: &[Gene]) -> bool {
    let mut seen = HashSet::with_capacity(members.len());
    for &gid in members {
        if !seen.insert(genes[gid].genome_id) {
            return true;
        }
    }
    false
}

fn distinct_genome_count(members: &[usize], genes: &[Gene]) -> usize {
    let mut seen = HashSet::with_capacity(members.len());
    for &gid in members {
        seen.insert(genes[gid].genome_id);
    }
    seen.len()
}

fn pick_representative(members: &[usize], genes: &[Gene]) -> usize {
    *members
        .iter()
        .max_by(|&&a, &&b| {
            genes[a]
                .aa
                .len()
                .cmp(&genes[b].aa.len())
                .then_with(|| genes[b].locus_tag.cmp(&genes[a].locus_tag))
        })
        .unwrap_or(&members[0])
}

/// Splits one paralogous cluster into single-copy orthologous sub-clusters via constrained
/// synteny-neighborhood agglomerative merging.
fn split_single_paralog_cluster(
    cl: &GeneCluster,
    genomes: &[Genome],
    genes: &[Gene],
    gene_loc: &[(usize, usize, usize)],
    gene_to_cluster: &[usize],
) -> Vec<Vec<usize>> {
    const MIN_SYNTENY_SIM: f64 = 0.25;
    const FULL_PAIR_LIMIT: usize = 256;
    const HUB_ANCHORS: usize = 32;

    let m = cl.members.len();
    let mut profiles: Vec<FlankProfile> = Vec::with_capacity(m);
    for &gid in &cl.members {
        let (genome_id, c_idx, pos) = gene_loc[gid];
        let contig_gids = &genomes[genome_id].contigs[c_idx].1;
        profiles.push(extract_flank_profile(
            contig_gids,
            pos,
            cl.id,
            gene_to_cluster,
        ));
    }

    // Phase 1: Pre-merge members that share an identical non-empty flank profile across distinct
    // genomes in O(m) time (mutual synteny similarity is 1.0).
    let mut comp_of: Vec<usize> = vec![usize::MAX; m];
    let mut comp_members: Vec<Vec<usize>> = Vec::new();
    let mut comp_genomes: Vec<HashSet<usize>> = Vec::new();
    let mut comp_rep_local: Vec<usize> = Vec::new();

    let mut exact_buckets: BTreeMap<&[(usize, u32)], Vec<usize>> = BTreeMap::new();
    let mut empty_locals: Vec<usize> = Vec::new();
    for (local_i, prof) in profiles.iter().enumerate() {
        if prof.total_weight == 0 {
            empty_locals.push(local_i);
        } else {
            exact_buckets
                .entry(prof.neighbors.as_slice())
                .or_default()
                .push(local_i);
        }
    }

    for (_, locals) in exact_buckets {
        if locals.len() == 1 {
            let li = locals[0];
            let cid = comp_members.len();
            comp_of[li] = cid;
            comp_members.push(vec![li]);
            let mut gs = HashSet::with_capacity(1);
            gs.insert(genes[cl.members[li]].genome_id);
            comp_genomes.push(gs);
            comp_rep_local.push(li);
            continue;
        }

        // First group by exact AA sequence across distinct genomes so exact matches always
        // merge before any non-exact pairs within the same identical-flank bucket.
        let mut by_aa: BTreeMap<&[u8], BTreeMap<usize, Vec<usize>>> = BTreeMap::new();
        for &li in &locals {
            let g = &genes[cl.members[li]];
            by_aa
                .entry(g.aa.as_slice())
                .or_default()
                .entry(g.genome_id)
                .or_default()
                .push(li);
        }

        let mut provisional: Vec<(Vec<usize>, HashSet<usize>, usize)> = Vec::new();
        for by_genome in by_aa.into_values() {
            let max_layers = by_genome.values().map(|v| v.len()).max().unwrap_or(0);
            let base = provisional.len();
            for _ in 0..max_layers {
                provisional.push((Vec::new(), HashSet::new(), usize::MAX));
            }
            for (genome_id, mut copies) in by_genome {
                copies.sort_unstable();
                for (layer, li) in copies.into_iter().enumerate() {
                    let entry = &mut provisional[base + layer];
                    entry.0.push(li);
                    entry.1.insert(genome_id);
                    if li < entry.2 {
                        entry.2 = li;
                    }
                }
            }
        }

        // Merge remaining disjoint components within this identical-flank bucket (sim == 1.0),
        // keeping larger exact-match cores ahead of singletons and breaking ties by local index.
        provisional.sort_by(|a, b| b.0.len().cmp(&a.0.len()).then_with(|| a.2.cmp(&b.2)));
        let mut active: Vec<(Vec<usize>, HashSet<usize>, usize)> = Vec::new();
        for (mems, gs, rep) in provisional {
            let mut merged = false;
            for target in &mut active {
                let disjoint = if gs.len() <= target.1.len() {
                    gs.iter().all(|g| !target.1.contains(g))
                } else {
                    target.1.iter().all(|g| !gs.contains(g))
                };
                if disjoint {
                    target.0.extend_from_slice(&mems);
                    for g in gs.iter().copied() {
                        target.1.insert(g);
                    }
                    if rep < target.2 {
                        target.2 = rep;
                    }
                    merged = true;
                    break;
                }
            }
            if !merged {
                active.push((mems, gs, rep));
            }
        }

        for (mems, gs, rep) in active {
            let cid = comp_members.len();
            for &li in &mems {
                comp_of[li] = cid;
            }
            comp_members.push(mems);
            comp_genomes.push(gs);
            comp_rep_local.push(rep);
        }
    }

    for li in empty_locals {
        let cid = comp_members.len();
        comp_of[li] = cid;
        comp_members.push(vec![li]);
        let mut gs = HashSet::with_capacity(1);
        gs.insert(genes[cl.members[li]].genome_id);
        comp_genomes.push(gs);
        comp_rep_local.push(li);
    }

    // Phase 2: Build inverted index `flank_cluster -> component IDs` across pre-merged components.
    let mut flank_to_comps: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (cid, &rep_li) in comp_rep_local.iter().enumerate() {
        for &(nb_cid, _) in &profiles[rep_li].neighbors {
            flank_to_comps.entry(nb_cid).or_default().push(cid);
        }
    }

    let mut cand_pairs: Vec<(usize, usize)> = Vec::new();
    for mut comps in flank_to_comps.into_values() {
        if comps.len() < 2 {
            continue;
        }
        if comps.len() <= FULL_PAIR_LIMIT {
            for i in 0..comps.len() {
                let ca = comps[i];
                for j in (i + 1)..comps.len() {
                    let cb = comps[j];
                    let pair = if ca < cb { (ca, cb) } else { (cb, ca) };
                    cand_pairs.push(pair);
                }
            }
        } else {
            // For large posting lists, connect every component to top-size hub anchors and
            // its sorted-list neighbors so large cohorts scale linearly without dropping flanks.
            comps.sort_by(|&a, &b| {
                comp_members[b]
                    .len()
                    .cmp(&comp_members[a].len())
                    .then_with(|| a.cmp(&b))
            });
            let n_hubs = HUB_ANCHORS.min(comps.len());
            for i in 0..comps.len() {
                let ca = comps[i];
                for &cb in comps.iter().take(n_hubs) {
                    if ca != cb {
                        let pair = if ca < cb { (ca, cb) } else { (cb, ca) };
                        cand_pairs.push(pair);
                    }
                }
                if i + 1 < comps.len() {
                    let cb = comps[i + 1];
                    let pair = if ca < cb { (ca, cb) } else { (cb, ca) };
                    cand_pairs.push(pair);
                }
            }
        }
    }
    cand_pairs.sort_unstable();
    cand_pairs.dedup();

    // Score syntenic edges between distinct components and sort descending by similarity.
    let mut scored_edges: Vec<(f64, bool, usize, usize)> = Vec::with_capacity(cand_pairs.len());
    for (ca, cb) in cand_pairs {
        let rep_a = comp_rep_local[ca];
        let rep_b = comp_rep_local[cb];
        let sim = profiles[rep_a].similarity(&profiles[rep_b]);
        if sim >= MIN_SYNTENY_SIM {
            let exact_aa = genes[cl.members[rep_a]].aa == genes[cl.members[rep_b]].aa;
            scored_edges.push((sim, exact_aa, ca, cb));
        }
    }
    scored_edges.sort_by(|x, y| {
        y.0.partial_cmp(&x.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| y.1.cmp(&x.1))
            .then_with(|| x.2.cmp(&y.2))
            .then_with(|| x.3.cmp(&y.3))
    });

    // Constrained agglomerative merging: merge sub-clusters only when genome sets are disjoint.
    for &(_sim, _exact, init_a, init_b) in &scored_edges {
        let ca = comp_of[comp_rep_local[init_a]];
        let cb = comp_of[comp_rep_local[init_b]];
        if ca == cb {
            continue;
        }
        // Check hard must-not-link constraint: no genome may appear twice in one orthologous sub-cluster.
        let disjoint = if comp_genomes[ca].len() <= comp_genomes[cb].len() {
            comp_genomes[ca].iter().all(|g| !comp_genomes[cb].contains(g))
        } else {
            comp_genomes[cb].iter().all(|g| !comp_genomes[ca].contains(g))
        };
        if !disjoint {
            continue;
        }

        // Merge smaller component into larger (canonical tie-break: smaller component id).
        let (dst, src) = if comp_members[ca].len() > comp_members[cb].len()
            || (comp_members[ca].len() == comp_members[cb].len() && ca < cb)
        {
            (ca, cb)
        } else {
            (cb, ca)
        };

        let moved_members = std::mem::take(&mut comp_members[src]);
        for idx in moved_members {
            comp_of[idx] = dst;
            comp_members[dst].push(idx);
        }
        let moved_genomes = std::mem::take(&mut comp_genomes[src]);
        for g in moved_genomes {
            comp_genomes[dst].insert(g);
        }
    }

    let mut groups: Vec<Vec<usize>> = comp_members
        .into_iter()
        .filter(|v| !v.is_empty())
        .map(|v| {
            let mut gids: Vec<usize> = v.into_iter().map(|i| cl.members[i]).collect();
            gids.sort_unstable();
            gids
        })
        .collect();

    // Order sub-clusters deterministically: largest genome span first, then earliest locus tag and gene ID.
    groups.sort_by(|a, b| {
        b.len()
            .cmp(&a.len())
            .then_with(|| genes[a[0]].locus_tag.cmp(&genes[b[0]].locus_tag))
            .then_with(|| a[0].cmp(&b[0]))
    });
    groups
}
