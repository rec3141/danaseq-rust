//! Stage 1: O(N) Linclust-style protein clustering using Murphy-11 reduced 6-mers,
//! exact amino-acid 5-mers, and deterministic multithreaded banded Gotoh BLOSUM62 verification.

use std::collections::HashMap;
use std::thread;

use crate::align::verify_pair;
use crate::blosum::{exact21, murphy11};
use crate::io::Gene;

/// A verified homology edge between two unique sequence IDs.
#[derive(Clone, Copy, Debug)]
pub struct VerifiedEdge {
    pub u: u32,
    pub v: u32,
    pub identity: f32,
    pub score: i32,
}

/// A gene family cluster produced by Stage 1 clustering (or refined by Stage 2 paralog splitting).
#[derive(Clone, Debug)]
pub struct GeneCluster {
    pub id: usize,
    pub name: String,
    pub annotation: String,
    pub members: Vec<usize>, // global gene IDs
    pub rep_gene_id: usize,
}

/// Clustering output including clusters and per-gene cluster assignment.
#[derive(Clone, Debug)]
pub struct ClusterOutput {
    pub clusters: Vec<GeneCluster>,
    pub gene_to_cluster: Vec<usize>,
    pub unique_proteins: usize,
    pub candidate_pairs_checked: usize,
    pub verified_edges: usize,
}

/// Deterministic SplitMix64 mixing function for k-mer selection.
#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Extracts up to `max_kmers` lowest-hash k-mer keys from an amino-acid sequence.
/// Combines Murphy-11 6-mers (tag bit 0) and exact 21-letter 5-mers (tag bit 1).
fn extract_selected_kmers(seq: &[u8], out: &mut Vec<(u64, u32)>, uid: u32, m_murphy: usize, m_exact: usize) {
    let len = seq.len();

    // Murphy-11 6-mers (or 4-mers for ultra-short proteins).
    if len >= 6 {
        let mut buf: Vec<(u64, u64)> = Vec::with_capacity(len - 5);
        let mut code: u64 = 0;
        let base: u64 = 11;
        let mod_pow: u64 = base.pow(5);
        for i in 0..len {
            let v = murphy11(seq[i]) as u64;
            if i < 6 {
                code = code * base + v;
                if i == 5 {
                    let h = splitmix64(code ^ 0xA1B2C3D4E5F60718);
                    buf.push((h, code << 1));
                }
            } else {
                let old = murphy11(seq[i - 6]) as u64;
                code = (code - old * mod_pow) * base + v;
                let h = splitmix64(code ^ 0xA1B2C3D4E5F60718);
                buf.push((h, code << 1));
            }
        }
        buf.sort_unstable();
        buf.dedup_by_key(|x| x.1);
        for &(_, key) in buf.iter().take(m_murphy) {
            out.push((key, uid));
        }
    } else if len >= 4 {
        let mut code: u64 = 0;
        for &b in &seq[..4] {
            code = code * 11 + murphy11(b) as u64;
        }
        out.push(((code << 2) | 3, uid));
    }

    // Exact 21-letter 5-mers (tag bit 0 = 1).
    if len >= 5 {
        let mut buf: Vec<(u64, u64)> = Vec::with_capacity(len - 4);
        let mut code: u64 = 0;
        let base: u64 = 21;
        let mod_pow: u64 = base.pow(4);
        for i in 0..len {
            let v = exact21(seq[i]) as u64;
            if i < 5 {
                code = code * base + v;
                if i == 4 {
                    let h = splitmix64(code ^ 0x1F2E3D4C5B6A7988);
                    buf.push((h, (code << 1) | 1));
                }
            } else {
                let old = exact21(seq[i - 5]) as u64;
                code = (code - old * mod_pow) * base + v;
                let h = splitmix64(code ^ 0x1F2E3D4C5B6A7988);
                buf.push((h, (code << 1) | 1));
            }
        }
        buf.sort_unstable();
        buf.dedup_by_key(|x| x.1);
        for &(_, key) in buf.iter().take(m_exact) {
            out.push((key, uid));
        }
    }
}

/// Generates sorted, deduplicated candidate `(center, member)` pairs from a subset of unique sequences.
/// Each k-mer group star-connects all members to the longest sequence (`lowest uid`) in O(group_len),
/// bounding total emitted pairs to O(N * (m_murphy + m_exact)) regardless of allele family size.
fn build_linclust_candidates(
    active_uids: &[u32],
    uniq_seqs: &[&[u8]],
    min_cov: f64,
    m_murphy: usize,
    m_exact: usize,
) -> Vec<(u32, u32)> {
    let mut kmer_entries: Vec<(u64, u32)> =
        Vec::with_capacity(active_uids.len() * (m_murphy + m_exact));
    for &uid in active_uids {
        extract_selected_kmers(uniq_seqs[uid as usize], &mut kmer_entries, uid, m_murphy, m_exact);
    }
    // Sorting by `(key, uid)` places the longest sequence (`lowest uid`) first in every k-mer run.
    kmer_entries.sort_unstable();

    let mut pairs: Vec<(u32, u32)> = Vec::new();
    let mut i = 0;
    while i < kmer_entries.len() {
        let key = kmer_entries[i].0;
        let mut j = i + 1;
        while j < kmer_entries.len() && kmer_entries[j].0 == key {
            j += 1;
        }
        let group_len = j - i;
        if group_len >= 2 {
            let center = kmer_entries[i].1;
            let center_len = uniq_seqs[center as usize].len() as f64;
            for k in (i + 1)..j {
                let member = kmer_entries[k].1;
                if member == center {
                    continue;
                }
                let mem_len = uniq_seqs[member as usize].len() as f64;
                if mem_len / center_len >= min_cov {
                    pairs.push((center, member));
                }
            }
        }
        i = j;
    }

    pairs.sort_unstable();
    pairs.dedup();
    pairs
}

/// Verifies candidate pairs in parallel with deterministic output ordering.
fn verify_candidates_parallel(
    pairs: &[(u32, u32)],
    uniq_seqs: &[&[u8]],
    min_ident: f64,
    min_cov: f64,
    threads: usize,
) -> Vec<VerifiedEdge> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let n_threads = threads.max(1).min(pairs.len());
    if n_threads == 1 {
        let mut out = Vec::new();
        for &(u, v) in pairs {
            if let Some(st) = verify_pair(uniq_seqs[u as usize], uniq_seqs[v as usize], min_ident, min_cov) {
                out.push(VerifiedEdge {
                    u,
                    v,
                    identity: st.identity as f32,
                    score: st.score,
                });
            }
        }
        return out;
    }

    let chunk_size = (pairs.len() + n_threads - 1) / n_threads;
    let mut results: Vec<Vec<VerifiedEdge>> = vec![Vec::new(); n_threads];

    thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for (tid, slot) in results.iter_mut().enumerate() {
            let start = tid * chunk_size;
            if start >= pairs.len() {
                continue;
            }
            let end = (start + chunk_size).min(pairs.len());
            let slice = &pairs[start..end];
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                for &(u, v) in slice {
                    if let Some(st) = verify_pair(uniq_seqs[u as usize], uniq_seqs[v as usize], min_ident, min_cov) {
                        local.push(VerifiedEdge {
                            u,
                            v,
                            identity: st.identity as f32,
                            score: st.score,
                        });
                    }
                }
                *slot = local;
            }));
        }
        for h in handles {
            h.join().expect("worker thread panicked during alignment verification");
        }
    });

    let total: usize = results.iter().map(|v| v.len()).sum();
    let mut merged = Vec::with_capacity(total);
    for mut chunk in results {
        merged.append(&mut chunk);
    }
    merged
}

/// Disjoint-set union with canonical root = smallest `uniq_id` (longest sequence).
struct Dsu {
    parent: Vec<u32>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
        }
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let p = self.parent[x as usize];
            self.parent[x as usize] = self.parent[p as usize];
            x = p;
        }
        x
    }

    fn union_smaller(&mut self, a: u32, b: u32) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        if ra < rb {
            self.parent[rb as usize] = ra;
        } else {
            self.parent[ra as usize] = rb;
        }
    }
}

/// Clusters all genes across all genomes using 2-round Linclust k-mer grouping and banded Gotoh verification.
/// Guarantees bit-for-bit identical results regardless of `--threads`.
pub fn cluster_proteins(
    genes: &[Gene],
    min_ident: f64,
    min_cov: f64,
    threads: usize,
) -> ClusterOutput {
    if genes.is_empty() {
        return ClusterOutput {
            clusters: Vec::new(),
            gene_to_cluster: Vec::new(),
            unique_proteins: 0,
            candidate_pairs_checked: 0,
            verified_edges: 0,
        };
    }

    // Step 1: Exact deduplication into canonical unique protein sequences.
    let mut seq_to_temp: HashMap<&[u8], usize> = HashMap::with_capacity(genes.len());
    let mut raw_uniq_seqs: Vec<&[u8]> = Vec::new();
    let mut raw_uniq_members: Vec<Vec<usize>> = Vec::new();

    for g in genes {
        if let Some(&idx) = seq_to_temp.get(g.aa.as_slice()) {
            raw_uniq_members[idx].push(g.global_id);
        } else {
            let idx = raw_uniq_seqs.len();
            seq_to_temp.insert(g.aa.as_slice(), idx);
            raw_uniq_seqs.push(g.aa.as_slice());
            raw_uniq_members.push(vec![g.global_id]);
        }
    }

    // Sort unique sequences deterministically by `(length desc, sequence asc)`.
    let mut order: Vec<usize> = (0..raw_uniq_seqs.len()).collect();
    order.sort_by(|&a, &b| {
        raw_uniq_seqs[b]
            .len()
            .cmp(&raw_uniq_seqs[a].len())
            .then_with(|| raw_uniq_seqs[a].cmp(raw_uniq_seqs[b]))
    });

    let n_uniq = order.len();
    let mut uniq_seqs: Vec<&[u8]> = Vec::with_capacity(n_uniq);
    let mut uniq_members: Vec<Vec<usize>> = Vec::with_capacity(n_uniq);
    for idx in order {
        uniq_seqs.push(raw_uniq_seqs[idx]);
        let mut mems = std::mem::take(&mut raw_uniq_members[idx]);
        mems.sort_unstable();
        uniq_members.push(mems);
    }

    let mut dsu = Dsu::new(n_uniq);
    let mut total_checked = 0usize;
    let mut total_verified = 0usize;

    // Round 1: Linclust over all unique sequences.
    let all_uids: Vec<u32> = (0..n_uniq as u32).collect();
    let cand1 = build_linclust_candidates(&all_uids, &uniq_seqs, min_cov, 24, 18);
    total_checked += cand1.len();
    let edges1 = verify_candidates_parallel(&cand1, &uniq_seqs, min_ident, min_cov, threads);
    total_verified += edges1.len();

    // Assign each non-representative greedily to its best verified representative (`u < v`).
    let mut best_parent: Vec<Option<(u32, f32, i32)>> = vec![None; n_uniq];
    for e in &edges1 {
        let child = e.v as usize;
        let replace = match best_parent[child] {
            None => true,
            Some((cur_u, cur_id, cur_sc)) => {
                (e.identity, e.score, std::cmp::Reverse(e.u))
                    > (cur_id, cur_sc, std::cmp::Reverse(cur_u))
            }
        };
        if replace {
            best_parent[child] = Some((e.u, e.identity, e.score));
        }
    }
    for (v, bp) in best_parent.iter().enumerate() {
        if let Some((u, _, _)) = *bp {
            dsu.union_smaller(u, v as u32);
        }
    }

    // Round 2: Cascade clustering among remaining cluster representatives for high recall.
    let mut reps: Vec<u32> = (0..n_uniq as u32)
        .filter(|&u| dsu.find(u) == u)
        .collect();
    reps.sort_unstable();

    if reps.len() >= 2 {
        let cand2 = build_linclust_candidates(&reps, &uniq_seqs, min_cov, 36, 28);
        total_checked += cand2.len();
        let edges2 = verify_candidates_parallel(&cand2, &uniq_seqs, min_ident, min_cov, threads);
        total_verified += edges2.len();
        for e in &edges2 {
            dsu.union_smaller(e.u, e.v);
        }
    }

    // Materialize clusters from DSU components.
    let mut root_to_members: HashMap<u32, Vec<usize>> = HashMap::new();
    for u in 0..n_uniq as u32 {
        let r = dsu.find(u);
        root_to_members
            .entry(r)
            .or_default()
            .extend_from_slice(&uniq_members[u as usize]);
    }

    // Sort clusters deterministically by `(member_count desc, rep_len desc, rep_locus_tag asc, rep_uid asc)`.
    let mut raw_clusters: Vec<(u32, Vec<usize>)> = root_to_members.into_iter().collect();
    for (_, mems) in &mut raw_clusters {
        mems.sort_unstable();
    }
    raw_clusters.sort_by(|a, b| {
        b.1.len()
            .cmp(&a.1.len())
            .then_with(|| uniq_seqs[b.0 as usize].len().cmp(&uniq_seqs[a.0 as usize].len()))
            .then_with(|| genes[a.1[0]].locus_tag.cmp(&genes[b.1[0]].locus_tag))
            .then_with(|| a.0.cmp(&b.0))
    });

    let mut clusters = Vec::with_capacity(raw_clusters.len());
    let mut gene_to_cluster = vec![0usize; genes.len()];
    let mut used_names: HashMap<String, usize> = HashMap::new();

    for (cid, (rep_uid, mems)) in raw_clusters.into_iter().enumerate() {
        let rep_gene_id = uniq_members[rep_uid as usize][0];
        let (base_name, annotation) = pick_cluster_name_and_annotation(&mems, genes, cid);
        let name = deduplicate_cluster_name(&base_name, &mut used_names);
        for &gid in &mems {
            gene_to_cluster[gid] = cid;
        }
        clusters.push(GeneCluster {
            id: cid,
            name,
            annotation,
            members: mems,
            rep_gene_id,
        });
    }

    ClusterOutput {
        clusters,
        gene_to_cluster,
        unique_proteins: n_uniq,
        candidate_pairs_checked: total_checked,
        verified_edges: total_verified,
    }
}

/// Selects a consensus gene name (if annotated) or `group_<id+1>` and consensus product annotation.
pub fn pick_cluster_name_and_annotation(
    members: &[usize],
    genes: &[Gene],
    fallback_idx: usize,
) -> (String, String) {
    let mut name_counts: HashMap<&str, usize> = HashMap::new();
    let mut prod_counts: HashMap<&str, usize> = HashMap::new();

    for &gid in members {
        let g = &genes[gid];
        if !g.gene_name.is_empty() {
            *name_counts.entry(g.gene_name.as_str()).or_insert(0) += 1;
        }
        if !g.product.is_empty() && g.product != "hypothetical protein" {
            *prod_counts.entry(g.product.as_str()).or_insert(0) += 1;
        }
    }

    let name = name_counts
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(k, _)| k.to_string())
        .unwrap_or_else(|| format!("group_{}", fallback_idx + 1));

    let annotation = prod_counts
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(k, _)| k.to_string())
        .unwrap_or_else(|| "hypothetical protein".to_string());

    (name, annotation)
}

/// Ensures every emitted cluster name is unique across the pangenome, reserving both
/// base names and suffixed names so generated suffixes cannot collide with literal names.
pub fn deduplicate_cluster_name(base: &str, used: &mut HashMap<String, usize>) -> String {
    if !used.contains_key(base) {
        used.insert(base.to_string(), 1);
        return base.to_string();
    }
    let mut suffix = used.get(base).copied().unwrap_or(1) + 1;
    loop {
        let candidate = format!("{}_{}", base, suffix);
        if !used.contains_key(&candidate) {
            used.insert(base.to_string(), suffix);
            used.insert(candidate.clone(), 1);
            return candidate;
        }
        suffix += 1;
    }
}
