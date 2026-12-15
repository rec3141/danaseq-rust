//! Bidirected de Bruijn unitig graph, exact compaction, GFA v1.0 & FASTA I/O.

use std::cmp::Reverse;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::count::KmerTable;
use crate::kmer::{decode_base, revcomp_dna, Kmer};

#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Hash, Debug)]
pub enum Strand {
    Plus,
    Minus,
}

impl Strand {
    #[inline]
    pub fn flip(self) -> Self {
        match self {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
        }
    }

    #[inline]
    pub fn as_char(self) -> char {
        match self {
            Strand::Plus => '+',
            Strand::Minus => '-',
        }
    }
}

/// Oriented reference to a unitig node.
#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Hash, Debug)]
pub struct Oriented {
    pub id: usize,
    pub strand: Strand,
}

impl Oriented {
    #[inline]
    pub fn new(id: usize, strand: Strand) -> Self {
        Self { id, strand }
    }

    #[inline]
    pub fn plus(id: usize) -> Self {
        Self {
            id,
            strand: Strand::Plus,
        }
    }

    #[inline]
    pub fn minus(id: usize) -> Self {
        Self {
            id,
            strand: Strand::Minus,
        }
    }

    #[inline]
    pub fn flip(self) -> Self {
        Self {
            id: self.id,
            strand: self.strand.flip(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Unitig {
    pub seq: Vec<u8>,
    pub kmer_count_sum: u64,
    pub alive: bool,
}

impl Unitig {
    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    #[inline]
    pub fn n_kmers(&self, k: usize) -> usize {
        self.seq.len().saturating_sub(k - 1).max(1)
    }

    #[inline]
    pub fn mean_coverage(&self, k: usize) -> f64 {
        self.kmer_count_sum as f64 / self.n_kmers(k) as f64
    }
}

/// Bidirected unitig graph where every directed edge `u -> v` represents an exact `(k-1)`-bp
/// suffix-prefix overlap and is stored symmetrically with its twin `v.flip() -> u.flip()`.
#[derive(Clone, Debug)]
pub struct UnitigGraph {
    pub k: usize,
    pub unitigs: Vec<Unitig>,
    pub out_plus: Vec<Vec<Oriented>>,
    pub out_minus: Vec<Vec<Oriented>>,
}

impl UnitigGraph {
    pub fn new(k: usize) -> Self {
        Self {
            k,
            unitigs: Vec::new(),
            out_plus: Vec::new(),
            out_minus: Vec::new(),
        }
    }

    pub fn add_unitig(&mut self, seq: Vec<u8>, kmer_count_sum: u64) -> usize {
        let id = self.unitigs.len();
        self.unitigs.push(Unitig {
            seq,
            kmer_count_sum,
            alive: true,
        });
        self.out_plus.push(Vec::new());
        self.out_minus.push(Vec::new());
        id
    }

    #[inline]
    pub fn is_alive(&self, id: usize) -> bool {
        id < self.unitigs.len() && self.unitigs[id].alive
    }

    #[inline]
    pub fn out_edges(&self, u: Oriented) -> &[Oriented] {
        match u.strand {
            Strand::Plus => &self.out_plus[u.id],
            Strand::Minus => &self.out_minus[u.id],
        }
    }

    #[inline]
    pub fn out_edges_mut(&mut self, u: Oriented) -> &mut Vec<Oriented> {
        match u.strand {
            Strand::Plus => &mut self.out_plus[u.id],
            Strand::Minus => &mut self.out_minus[u.id],
        }
    }

    #[inline]
    pub fn out_deg(&self, u: Oriented) -> usize {
        self.out_edges(u).len()
    }

    #[inline]
    pub fn in_deg(&self, u: Oriented) -> usize {
        self.out_edges(u.flip()).len()
    }

    /// Incoming predecessors `p` such that `p -> u`.
    pub fn in_neighbors(&self, u: Oriented) -> Vec<Oriented> {
        self.out_edges(u.flip()).iter().map(|&w| w.flip()).collect()
    }

    /// Add bidirected link `u -> v` and its twin `v.flip() -> u.flip()` (idempotent).
    pub fn add_link(&mut self, u: Oriented, v: Oriented) {
        let out_u = self.out_edges_mut(u);
        if !out_u.contains(&v) {
            out_u.push(v);
        }
        let rev_from = v.flip();
        let rev_to = u.flip();
        let out_rv = self.out_edges_mut(rev_from);
        if !out_rv.contains(&rev_to) {
            out_rv.push(rev_to);
        }
    }

    /// Remove bidirected link `u -> v` and its twin `v.flip() -> u.flip()`.
    pub fn remove_link(&mut self, u: Oriented, v: Oriented) {
        self.out_edges_mut(u).retain(|&x| x != v);
        self.out_edges_mut(v.flip()).retain(|&x| x != u.flip());
    }

    /// Delete unitig `id` and sever all incident bidirected links.
    pub fn delete_unitig(&mut self, id: usize) {
        if !self.is_alive(id) {
            return;
        }
        self.unitigs[id].alive = false;
        let outs_p = std::mem::take(&mut self.out_plus[id]);
        for v in outs_p {
            if v.id != id {
                self.out_edges_mut(v.flip())
                    .retain(|&x| x != Oriented::minus(id));
            }
        }
        let outs_m = std::mem::take(&mut self.out_minus[id]);
        for v in outs_m {
            if v.id != id {
                self.out_edges_mut(v.flip())
                    .retain(|&x| x != Oriented::plus(id));
            }
        }
    }

    pub fn oriented_seq(&self, u: Oriented) -> Vec<u8> {
        match u.strand {
            Strand::Plus => self.unitigs[u.id].seq.clone(),
            Strand::Minus => revcomp_dna(&self.unitigs[u.id].seq),
        }
    }

    pub fn alive_count(&self) -> usize {
        self.unitigs.iter().filter(|u| u.alive).count()
    }

    pub fn total_alive_bp(&self) -> usize {
        self.unitigs
            .iter()
            .filter(|u| u.alive)
            .map(|u| u.seq.len())
            .sum()
    }

    /// Count unique undirected GFA links.
    pub fn link_count(&self) -> usize {
        let mut n = 0usize;
        for id in 0..self.unitigs.len() {
            if !self.unitigs[id].alive {
                continue;
            }
            for strand in [Strand::Plus, Strand::Minus] {
                let u = Oriented::new(id, strand);
                for &v in self.out_edges(u) {
                    if self.is_alive(v.id) && canonical_link_order(u, v) {
                        n += 1;
                    }
                }
            }
        }
        n
    }

    /// Return alive unitig sequences for carry-forward to the next k-mer iteration.
    pub fn unitig_sequences(&self) -> Vec<Vec<u8>> {
        self.unitigs
            .iter()
            .filter(|u| u.alive)
            .map(|u| u.seq.clone())
            .collect()
    }

    /// Compact maximal non-branching node chains into a fresh dense `UnitigGraph`.
    pub fn recompact(&self) -> UnitigGraph {
        let n = self.unitigs.len();
        let mut visited = vec![false; n];
        let mut chains: Vec<Vec<Oriented>> = Vec::new();

        for id in 0..n {
            if !self.unitigs[id].alive || visited[id] {
                continue;
            }
            visited[id] = true;
            let start = Oriented::plus(id);

            let mut right = Vec::new();
            let mut cur = start;
            while self.out_deg(cur) == 1 {
                let next = self.out_edges(cur)[0];
                if !self.is_alive(next.id) || self.in_deg(next) != 1 || visited[next.id] {
                    break;
                }
                visited[next.id] = true;
                right.push(next);
                cur = next;
            }

            let mut left = Vec::new();
            let mut cur_l = start;
            while self.in_deg(cur_l) == 1 {
                let prev = self.out_edges(cur_l.flip())[0].flip();
                if !self.is_alive(prev.id) || self.out_deg(prev) != 1 || visited[prev.id] {
                    break;
                }
                visited[prev.id] = true;
                left.push(prev);
                cur_l = prev;
            }

            left.reverse();
            let mut chain = Vec::with_capacity(left.len() + 1 + right.len());
            chain.extend_from_slice(&left);
            chain.push(start);
            chain.extend_from_slice(&right);
            chains.push(chain);
        }

        let ov = self.k - 1;
        let mut built: Vec<(Vec<u8>, u64, Oriented, Oriented)> = Vec::with_capacity(chains.len());
        for chain in &chains {
            let mut seq = self.oriented_seq(chain[0]);
            let mut kc = self.unitigs[chain[0].id].kmer_count_sum;
            for &node in &chain[1..] {
                let s = self.oriented_seq(node);
                debug_assert!(s.len() >= ov);
                seq.extend_from_slice(&s[ov..]);
                kc = kc.saturating_add(self.unitigs[node.id].kmer_count_sum);
            }
            let first = chain[0];
            let last = *chain.last().unwrap();
            // Canonicalize orientation deterministically.
            let rc = revcomp_dna(&seq);
            if rc < seq {
                built.push((rc, kc, last.flip(), first.flip()));
            } else {
                built.push((seq, kc, first, last));
            }
        }

        // Deterministic sort by descending length, then sequence.
        built.sort_by(|a, b| Reverse(a.0.len()).cmp(&Reverse(b.0.len())).then_with(|| a.0.cmp(&b.0)));

        let mut next_graph = UnitigGraph::new(self.k);
        let mut start_map: HashMap<Oriented, Oriented> = HashMap::with_capacity(built.len() * 2);

        for (new_id, (seq, kc, first, last)) in built.iter().enumerate() {
            next_graph.add_unitig(seq.clone(), *kc);
            start_map.insert(*first, Oriented::plus(new_id));
            start_map.insert(last.flip(), Oriented::minus(new_id));
        }

        for (new_id, (_, _, first, last)) in built.iter().enumerate() {
            for &t in self.out_edges(*last) {
                if self.is_alive(t.id) {
                    if let Some(&mapped) = start_map.get(&t) {
                        next_graph.add_link(Oriented::plus(new_id), mapped);
                    }
                }
            }
            for &t in self.out_edges(first.flip()) {
                if self.is_alive(t.id) {
                    if let Some(&mapped) = start_map.get(&t) {
                        next_graph.add_link(Oriented::minus(new_id), mapped);
                    }
                }
            }
        }

        next_graph
    }

    /// Verify that every GFA link `(u -> v)` satisfies `seq(u)[-(k-1)..] == seq(v)[..(k-1)]`.
    pub fn verify_gfa_overlaps(&self) -> Result<usize, String> {
        let ov = self.k - 1;
        let mut checked = 0usize;
        for id in 0..self.unitigs.len() {
            if !self.unitigs[id].alive {
                continue;
            }
            for strand in [Strand::Plus, Strand::Minus] {
                let u = Oriented::new(id, strand);
                for &v in self.out_edges(u) {
                    if !self.is_alive(v.id) {
                        return Err(format!("link from {:?} points to dead node {:?}", u, v));
                    }
                    if !self.out_edges(v.flip()).contains(&u.flip()) {
                        return Err(format!("asymmetric link {:?} -> {:?}", u, v));
                    }
                    if canonical_link_order(u, v) {
                        let su = self.oriented_seq(u);
                        let sv = self.oriented_seq(v);
                        if su.len() < ov || sv.len() < ov {
                            return Err(format!(
                                "segment shorter than overlap {} on {:?} -> {:?}",
                                ov, u, v
                            ));
                        }
                        if su[su.len() - ov..] != sv[..ov] {
                            return Err(format!(
                                "overlap mismatch on {:?} -> {:?}: {:?} != {:?}",
                                u,
                                v,
                                String::from_utf8_lossy(&su[su.len() - ov..]),
                                String::from_utf8_lossy(&sv[..ov])
                            ));
                        }
                        checked += 1;
                    }
                }
            }
        }
        Ok(checked)
    }

    /// Write the graph in GFA v1.0 format (`H`, `S`, `L` records).
    pub fn write_gfa<P: AsRef<Path>>(&self, path: P) -> io::Result<(usize, usize)> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        writeln!(w, "H\tVN:Z:1.0")?;

        // Assign contiguous 1-based segment names for alive unitigs.
        let mut id_map = vec![0usize; self.unitigs.len()];
        let mut seg_count = 0usize;
        for (id, utg) in self.unitigs.iter().enumerate() {
            if !utg.alive {
                continue;
            }
            seg_count += 1;
            id_map[id] = seg_count;
            let cov = utg.mean_coverage(self.k);
            write!(w, "S\tutg{seg_count}\t")?;
            w.write_all(&utg.seq)?;
            writeln!(
                w,
                "\tLN:i:{}\tKC:i:{}\tdp:f:{:.2}",
                utg.seq.len(),
                utg.kmer_count_sum,
                cov
            )?;
        }

        let ov = self.k - 1;
        let mut link_count = 0usize;
        for id in 0..self.unitigs.len() {
            if !self.unitigs[id].alive {
                continue;
            }
            for strand in [Strand::Plus, Strand::Minus] {
                let u = Oriented::new(id, strand);
                for &v in self.out_edges(u) {
                    if self.is_alive(v.id) && canonical_link_order(u, v) {
                        writeln!(
                            w,
                            "L\tutg{}\t{}\tutg{}\t{}\t{}M",
                            id_map[u.id],
                            u.strand.as_char(),
                            id_map[v.id],
                            v.strand.as_char(),
                            ov
                        )?;
                        link_count += 1;
                    }
                }
            }
        }
        w.flush()?;
        Ok((seg_count, link_count))
    }

    /// Returns `true` when `id` is an isolated circular self-loop with exact `(k-1)` overlap.
    pub fn is_circular_unitig(&self, id: usize) -> bool {
        if !self.is_alive(id) {
            return false;
        }
        let u = &self.unitigs[id];
        let ov = self.k.saturating_sub(1);
        if ov == 0 || u.seq.len() <= ov {
            return false;
        }
        let p = Oriented::plus(id);
        let m = Oriented::minus(id);
        let out_p = self.out_edges(p);
        let out_m = self.out_edges(m);
        out_p.len() == 1
            && out_p[0] == p
            && out_m.len() == 1
            && out_m[0] == m
            && u.seq[..ov] == u.seq[u.seq.len() - ov..]
    }

    /// Returns the FASTA-emitted sequence slice for `id` (trimming the redundant `(k-1)`-mer
    /// wrap overlap on circular self-loop unitigs) along with its circular flag.
    #[inline]
    pub fn fasta_seq_and_circular(&self, id: usize) -> (&[u8], bool) {
        let u = &self.unitigs[id];
        if self.is_circular_unitig(id) {
            (&u.seq[..u.seq.len() - (self.k - 1)], true)
        } else {
            (&u.seq, false)
        }
    }

    /// Write contigs with length `>= min_contig` in FASTA format (sorted by descending length).
    /// Circular unitigs have their redundant trailing `(k-1)`-mer overlap trimmed and are marked
    /// `circular=yes` in the FASTA header.
    pub fn write_fasta<P: AsRef<Path>>(
        &self,
        path: P,
        min_contig: usize,
    ) -> io::Result<AssemblyStats> {
        let mut indices: Vec<usize> = (0..self.unitigs.len())
            .filter(|&i| self.unitigs[i].alive && self.fasta_seq_and_circular(i).0.len() >= min_contig)
            .collect();
        indices.sort_by(|&a, &b| {
            let sa = self.fasta_seq_and_circular(a).0;
            let sb = self.fasta_seq_and_circular(b).0;
            Reverse(sa.len())
                .cmp(&Reverse(sb.len()))
                .then_with(|| sa.cmp(sb))
        });

        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        for (rank, &id) in indices.iter().enumerate() {
            let u = &self.unitigs[id];
            let (seq, is_circ) = self.fasta_seq_and_circular(id);
            let cov = u.mean_coverage(self.k);
            let circ_str = if is_circ { "yes" } else { "no" };
            writeln!(
                w,
                ">ctg{:06} length={} cov={:.2} circular={}",
                rank + 1,
                seq.len(),
                cov,
                circ_str
            )?;
            for chunk in seq.chunks(80) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
        w.flush()?;

        Ok(self.compute_stats(min_contig))
    }

    pub fn compute_stats(&self, min_contig: usize) -> AssemblyStats {
        let mut lens: Vec<usize> = (0..self.unitigs.len())
            .filter(|&i| self.unitigs[i].alive)
            .map(|i| self.fasta_seq_and_circular(i).0.len())
            .filter(|&l| l >= min_contig)
            .collect();
        lens.sort_unstable_by(|a, b| b.cmp(a));

        let total_bp: usize = lens.iter().sum();
        let max_len = lens.first().copied().unwrap_or(0);
        let mut n50 = 0usize;
        let mut l50 = 0usize;
        let half = (total_bp + 1) / 2;
        let mut acc = 0usize;
        for (i, &l) in lens.iter().enumerate() {
            acc += l;
            if acc >= half {
                n50 = l;
                l50 = i + 1;
                break;
            }
        }

        let mut gc = 0usize;
        let mut acgt = 0usize;
        let mut n_bases = 0usize;
        for i in 0..self.unitigs.len() {
            if !self.unitigs[i].alive {
                continue;
            }
            let seq = self.fasta_seq_and_circular(i).0;
            if seq.len() >= min_contig {
                for &b in seq {
                    match b {
                        b'G' | b'C' | b'g' | b'c' => {
                            gc += 1;
                            acgt += 1;
                        }
                        b'A' | b'T' | b'a' | b't' => {
                            acgt += 1;
                        }
                        b'N' | b'n' => {
                            n_bases += 1;
                        }
                        _ => {}
                    }
                }
            }
        }

        AssemblyStats {
            n_contigs: lens.len(),
            total_bp,
            n50,
            l50,
            max_contig: max_len,
            gc_pct: if acgt > 0 {
                100.0 * gc as f64 / acgt as f64
            } else {
                0.0
            },
            n_bases,
            gfa_segments: self.alive_count(),
            gfa_links: self.link_count(),
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct AssemblyStats {
    pub n_contigs: usize,
    pub total_bp: usize,
    pub n50: usize,
    pub l50: usize,
    pub max_contig: usize,
    pub gc_pct: f64,
    pub n_bases: usize,
    pub gfa_segments: usize,
    pub gfa_links: usize,
}

#[inline]
fn canonical_link_order(u: Oriented, v: Oriented) -> bool {
    let rev_u = v.flip();
    let rev_v = u.flip();
    (u.id, u.strand, v.id, v.strand) <= (rev_u.id, rev_u.strand, rev_v.id, rev_v.strand)
}

#[inline]
fn unique_out_neighbor<K: Kmer>(table: &KmerTable<K>, km: K, k: usize) -> Option<K> {
    let mut found: Option<K> = None;
    for b in 0..4u8 {
        let next = km.push_right(b, k);
        let (canon, _) = next.canonical(k);
        if table.contains(canon) {
            if found.is_some() {
                return None;
            }
            found = Some(next);
        }
    }
    found
}

#[inline]
fn unique_in_neighbor<K: Kmer>(table: &KmerTable<K>, km: K, k: usize) -> Option<K> {
    let mut found: Option<K> = None;
    for b in 0..4u8 {
        let prev = km.push_left(b, k);
        let (canon, _) = prev.canonical(k);
        if table.contains(canon) {
            if found.is_some() {
                return None;
            }
            found = Some(prev);
        }
    }
    found
}

/// Compact all solid canonical k-mers in `table` into maximal unitigs and exact `(k-1)` links.
pub fn compact_from_kmers<K: Kmer>(table: &mut KmerTable<K>, k: usize) -> UnitigGraph {
    let mut raw_unitigs: Vec<(Vec<u8>, u64)> = Vec::new();
    let n_shards = table.num_shards();

    for sh in 0..n_shards {
        let cap = table.shard_capacity(sh);
        for slot in 0..cap {
            let Some((seed, seed_count)) = table.slot_unvisited(sh, slot) else {
                continue;
            };
            table.mark_visited(seed);

            let mut kc_sum = seed_count as u64;
            let mut right_bases: Vec<u8> = Vec::new();
            let mut cur = seed;
            loop {
                let Some(next) = unique_out_neighbor(table, cur, k) else {
                    break;
                };
                // Require unique predecessor for `next` and forbid immediate self/hairpin folding.
                if unique_in_neighbor(table, next, k) != Some(cur) {
                    break;
                }
                let (next_canon, _) = next.canonical(k);
                let (cur_canon, _) = cur.canonical(k);
                if next_canon == cur_canon || table.is_visited(next_canon) {
                    break;
                }
                let c = table.mark_visited(next_canon).unwrap_or(1);
                kc_sum = kc_sum.saturating_add(c as u64);
                right_bases.push(decode_base(next.last_base()));
                cur = next;
            }

            let mut left_bases: Vec<u8> = Vec::new();
            let mut cur_l = seed;
            loop {
                let Some(prev) = unique_in_neighbor(table, cur_l, k) else {
                    break;
                };
                if unique_out_neighbor(table, prev, k) != Some(cur_l) {
                    break;
                }
                let (prev_canon, _) = prev.canonical(k);
                let (cur_canon, _) = cur_l.canonical(k);
                if prev_canon == cur_canon || table.is_visited(prev_canon) {
                    break;
                }
                let c = table.mark_visited(prev_canon).unwrap_or(1);
                kc_sum = kc_sum.saturating_add(c as u64);
                left_bases.push(decode_base(prev.first_base(k)));
                cur_l = prev;
            }

            left_bases.reverse();
            let mut seq = Vec::with_capacity(left_bases.len() + k + right_bases.len());
            seq.extend_from_slice(&left_bases);
            seq.extend_from_slice(&seed.to_dna(k));
            seq.extend_from_slice(&right_bases);

            let rc = revcomp_dna(&seq);
            if rc < seq {
                raw_unitigs.push((rc, kc_sum));
            } else {
                raw_unitigs.push((seq, kc_sum));
            }
        }
    }

    // Sort deterministically so node IDs do not depend on hash-table ordering.
    raw_unitigs.sort_by(|a, b| Reverse(a.0.len()).cmp(&Reverse(b.0.len())).then_with(|| a.0.cmp(&b.0)));

    let mut graph = UnitigGraph::new(k);
    let mut first_kmer_map: HashMap<K, Oriented> = HashMap::with_capacity(raw_unitigs.len() * 2);

    for (seq, kc) in raw_unitigs {
        let id = graph.add_unitig(seq, kc);
        let s = &graph.unitigs[id].seq;
        let first_plus = K::from_slice(&s[..k]).expect("valid ACGT unitig prefix");
        let last_plus = K::from_slice(&s[s.len() - k..]).expect("valid ACGT unitig suffix");
        let first_minus = last_plus.revcomp(k);
        first_kmer_map.insert(first_plus, Oriented::plus(id));
        first_kmer_map.insert(first_minus, Oriented::minus(id));
    }

    // Wire exact de Bruijn links in O(N_unitigs) via 4-way extension from each unitig's end k-mer.
    let n_utg = graph.unitigs.len();
    for id in 0..n_utg {
        let s = &graph.unitigs[id].seq;
        let first_plus = K::from_slice(&s[..k]).unwrap();
        let last_plus = K::from_slice(&s[s.len() - k..]).unwrap();
        let last_minus = first_plus.revcomp(k);

        let mut plus_targets = Vec::new();
        for b in 0..4u8 {
            let next = last_plus.push_right(b, k);
            if let Some(&target) = first_kmer_map.get(&next) {
                plus_targets.push(target);
            }
        }
        let mut minus_targets = Vec::new();
        for b in 0..4u8 {
            let next = last_minus.push_right(b, k);
            if let Some(&target) = first_kmer_map.get(&next) {
                minus_targets.push(target);
            }
        }

        for t in plus_targets {
            graph.add_link(Oriented::plus(id), t);
        }
        for t in minus_targets {
            graph.add_link(Oriented::minus(id), t);
        }
    }

    graph
}
