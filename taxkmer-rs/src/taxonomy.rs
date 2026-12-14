//! Taxonomy tree representation, loaders (NCBI nodes/names, ktaxonomy.tsv,
//! 7/8-rank GTDB lineage TSV), fast LCA, GTDB lineage formatting, and
//! Kraken2 6-column report generation.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

#[derive(Clone, Debug)]
pub struct TaxNode {
    pub ext_taxid: u32,
    pub parent: u32, // dense node_id (1 = root, parent[1] = 1)
    pub depth: u16,
    pub rank_code: String,
    pub name: String,
}

#[derive(Clone, Debug)]
pub struct Taxonomy {
    /// Index 0 is a sentinel for unclassified (ext_taxid = 0).
    /// Index 1 is always root (ext_taxid = 1, parent = 1, depth = 0).
    pub nodes: Vec<TaxNode>,
    pub ext_to_dense: HashMap<u32, u32>,
    /// Children list per dense node_id (populated via `rebuild_children`).
    pub children: Vec<Vec<u32>>,
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct LineageEntry {
    pub genome_id: String,
    pub dense_id: u32,
    pub ext_taxid: u32,
    pub fasta_path: Option<String>,
}

impl Taxonomy {
    pub fn new_empty() -> Self {
        let mut ext_to_dense = HashMap::new();
        ext_to_dense.insert(0, 0);
        ext_to_dense.insert(1, 1);
        let nodes = vec![
            TaxNode {
                ext_taxid: 0,
                parent: 0,
                depth: 0,
                rank_code: "U".to_string(),
                name: "unclassified".to_string(),
            },
            TaxNode {
                ext_taxid: 1,
                parent: 1,
                depth: 0,
                rank_code: "R".to_string(),
                name: "root".to_string(),
            },
        ];
        let mut t = Self {
            nodes,
            ext_to_dense,
            children: Vec::new(),
        };
        t.rebuild_children();
        t
    }

    pub fn num_nodes(&self) -> usize {
        self.nodes.len() - 1 // exclude sentinel 0
    }

    #[inline]
    pub fn dense_of(&self, ext_taxid: u32) -> Option<u32> {
        self.ext_to_dense.get(&ext_taxid).copied()
    }

    #[inline]
    pub fn ext_of(&self, dense_id: u32) -> u32 {
        self.nodes
            .get(dense_id as usize)
            .map(|n| n.ext_taxid)
            .unwrap_or(0)
    }

    #[inline]
    pub fn parent_of(&self, dense_id: u32) -> u32 {
        self.nodes
            .get(dense_id as usize)
            .map(|n| n.parent)
            .unwrap_or(0)
    }

    #[inline]
    pub fn name_of(&self, dense_id: u32) -> &str {
        self.nodes
            .get(dense_id as usize)
            .map(|n| n.name.as_str())
            .unwrap_or("unclassified")
    }

    #[allow(dead_code)]
    #[inline]
    pub fn rank_of(&self, dense_id: u32) -> &str {
        self.nodes
            .get(dense_id as usize)
            .map(|n| n.rank_code.as_str())
            .unwrap_or("U")
    }

    /// Lowest common ancestor of two dense node IDs in O(depth).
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
        let nodes = &self.nodes;
        let mut da = nodes[a as usize].depth;
        let mut db = nodes[b as usize].depth;
        while da > db {
            a = nodes[a as usize].parent;
            da -= 1;
        }
        while db > da {
            b = nodes[b as usize].parent;
            db -= 1;
        }
        while a != b {
            let pa = nodes[a as usize].parent;
            let pb = nodes[b as usize].parent;
            if pa == a && pb == b {
                return 1;
            }
            a = pa;
            b = pb;
        }
        a
    }

    /// Return true if `desc` is equal to or a descendant of `anc`.
    #[inline]
    pub fn is_ancestor(&self, anc: u32, mut desc: u32) -> bool {
        if anc == 0 || desc == 0 {
            return false;
        }
        let anc_depth = self.nodes[anc as usize].depth;
        while self.nodes[desc as usize].depth > anc_depth {
            desc = self.nodes[desc as usize].parent;
        }
        desc == anc
    }

    /// Rebuild adjacency lists and depths from parent pointers.
    pub fn rebuild_children(&mut self) {
        let n = self.nodes.len();
        self.children = vec![Vec::new(); n];
        for id in 2..n {
            let p = self.nodes[id].parent as usize;
            if p >= 1 && p < n && p != id {
                self.children[p].push(id as u32);
            } else {
                self.nodes[id].parent = 1;
                self.children[1].push(id as u32);
            }
        }
        // BFS from root (1) to compute exact depths cleanly.
        self.nodes[0].depth = 0;
        self.nodes[1].depth = 0;
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(1u32);
        let mut visited = vec![false; n];
        visited[1] = true;
        while let Some(u) = queue.pop_front() {
            let d = self.nodes[u as usize].depth;
            for &v in &self.children[u as usize] {
                if !visited[v as usize] {
                    visited[v as usize] = true;
                    self.nodes[v as usize].depth = d.saturating_add(1);
                    queue.push_back(v);
                }
            }
        }
    }

    /// Assign Kraken2-style rank codes (R, D, K, P, C, O, F, G, S and numbered
    /// intermediate sub-ranks such as S1, G1) via DFS from root.
    fn assign_kraken_rank_codes(&mut self, raw_ranks: &[String]) {
        fn canonical_code(raw: &str) -> Option<&'static str> {
            match raw {
                "root" | "R" => Some("R"),
                "superkingdom" | "domain" | "D" => Some("D"),
                "kingdom" | "K" => Some("K"),
                "phylum" | "P" => Some("P"),
                "class" | "C" => Some("C"),
                "order" | "O" => Some("O"),
                "family" | "F" => Some("F"),
                "genus" | "G" => Some("G"),
                "species" | "S" => Some("S"),
                _ => None,
            }
        }

        // Stack holds (node_id, base_code, sub_level)
        let mut stack: Vec<(u32, &'static str, u32)> = vec![(1, "R", 0)];
        while let Some((u, parent_base, parent_sub)) = stack.pop() {
            let (code_str, next_base, next_sub) = if u == 1 {
                ("R".to_string(), "R", 0)
            } else if let Some(c) = canonical_code(&raw_ranks[u as usize]) {
                (c.to_string(), c, 0)
            } else {
                let sub = parent_sub + 1;
                (format!("{parent_base}{sub}"), parent_base, sub)
            };
            self.nodes[u as usize].rank_code = code_str;
            for &v in &self.children[u as usize] {
                stack.push((v, next_base, next_sub));
            }
        }
    }

    /// Load taxonomy from NCBI `nodes.dmp` and `names.dmp`.
    pub fn from_ncbi_dmp(nodes_path: &Path, names_path: &Path) -> io::Result<Self> {
        let mut raw_parent: HashMap<u32, u32> = HashMap::new();
        let mut raw_rank: HashMap<u32, String> = HashMap::new();
        let mut ext_ids: Vec<u32> = Vec::new();

        {
            let file = File::open(nodes_path)?;
            let reader = BufReader::with_capacity(256 * 1024, file);
            for line in reader.lines() {
                let line = line?;
                if line.is_empty() {
                    continue;
                }
                let mut parts = line.split('|');
                let tid: u32 = parts
                    .next()
                    .and_then(|s| s.trim().parse().ok())
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "bad taxid in nodes.dmp"))?;
                let pid: u32 = parts
                    .next()
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or(1);
                let rank = parts.next().map(|s| s.trim().to_string()).unwrap_or_default();
                raw_parent.insert(tid, pid);
                raw_rank.insert(tid, rank);
                if tid != 1 {
                    ext_ids.push(tid);
                }
            }
        }

        let mut sci_names: HashMap<u32, String> = HashMap::new();
        {
            let file = File::open(names_path)?;
            let reader = BufReader::with_capacity(256 * 1024, file);
            for line in reader.lines() {
                let line = line?;
                if line.is_empty() {
                    continue;
                }
                let parts: Vec<&str> = line.split('|').collect();
                if parts.len() >= 4 && parts[3].trim() == "scientific name" {
                    if let Ok(tid) = parts[0].trim().parse::<u32>() {
                        sci_names.insert(tid, parts[1].trim().to_string());
                    }
                }
            }
        }

        ext_ids.sort_unstable();
        ext_ids.dedup();

        let mut tax = Self::new_empty();
        if let Some(root_name) = sci_names.get(&1) {
            tax.nodes[1].name = root_name.clone();
        }
        let mut dense_raw_ranks = vec!["U".to_string(), "root".to_string()];

        for &tid in &ext_ids {
            let dense_id = tax.nodes.len() as u32;
            tax.ext_to_dense.insert(tid, dense_id);
            tax.nodes.push(TaxNode {
                ext_taxid: tid,
                parent: 1, // resolved below
                depth: 0,
                rank_code: String::new(),
                name: sci_names
                    .get(&tid)
                    .cloned()
                    .unwrap_or_else(|| format!("taxid_{tid}")),
            });
            dense_raw_ranks.push(raw_rank.remove(&tid).unwrap_or_default());
        }

        for i in 2..tax.nodes.len() {
            let ext_tid = tax.nodes[i].ext_taxid;
            let ext_pid = raw_parent.get(&ext_tid).copied().unwrap_or(1);
            let dense_pid = tax.ext_to_dense.get(&ext_pid).copied().unwrap_or(1);
            tax.nodes[i].parent = dense_pid;
        }

        tax.rebuild_children();
        tax.assign_kraken_rank_codes(&dense_raw_ranks);
        Ok(tax)
    }

    /// Load taxonomy from `ktaxonomy.tsv` (`taxid | parent | rank_code | depth | name`).
    pub fn from_ktaxonomy(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        let reader = BufReader::with_capacity(256 * 1024, file);
        let mut entries: Vec<(u32, u32, String, String)> = Vec::new();
        for line in reader.lines() {
            let line = line?;
            if line.is_empty() {
                continue;
            }
            let parts: Vec<&str> = line.split('|').map(|s| s.trim()).collect();
            if parts.len() < 5 {
                continue;
            }
            let tid: u32 = match parts[0].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let pid: u32 = parts[1].parse().unwrap_or(1);
            let rcode = parts[2].to_string();
            let name = parts[4].to_string();
            entries.push((tid, pid, rcode, name));
        }

        let mut tax = Self::new_empty();
        let mut raw_parents: Vec<u32> = vec![0, 1];
        for (tid, pid, rcode, name) in entries {
            if tid == 1 {
                tax.nodes[1].name = name;
                tax.nodes[1].rank_code = if rcode.is_empty() { "R".to_string() } else { rcode };
                continue;
            }
            let dense_id = tax.nodes.len() as u32;
            tax.ext_to_dense.insert(tid, dense_id);
            tax.nodes.push(TaxNode {
                ext_taxid: tid,
                parent: 1,
                depth: 0,
                rank_code: rcode,
                name,
            });
            raw_parents.push(pid);
        }
        for i in 2..tax.nodes.len() {
            let ext_pid = raw_parents[i];
            tax.nodes[i].parent = tax.ext_to_dense.get(&ext_pid).copied().unwrap_or(1);
        }
        tax.rebuild_children();
        Ok(tax)
    }

    /// Build a taxonomy tree from a 7-rank (or 8-rank with `t__` strain) GTDB-style
    /// lineage TSV: `genome_id\td__...;p__...;c__...;o__...;f__...;g__...;s__...[;t__...][\tfasta_path]`.
    pub fn from_lineage_tsv(path: &Path) -> io::Result<(Self, Vec<LineageEntry>)> {
        let file = File::open(path)?;
        let reader = BufReader::with_capacity(256 * 1024, file);

        let mut tax = Self::new_empty();
        // Keyed by (parent_dense_id, rank_code, taxon_name) -> dense_id
        let mut key_to_dense: HashMap<(u32, String, String), u32> = HashMap::new();
        let mut next_ext_taxid: u32 = 2;
        let mut entries = Vec::new();

        for (line_idx, line) in reader.lines().enumerate() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 2 {
                continue;
            }
            let genome_id = cols[0].trim();
            let lineage = cols[1].trim();
            // Skip header row when present.
            if line_idx == 0
                && (genome_id.eq_ignore_ascii_case("genome_id")
                    || genome_id.eq_ignore_ascii_case("user_genome")
                    || lineage.eq_ignore_ascii_case("lineage")
                    || lineage.eq_ignore_ascii_case("classification"))
            {
                continue;
            }
            let fasta_path = cols
                .get(2)
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .map(|s| s.to_string());

            let mut parent_dense: u32 = 1;
            for part in lineage.split(';') {
                let part = part.trim();
                if part.is_empty() {
                    continue;
                }
                let (rank_code, raw_name) = if let Some(rest) = part.strip_prefix("d__") {
                    ("D", rest)
                } else if let Some(rest) = part.strip_prefix("k__") {
                    ("K", rest)
                } else if let Some(rest) = part.strip_prefix("p__") {
                    ("P", rest)
                } else if let Some(rest) = part.strip_prefix("c__") {
                    ("C", rest)
                } else if let Some(rest) = part.strip_prefix("o__") {
                    ("O", rest)
                } else if let Some(rest) = part.strip_prefix("f__") {
                    ("F", rest)
                } else if let Some(rest) = part.strip_prefix("g__") {
                    ("G", rest)
                } else if let Some(rest) = part.strip_prefix("s__") {
                    ("S", rest)
                } else if let Some(rest) = part.strip_prefix("t__") {
                    ("S1", rest)
                } else {
                    ("S1", part)
                };
                let name = raw_name.trim();
                if name.is_empty() {
                    continue;
                }
                let key = (parent_dense, rank_code.to_string(), name.to_string());
                let dense_id = if let Some(&existing) = key_to_dense.get(&key) {
                    existing
                } else {
                    let ext_tid = next_ext_taxid;
                    next_ext_taxid += 1;
                    let id = tax.nodes.len() as u32;
                    tax.ext_to_dense.insert(ext_tid, id);
                    tax.nodes.push(TaxNode {
                        ext_taxid: ext_tid,
                        parent: parent_dense,
                        depth: 0,
                        rank_code: rank_code.to_string(),
                        name: name.to_string(),
                    });
                    key_to_dense.insert(key, id);
                    id
                };
                parent_dense = dense_id;
            }

            let ext_taxid = tax.nodes[parent_dense as usize].ext_taxid;
            entries.push(LineageEntry {
                genome_id: genome_id.to_string(),
                dense_id: parent_dense,
                ext_taxid,
                fasta_path,
            });
        }

        tax.rebuild_children();
        Ok((tax, entries))
    }

    /// Build a GTDB-style lineage string (`d__X;p__Y;...;s__Z`) for a dense node ID.
    pub fn build_gtdb_lineage(&self, dense_id: u32) -> String {
        if dense_id == 0 || (dense_id as usize) >= self.nodes.len() {
            return "Unclassified".to_string();
        }
        let mut parts: [Option<String>; 7] = [None, None, None, None, None, None, None];
        let mut curr = dense_id;
        let mut steps = 0usize;
        while curr != 0 && curr != 1 && steps < 256 {
            steps += 1;
            let node = &self.nodes[curr as usize];
            match node.rank_code.as_str() {
                "D" => parts[0] = Some(format!("d__{}", node.name)),
                "P" => parts[1] = Some(format!("p__{}", node.name)),
                "C" => parts[2] = Some(format!("c__{}", node.name)),
                "O" => parts[3] = Some(format!("o__{}", node.name)),
                "F" => parts[4] = Some(format!("f__{}", node.name)),
                "G" => parts[5] = Some(format!("g__{}", node.name)),
                "S" => parts[6] = Some(format!("s__{}", node.name)),
                _ => {}
            }
            let p = node.parent;
            if p == curr {
                break;
            }
            curr = p;
        }
        let collected: Vec<String> = parts.into_iter().flatten().collect();
        if collected.is_empty() {
            if dense_id == 1 {
                "root".to_string()
            } else {
                self.nodes[dense_id as usize].name.clone()
            }
        } else {
            collected.join(";")
        }
    }

    /// Write an exact 6-column Kraken2 `--report` file from per-node direct assignment counts.
    /// `direct_counts` is indexed by dense node ID (index 0 = unclassified count).
    pub fn write_kraken_report<W: Write>(
        &self,
        writer: &mut W,
        direct_counts: &[u64],
        report_zero_counts: bool,
    ) -> io::Result<()> {
        let n = self.nodes.len();
        assert_eq!(direct_counts.len(), n);
        let total: u64 = direct_counts.iter().sum();

        // Accumulate clade counts bottom-up by processing nodes in descending depth order.
        let mut clade_counts = direct_counts.to_vec();
        let mut order: Vec<u32> = (1..n as u32).collect();
        order.sort_unstable_by(|&a, &b| self.nodes[b as usize].depth.cmp(&self.nodes[a as usize].depth));
        for &u in &order {
            if u == 1 {
                continue;
            }
            let p = self.nodes[u as usize].parent;
            clade_counts[p as usize] += clade_counts[u as usize];
        }

        let fmt_pct = |count: u64| -> f64 {
            if total == 0 {
                0.0
            } else {
                (count as f64) * 100.0 / (total as f64)
            }
        };

        // Row 0: unclassified
        let unclass = direct_counts[0];
        if unclass > 0 || report_zero_counts || total == 0 {
            writeln!(
                writer,
                "{:6.2}\t{}\t{}\tU\t0\tunclassified",
                fmt_pct(unclass),
                unclass,
                unclass
            )?;
        }

        // DFS from root (1), ordering children by descending clade_counts, tie-break ext_taxid.
        fn emit_dfs<W: Write>(
            tax: &Taxonomy,
            writer: &mut W,
            u: u32,
            clade_counts: &[u64],
            direct_counts: &[u64],
            total: u64,
            report_zero_counts: bool,
        ) -> io::Result<()> {
            let cc = clade_counts[u as usize];
            if cc == 0 && !report_zero_counts {
                return Ok(());
            }
            let dc = direct_counts[u as usize];
            let node = &tax.nodes[u as usize];
            let pct = if total == 0 {
                0.0
            } else {
                (cc as f64) * 100.0 / (total as f64)
            };
            let indent = "  ".repeat(node.depth as usize);
            writeln!(
                writer,
                "{:6.2}\t{}\t{}\t{}\t{}\t{}{}",
                pct, cc, dc, node.rank_code, node.ext_taxid, indent, node.name
            )?;

            let mut kids = tax.children[u as usize].clone();
            kids.sort_unstable_by(|&a, &b| {
                clade_counts[b as usize]
                    .cmp(&clade_counts[a as usize])
                    .then_with(|| tax.nodes[a as usize].ext_taxid.cmp(&tax.nodes[b as usize].ext_taxid))
            });
            for v in kids {
                emit_dfs(tax, writer, v, clade_counts, direct_counts, total, report_zero_counts)?;
            }
            Ok(())
        }

        emit_dfs(self, writer, 1, &clade_counts, direct_counts, total, report_zero_counts)?;
        Ok(())
    }

    pub fn write_binary<W: Write>(&self, w: &mut W) -> io::Result<()> {
        let count = self.nodes.len() as u32;
        w.write_all(&count.to_le_bytes())?;
        for node in &self.nodes {
            w.write_all(&node.ext_taxid.to_le_bytes())?;
            w.write_all(&node.parent.to_le_bytes())?;
            w.write_all(&node.depth.to_le_bytes())?;
            let rc_bytes = node.rank_code.as_bytes();
            w.write_all(&(rc_bytes.len() as u16).to_le_bytes())?;
            w.write_all(rc_bytes)?;
            let name_bytes = node.name.as_bytes();
            w.write_all(&(name_bytes.len() as u32).to_le_bytes())?;
            w.write_all(name_bytes)?;
        }
        Ok(())
    }

    pub fn read_binary<R: Read>(r: &mut R) -> io::Result<Self> {
        let mut buf4 = [0u8; 4];
        let mut buf2 = [0u8; 2];
        r.read_exact(&mut buf4)?;
        let count = u32::from_le_bytes(buf4) as usize;
        if count < 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "taxonomy table has fewer than 2 nodes",
            ));
        }
        let mut nodes = Vec::with_capacity(count);
        let mut ext_to_dense = HashMap::with_capacity(count);
        for i in 0..count {
            r.read_exact(&mut buf4)?;
            let ext_taxid = u32::from_le_bytes(buf4);
            r.read_exact(&mut buf4)?;
            let parent = u32::from_le_bytes(buf4);
            r.read_exact(&mut buf2)?;
            let depth = u16::from_le_bytes(buf2);
            r.read_exact(&mut buf2)?;
            let rc_len = u16::from_le_bytes(buf2) as usize;
            let mut rc_buf = vec![0u8; rc_len];
            r.read_exact(&mut rc_buf)?;
            let rank_code = String::from_utf8(rc_buf)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            r.read_exact(&mut buf4)?;
            let name_len = u32::from_le_bytes(buf4) as usize;
            let mut name_buf = vec![0u8; name_len];
            r.read_exact(&mut name_buf)?;
            let name = String::from_utf8(name_buf)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

            ext_to_dense.insert(ext_taxid, i as u32);
            nodes.push(TaxNode {
                ext_taxid,
                parent,
                depth,
                rank_code,
                name,
            });
        }
        let mut tax = Self {
            nodes,
            ext_to_dense,
            children: Vec::new(),
        };
        tax.rebuild_children();
        Ok(tax)
    }
}
