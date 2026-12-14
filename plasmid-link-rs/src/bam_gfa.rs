//! Channel 3: Paired-end BAM cross-contig mate-pair bridge counter and GFA
//! assembly-graph 1-hop / 2-hop MGE-to-MAG linker.

use std::collections::{HashMap, HashSet};
use std::io::{self, BufReader, Read};
use std::path::Path;

use crate::gzip::{open_maybe_gz, GzReader};

/// Paired-end BAM cross-contig bridge evidence for one `(mge_idx, mag_idx)` pair.
#[derive(Clone, Debug, Default)]
pub struct PairedEndEvidence {
    pub bridges: usize,
    pub total_mge_bridges: usize,
    pub purity: f64,
}

/// Assembly-graph GFA linkage evidence for one `(mge_idx, mag_idx)` pair.
#[derive(Clone, Debug, Default)]
pub struct GraphLinkEvidence {
    /// Shortest path distance (`1` = direct edge, `2` = 2-hop via non-hub connector).
    pub hops: u8,
    pub direct_edges: usize,
    pub two_hop_paths: usize,
    pub purity: f64,
}

/// Scans one or more BAM files and counts cross-contig paired-end bridges between
/// candidate MGE contigs and host MAG contigs (excluding self-contig pairs).
pub fn scan_bams(
    bam_paths: &[impl AsRef<Path>],
    mge_id_to_idx: &HashMap<String, usize>,
    contig_to_mag: &HashMap<String, usize>,
    min_mapq: u8,
) -> io::Result<(HashMap<(usize, usize), PairedEndEvidence>, usize)> {
    // Track R1 and R2 bridge counts separately so each read pair is counted at most once.
    let mut r1_counts: HashMap<(usize, usize), usize> = HashMap::new();
    let mut r2_counts: HashMap<(usize, usize), usize> = HashMap::new();
    let mut total_records = 0usize;

    for path in bam_paths {
        let gz = GzReader::open(path.as_ref())?;
        let mut reader = BufReader::with_capacity(256 * 1024, gz);

        // Verify BAM magic (`BAM\x01`).
        let mut magic = [0u8; 4];
        reader.read_exact(&mut magic)?;
        if &magic != b"BAM\x01" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{} is not a valid BAM file", path.as_ref().display()),
            ));
        }

        let l_text = read_u32_le(&mut reader)? as usize;
        skip_bytes(&mut reader, l_text)?;

        let n_ref = read_u32_le(&mut reader)? as usize;
        let mut ref_mge: Vec<Option<usize>> = Vec::with_capacity(n_ref);
        let mut ref_mag: Vec<Option<usize>> = Vec::with_capacity(n_ref);
        let mut name_buf = Vec::new();

        for _ in 0..n_ref {
            let l_name = read_u32_le(&mut reader)? as usize;
            name_buf.resize(l_name, 0);
            reader.read_exact(&mut name_buf)?;
            let _l_ref = read_u32_le(&mut reader)?;
            while name_buf.last() == Some(&0) {
                name_buf.pop();
            }
            let rname = String::from_utf8_lossy(&name_buf);
            ref_mge.push(mge_id_to_idx.get(rname.as_ref()).copied());
            ref_mag.push(contig_to_mag.get(rname.as_ref()).copied());
        }

        let mut bs_buf = [0u8; 4];
        let mut hdr = [0u8; 32];
        loop {
            match read_exact_or_eof(&mut reader, &mut bs_buf)? {
                false => break,
                true => {}
            }
            let block_size = u32::from_le_bytes(bs_buf) as usize;
            if block_size < 32 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated BAM alignment record",
                ));
            }
            reader.read_exact(&mut hdr)?;
            skip_bytes(&mut reader, block_size - 32)?;
            total_records += 1;

            let ref_id = i32::from_le_bytes([hdr[0], hdr[1], hdr[2], hdr[3]]);
            let mapq = hdr[9];
            let flag = u16::from_le_bytes([hdr[14], hdr[15]]);
            let next_ref_id = i32::from_le_bytes([hdr[20], hdr[21], hdr[22], hdr[23]]);

            // Keep mapped primary paired reads whose mate maps to a different reference contig.
            if (flag & 0x1) == 0
                || (flag & 0x4) != 0
                || (flag & 0x8) != 0
                || (flag & 0x100) != 0
                || (flag & 0x400) != 0
                || (flag & 0x800) != 0
            {
                continue;
            }
            if mapq < min_mapq {
                continue;
            }
            if ref_id < 0 || next_ref_id < 0 || ref_id == next_ref_id {
                continue;
            }
            let r1_idx = ref_id as usize;
            let r2_idx = next_ref_id as usize;
            if r1_idx >= n_ref || r2_idx >= n_ref {
                continue;
            }

            let is_first = (flag & 0x40) != 0;
            let target = if is_first {
                &mut r1_counts
            } else {
                &mut r2_counts
            };

            // Check both orientations: (this read on MGE, mate on MAG) and (this read on MAG, mate on MGE).
            if let (Some(mge_i), Some(mag_i)) = (ref_mge[r1_idx], ref_mag[r2_idx]) {
                *target.entry((mge_i, mag_i)).or_insert(0) += 1;
            }
            if let (Some(mag_i), Some(mge_i)) = (ref_mag[r1_idx], ref_mge[r2_idx]) {
                *target.entry((mge_i, mag_i)).or_insert(0) += 1;
            }
        }
    }

    let mut all_keys: HashSet<(usize, usize)> = HashSet::new();
    for &k in r1_counts.keys() {
        all_keys.insert(k);
    }
    for &k in r2_counts.keys() {
        all_keys.insert(k);
    }

    let mut pair_bridges: HashMap<(usize, usize), usize> = HashMap::new();
    let mut total_by_mge: HashMap<usize, usize> = HashMap::new();
    for k in all_keys {
        let c1 = r1_counts.get(&k).copied().unwrap_or(0);
        let c2 = r2_counts.get(&k).copied().unwrap_or(0);
        let bridges = c1.max(c2);
        if bridges > 0 {
            pair_bridges.insert(k, bridges);
            *total_by_mge.entry(k.0).or_insert(0) += bridges;
        }
    }

    let mut out = HashMap::new();
    for ((mge_i, mag_i), bridges) in pair_bridges {
        let tot = total_by_mge.get(&mge_i).copied().unwrap_or(bridges).max(1);
        out.insert(
            (mge_i, mag_i),
            PairedEndEvidence {
                bridges,
                total_mge_bridges: tot,
                purity: bridges as f64 / tot as f64,
            },
        );
    }

    Ok((out, total_records))
}

/// Parses a GFA (or `.gfa.gz`) assembly graph and detects 1-hop direct and 2-hop
/// non-hub links from MGE contigs to host MAGs.
pub fn scan_gfa(
    gfa_path: &Path,
    mge_id_to_idx: &HashMap<String, usize>,
    contig_to_mag: &HashMap<String, usize>,
    max_hub_degree: usize,
) -> io::Result<(HashMap<(usize, usize), GraphLinkEvidence>, usize)> {
    let mut reader = open_maybe_gz(gfa_path)?;
    let mut line = String::new();

    // Intern segment names into integer IDs for compact adjacency lists.
    let mut seg_to_id: HashMap<String, u32> = HashMap::new();
    let mut id_to_name: Vec<String> = Vec::new();
    let mut adj: Vec<Vec<u32>> = Vec::new();
    let mut n_links = 0usize;

    let intern = |name: &str,
                      seg_to_id: &mut HashMap<String, u32>,
                      id_to_name: &mut Vec<String>,
                      adj: &mut Vec<Vec<u32>>|
     -> u32 {
        if let Some(&id) = seg_to_id.get(name) {
            id
        } else {
            let id = id_to_name.len() as u32;
            id_to_name.push(name.to_string());
            adj.push(Vec::new());
            seg_to_id.insert(name.to_string(), id);
            id
        }
    };

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        if !line.starts_with("L\t") {
            continue;
        }
        let mut cols = line.trim_end_matches(&['\n', '\r'][..]).split('\t');
        let _tag = cols.next();
        let Some(from_s) = cols.next() else {
            continue;
        };
        let _from_o = cols.next();
        let Some(to_s) = cols.next() else {
            continue;
        };
        if from_s == to_s {
            continue;
        }
        let u = intern(from_s, &mut seg_to_id, &mut id_to_name, &mut adj);
        let v = intern(to_s, &mut seg_to_id, &mut id_to_name, &mut adj);
        adj[u as usize].push(v);
        adj[v as usize].push(u);
        n_links += 1;
    }

    let n_nodes = id_to_name.len();
    let mut node_mag: Vec<Option<usize>> = Vec::with_capacity(n_nodes);
    for name in &id_to_name {
        node_mag.push(contig_to_mag.get(name).copied());
    }

    let mut raw_direct: HashMap<(usize, usize), usize> = HashMap::new();
    let mut raw_two_hop: HashMap<(usize, usize), usize> = HashMap::new();

    for (mge_name, &mge_idx) in mge_id_to_idx {
        let Some(&u) = seg_to_id.get(mge_name.as_str()) else {
            continue;
        };
        let neighbors = &adj[u as usize];
        let mut direct_set: HashSet<u32> = HashSet::new();
        for &v in neighbors {
            if v == u {
                continue;
            }
            direct_set.insert(v);
            if let Some(mag_idx) = node_mag[v as usize] {
                *raw_direct.entry((mge_idx, mag_idx)).or_insert(0) += 1;
            }
        }
        // Traverse 2-hop paths through low-degree intermediate segments.
        for &v in &direct_set {
            if adj[v as usize].len() > max_hub_degree {
                continue;
            }
            let mut seen_w = HashSet::new();
            for &w in &adj[v as usize] {
                if w == u || w == v || !seen_w.insert(w) {
                    continue;
                }
                if let Some(mag_idx) = node_mag[w as usize] {
                    *raw_two_hop.entry((mge_idx, mag_idx)).or_insert(0) += 1;
                }
            }
        }
    }

    let mut all_pairs: HashSet<(usize, usize)> = HashSet::new();
    for &k in raw_direct.keys() {
        all_pairs.insert(k);
    }
    for &k in raw_two_hop.keys() {
        all_pairs.insert(k);
    }

    // Compute per-MGE weighted total edges (direct weight 2, 2-hop weight 1) for purity.
    let mut mge_weight: HashMap<usize, f64> = HashMap::new();
    for &(mge_idx, mag_idx) in &all_pairs {
        let d = raw_direct.get(&(mge_idx, mag_idx)).copied().unwrap_or(0);
        let h2 = raw_two_hop.get(&(mge_idx, mag_idx)).copied().unwrap_or(0);
        *mge_weight.entry(mge_idx).or_insert(0.0) += (d as f64) * 2.0 + (h2 as f64);
    }

    let mut out = HashMap::new();
    for (mge_idx, mag_idx) in all_pairs {
        let d = raw_direct.get(&(mge_idx, mag_idx)).copied().unwrap_or(0);
        let h2 = raw_two_hop.get(&(mge_idx, mag_idx)).copied().unwrap_or(0);
        let w = (d as f64) * 2.0 + (h2 as f64);
        let tot = mge_weight.get(&mge_idx).copied().unwrap_or(w).max(1e-9);
        out.insert(
            (mge_idx, mag_idx),
            GraphLinkEvidence {
                hops: if d > 0 { 1 } else { 2 },
                direct_edges: d,
                two_hop_paths: h2,
                purity: w / tot,
            },
        );
    }

    Ok((out, n_links))
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<bool> {
    let mut off = 0usize;
    while off < buf.len() {
        let n = r.read(&mut buf[off..])?;
        if n == 0 {
            if off == 0 {
                return Ok(false);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unexpected EOF in BAM stream",
            ));
        }
        off += n;
    }
    Ok(true)
}

fn skip_bytes<R: Read>(r: &mut R, mut remaining: usize) -> io::Result<()> {
    let mut scratch = [0u8; 8192];
    while remaining > 0 {
        let chunk = remaining.min(scratch.len());
        r.read_exact(&mut scratch[..chunk])?;
        remaining -= chunk;
    }
    Ok(())
}
