//! Channel 1: De novo + GFF3 CRISPR spacer extraction and exact/<=2-mismatch
//! pigeonhole spacer-to-protospacer host linking.

use std::collections::{HashMap, HashSet};

use crate::fasta::{revcomp_2bit, Contig};
use crate::inputs::GffCrisprRegion;

/// Configuration for CRISPR array detection and spacer-to-protospacer matching.
#[derive(Clone, Copy, Debug)]
pub struct CrisprConfig {
    pub min_repeat_len: usize,
    pub max_repeat_len: usize,
    pub min_spacer_len: usize,
    pub max_spacer_len: usize,
    pub min_repeats: usize,
    pub max_mismatches: usize,
    /// Minimum spacer length required to accept a 2-mismatch protospacer match.
    pub min_len_for_2mm: usize,
}

impl Default for CrisprConfig {
    fn default() -> Self {
        Self {
            min_repeat_len: 23,
            max_repeat_len: 47,
            min_spacer_len: 24,
            max_spacer_len: 65,
            min_repeats: 3,
            max_mismatches: 2,
            min_len_for_2mm: 26,
        }
    }
}

/// A detected CRISPR repeat array in 0-based half-open coordinates `[start, end)`.
#[derive(Clone, Debug)]
pub struct CrisprArray {
    pub start: usize,
    pub end: usize,
    pub repeat_len: usize,
    pub repeat_starts: Vec<usize>,
    pub spacers: Vec<Vec<u8>>,
}

/// A host MAG CRISPR spacer ready for protospacer matching.
#[derive(Clone, Debug)]
pub struct HostSpacer {
    pub mag_idx: usize,
    pub contig_id: String,
    pub seq: Vec<u8>,
}

/// Aggregated CRISPR protospacer match evidence for one `(mge_idx, mag_idx)` pair.
#[derive(Clone, Debug, Default)]
pub struct CrisprLinkEvidence {
    pub n_spacers: usize,
    pub min_mm: usize,
    pub max_spacer_len: usize,
    pub best_identity: f64,
}

/// Returns true if a 2-bit DNA sequence has low sequence complexity (homopolymer or dinucleotide repeat).
pub fn is_low_complexity(seq: &[u8]) -> bool {
    if seq.len() < 12 {
        return true;
    }
    let mut counts = [0usize; 4];
    let mut max_run = 1usize;
    let mut cur_run = 1usize;
    for i in 0..seq.len() {
        let b = seq[i];
        if b >= 4 {
            return true;
        }
        counts[b as usize] += 1;
        if i > 0 && seq[i] == seq[i - 1] {
            cur_run += 1;
            if cur_run > max_run {
                max_run = cur_run;
            }
        } else {
            cur_run = 1;
        }
    }
    if max_run >= 8 {
        return true;
    }
    // Check Shannon entropy >= 1.2 bits.
    let n = seq.len() as f64;
    let mut ent = 0.0;
    for &c in &counts {
        if c > 0 {
            let p = c as f64 / n;
            ent -= p * p.log2();
        }
    }
    if ent < 1.2 {
        return true;
    }
    // Reject near-perfect 2-bp or 3-bp tandem repeats.
    let mut match2 = 0usize;
    let mut match3 = 0usize;
    for i in 2..seq.len() {
        if seq[i] == seq[i - 2] {
            match2 += 1;
        }
    }
    for i in 3..seq.len() {
        if seq[i] == seq[i - 3] {
            match3 += 1;
        }
    }
    if match2 * 10 >= (seq.len() - 2) * 8 || match3 * 10 >= (seq.len() - 3) * 8 {
        return true;
    }
    false
}

/// Detects all non-overlapping CRISPR arrays on a 2-bit encoded sequence.
pub fn detect_crispr_arrays(seq: &[u8], cfg: &CrisprConfig) -> Vec<CrisprArray> {
    let n = seq.len();
    let min_spacer_scan = 20usize;
    let min_period = cfg.min_repeat_len + min_spacer_scan;
    let max_period = cfg.max_repeat_len + cfg.max_spacer_len;
    if n < cfg.min_repeats * cfg.min_repeat_len + (cfg.min_repeats - 1) * min_spacer_scan {
        return Vec::new();
    }

    const K: usize = 8;
    const MASK: usize = (1 << (2 * K)) - 1;
    let mut last_pos = vec![u32::MAX; 1 << (2 * K)];
    let mut prev_pos = vec![u32::MAX; 1 << (2 * K)];

    let mut raw: Vec<CrisprArray> = Vec::new();
    let mut kmer = 0usize;
    let mut valid = 0usize;
    let mut skip_until = 0usize;

    for i in 0..n {
        let b = seq[i];
        if b >= 4 {
            valid = 0;
            kmer = 0;
            continue;
        }
        kmer = ((kmer << 2) | (b as usize)) & MASK;
        valid += 1;
        if valid < K {
            continue;
        }
        let pos = i + 1 - K;
        let p1 = last_pos[kmer];
        let p0 = prev_pos[kmer];
        prev_pos[kmer] = p1;
        last_pos[kmer] = pos as u32;

        if pos < skip_until || p1 == u32::MAX {
            continue;
        }

        let mut seed_pair = None;
        for cand_p in [p1, p0] {
            if cand_p == u32::MAX {
                continue;
            }
            let cp = cand_p as usize;
            let dist = pos - cp;
            if dist >= min_period && dist <= max_period {
                seed_pair = Some((cp, pos));
                break;
            }
        }

        let Some((s1, s2)) = seed_pair else {
            continue;
        };

        if let Some(arr) = extend_crispr_seed(seq, s1, s2, K, cfg) {
            skip_until = arr.end;
            raw.push(arr);
        }
    }

    raw.sort_by(|a, b| {
        b.repeat_starts
            .len()
            .cmp(&a.repeat_starts.len())
            .then_with(|| (b.end - b.start).cmp(&(a.end - a.start)))
    });

    let mut kept: Vec<CrisprArray> = Vec::new();
    for arr in raw {
        if kept.iter().any(|k| arr.start < k.end && k.start < arr.end) {
            continue;
        }
        kept.push(arr);
    }
    kept.sort_by_key(|a| a.start);
    kept
}

fn extend_crispr_seed(
    seq: &[u8],
    s1: usize,
    s2: usize,
    seed_k: usize,
    cfg: &CrisprConfig,
) -> Option<CrisprArray> {
    let n = seq.len();
    let mut left_ext = 0usize;
    let mut right_ext = 0usize;
    let mut mm = 0usize;

    // Extend left allowing at most 1 mismatch total in the initial repeat pair.
    while s1 > left_ext && left_ext + seed_k + right_ext < cfg.max_repeat_len {
        let b1 = seq[s1 - left_ext - 1];
        let b2 = seq[s2 - left_ext - 1];
        if b1 >= 4 || b2 >= 4 {
            break;
        }
        if b1 == b2 {
            left_ext += 1;
        } else if mm == 0
            && s1 > left_ext + 1
            && seq[s1 - left_ext - 2] == seq[s2 - left_ext - 2]
            && seq[s1 - left_ext - 2] < 4
        {
            mm += 1;
            left_ext += 1;
        } else {
            break;
        }
    }

    // Extend right allowing at most 1 mismatch total in the initial repeat pair.
    while s2 + seed_k + right_ext < n && left_ext + seed_k + right_ext < cfg.max_repeat_len {
        let b1 = seq[s1 + seed_k + right_ext];
        let b2 = seq[s2 + seed_k + right_ext];
        if b1 >= 4 || b2 >= 4 {
            break;
        }
        if b1 == b2 {
            right_ext += 1;
        } else if mm == 0
            && s2 + seed_k + right_ext + 1 < n
            && seq[s1 + seed_k + right_ext + 1] == seq[s2 + seed_k + right_ext + 1]
            && seq[s1 + seed_k + right_ext + 1] < 4
        {
            mm += 1;
            right_ext += 1;
        } else {
            break;
        }
    }

    let r1 = s1 - left_ext;
    let r2 = s2 - left_ext;
    let mut rep_len = left_ext + seed_k + right_ext;
    if rep_len < cfg.min_repeat_len || rep_len > cfg.max_repeat_len {
        return None;
    }
    let init_spacer = r2.checked_sub(r1 + rep_len)?;
    if init_spacer < 20 || init_spacer > cfg.max_spacer_len {
        return None;
    }

    let seed_rep = seq[r1..r1 + rep_len].to_vec();
    if is_low_complexity(&seed_rep) {
        return None;
    }

    let max_rep_mm = (rep_len / 12).clamp(1, 3);
    let mut starts = vec![r1, r2];

    // Extend forward to find additional repeat copies.
    let mut cur = r2;
    loop {
        let lo = cur + rep_len + 18;
        let hi = (cur + rep_len + cfg.max_spacer_len).min(n.saturating_sub(rep_len));
        if lo > hi {
            break;
        }
        let mut best: Option<(usize, usize)> = None;
        for pos in lo..=hi {
            if let Some(d) = hamming_within(&seq[pos..pos + rep_len], &seed_rep, max_rep_mm) {
                if best.map_or(true, |(_, bd)| d < bd) {
                    best = Some((pos, d));
                    if d == 0 {
                        break;
                    }
                }
            }
        }
        if let Some((np, _)) = best {
            starts.push(np);
            cur = np;
        } else {
            break;
        }
    }

    // Extend backward to find any earlier repeat copies.
    cur = r1;
    loop {
        let max_back = rep_len + cfg.max_spacer_len;
        let min_back = rep_len + 18;
        if cur < min_back {
            break;
        }
        let lo = cur.saturating_sub(max_back);
        let hi = cur - min_back;
        let mut best: Option<(usize, usize)> = None;
        for pos in (lo..=hi).rev() {
            if let Some(d) = hamming_within(&seq[pos..pos + rep_len], &seed_rep, max_rep_mm) {
                if best.map_or(true, |(_, bd)| d < bd) {
                    best = Some((pos, d));
                    if d == 0 {
                        break;
                    }
                }
            }
        }
        if let Some((np, _)) = best {
            starts.push(np);
            cur = np;
        } else {
            break;
        }
    }

    starts.sort_unstable();
    starts.dedup();
    if starts.len() < cfg.min_repeats {
        return None;
    }

    // Refine repeat boundaries using consensus across all copies.
    let mut shift_left = 0usize;
    while rep_len + shift_left < cfg.max_repeat_len && starts[0] > shift_left {
        if column_conserved(seq, &starts, -(shift_left as isize) - 1) {
            shift_left += 1;
        } else {
            break;
        }
    }
    if shift_left > 0 {
        for p in &mut starts {
            *p -= shift_left;
        }
        rep_len += shift_left;
    }
    while rep_len < cfg.max_repeat_len {
        let last_end = *starts.last().unwrap() + rep_len;
        if last_end >= n {
            break;
        }
        if column_conserved(seq, &starts, rep_len as isize) {
            rep_len += 1;
        } else {
            break;
        }
    }

    // Trim poorly conserved outer columns.
    while rep_len > cfg.min_repeat_len && !column_conserved(seq, &starts, 0) {
        for p in &mut starts {
            *p += 1;
        }
        rep_len -= 1;
    }
    while rep_len > cfg.min_repeat_len && !column_conserved(seq, &starts, (rep_len - 1) as isize) {
        rep_len -= 1;
    }

    if rep_len < cfg.min_repeat_len || rep_len > cfg.max_repeat_len {
        return None;
    }

    // Extract spacers and verify they are genuinely diverse (not tandem repeats).
    let mut spacers = Vec::with_capacity(starts.len() - 1);
    for w in starts.windows(2) {
        let sp_start = w[0] + rep_len;
        let sp_end = w[1];
        if sp_end <= sp_start {
            return None;
        }
        let sp_len = sp_end - sp_start;
        if sp_len < 18 || sp_len > cfg.max_spacer_len {
            return None;
        }
        spacers.push(seq[sp_start..sp_end].to_vec());
    }

    // Reject minisatellites where adjacent spacers are nearly identical.
    let mut identical_adj = 0usize;
    for w in spacers.windows(2) {
        let min_l = w[0].len().min(w[1].len());
        let eq = w[0]
            .iter()
            .zip(w[1].iter())
            .filter(|(a, b)| a == b)
            .count();
        if eq * 10 >= min_l * 7 {
            identical_adj += 1;
        }
    }
    if identical_adj * 2 >= spacers.len() {
        return None;
    }

    let start = starts[0];
    let end = *starts.last().unwrap() + rep_len;
    Some(CrisprArray {
        start,
        end,
        repeat_len: rep_len,
        repeat_starts: starts,
        spacers,
    })
}

fn column_conserved(seq: &[u8], starts: &[usize], offset: isize) -> bool {
    let mut counts = [0usize; 4];
    let mut total = 0usize;
    for &st in starts {
        let idx = st as isize + offset;
        if idx < 0 || (idx as usize) >= seq.len() {
            return false;
        }
        let b = seq[idx as usize];
        if b < 4 {
            counts[b as usize] += 1;
            total += 1;
        }
    }
    if total == 0 {
        return false;
    }
    let max_c = *counts.iter().max().unwrap();
    max_c * 4 >= total * 3
}

#[inline]
fn hamming_within(a: &[u8], b: &[u8], max_mm: usize) -> Option<usize> {
    if a.len() != b.len() {
        return None;
    }
    let mut mm = 0usize;
    for (&x, &y) in a.iter().zip(b.iter()) {
        if x >= 4 || y >= 4 || x != y {
            mm += 1;
            if mm > max_mm {
                return None;
            }
        }
    }
    Some(mm)
}

/// Extracts spacers from a GFF3-annotated CRISPR region using `rpt_unit_seq` when present,
/// falling back to the de novo repeat finder within the padded interval.
pub fn extract_spacers_from_gff_region(
    seq: &[u8],
    region: &GffCrisprRegion,
    cfg: &CrisprConfig,
) -> Vec<Vec<u8>> {
    let pad = 80usize;
    let slice_start = region.start.saturating_sub(pad);
    let slice_end = (region.end + pad).min(seq.len());
    if slice_end <= slice_start {
        return Vec::new();
    }
    let sub = &seq[slice_start..slice_end];

    if let Some(ref rpt) = region.repeat_unit {
        if rpt.len() >= 18 && rpt.len() <= 55 {
            let rpt_rc = revcomp_2bit(rpt);
            let fwd_hits = locate_repeat_copies(sub, rpt, cfg.max_spacer_len);
            let rc_hits = locate_repeat_copies(sub, &rpt_rc, cfg.max_spacer_len);
            let hits = if rc_hits.len() > fwd_hits.len() {
                rc_hits
            } else {
                fwd_hits
            };
            if hits.len() >= 2 {
                let mut spacers = Vec::new();
                for w in hits.windows(2) {
                    let s = w[0] + rpt.len();
                    let e = w[1];
                    if e > s {
                        let sp = &sub[s..e];
                        if sp.len() >= cfg.min_spacer_len
                            && sp.len() <= cfg.max_spacer_len
                            && !is_low_complexity(sp)
                        {
                            spacers.push(sp.to_vec());
                        }
                    }
                }
                if !spacers.is_empty() {
                    return spacers;
                }
            }
        }
    }

    // Fallback: de novo detection inside the GFF3 region.
    let arrays = detect_crispr_arrays(sub, cfg);
    let mut spacers = Vec::new();
    for arr in arrays {
        for sp in arr.spacers {
            if sp.len() >= cfg.min_spacer_len
                && sp.len() <= cfg.max_spacer_len
                && !is_low_complexity(&sp)
            {
                spacers.push(sp);
            }
        }
    }
    spacers
}

fn locate_repeat_copies(sub: &[u8], rpt: &[u8], max_spacer: usize) -> Vec<usize> {
    let rlen = rpt.len();
    if sub.len() < rlen {
        return Vec::new();
    }
    let max_mm = (rlen / 8).clamp(2, 4);
    let mut cands: Vec<(usize, usize)> = Vec::new();
    for pos in 0..=(sub.len() - rlen) {
        if let Some(d) = hamming_within(&sub[pos..pos + rlen], rpt, max_mm) {
            cands.push((pos, d));
        }
    }
    // Keep non-overlapping local minima separated by at least `rlen + 15`.
    let mut hits: Vec<usize> = Vec::new();
    let mut i = 0;
    while i < cands.len() {
        let mut best_p = cands[i].0;
        let mut best_d = cands[i].1;
        let mut j = i + 1;
        while j < cands.len() && cands[j].0 < best_p + rlen + 15 {
            if cands[j].1 < best_d {
                best_p = cands[j].0;
                best_d = cands[j].1;
            }
            j += 1;
        }
        if let Some(&prev) = hits.last() {
            if best_p >= prev + rlen + 15 && best_p <= prev + rlen + max_spacer + 15 {
                hits.push(best_p);
            } else if best_p > prev + rlen + max_spacer + 15 {
                hits.push(best_p);
            }
        } else {
            hits.push(best_p);
        }
        i = j;
    }
    hits
}

/// Extracts all host MAG spacers either from GFF3 CRISPR annotations (plus optional de novo scan)
/// or purely de novo across host MAG contigs.
pub fn collect_host_spacers(
    host_contigs: &[&Contig],
    contig_to_mag: &HashMap<String, usize>,
    gff_crisprs: &[GffCrisprRegion],
    cfg: &CrisprConfig,
    run_denovo: bool,
    threads: usize,
) -> (Vec<HostSpacer>, usize) {
    let mut by_contig: HashMap<&str, Vec<&GffCrisprRegion>> = HashMap::new();
    for r in gff_crisprs {
        by_contig.entry(r.contig_id.as_str()).or_default().push(r);
    }

    let n_threads = threads.max(1);
    let chunk_size = (host_contigs.len() + n_threads - 1) / n_threads.max(1);
    let mut parts: Vec<(Vec<HostSpacer>, usize)> = vec![(Vec::new(), 0); n_threads];

    if host_contigs.is_empty() {
        return (Vec::new(), 0);
    }

    std::thread::scope(|s| {
        for (chunk, slot) in host_contigs.chunks(chunk_size.max(1)).zip(parts.iter_mut()) {
            let by_c = &by_contig;
            s.spawn(move || {
                let mut local_spacers = Vec::new();
                let mut local_arrays = 0usize;
                for c in chunk {
                    let Some(&mag_idx) = contig_to_mag.get(&c.id) else {
                        continue;
                    };
                    let mut gff_covered: Vec<(usize, usize)> = Vec::new();
                    if let Some(regs) = by_c.get(c.id.as_str()) {
                        for r in regs {
                            local_arrays += 1;
                            gff_covered.push((r.start, r.end));
                            for sp in extract_spacers_from_gff_region(&c.seq, r, cfg) {
                                local_spacers.push(HostSpacer {
                                    mag_idx,
                                    contig_id: c.id.clone(),
                                    seq: sp,
                                });
                            }
                        }
                    }
                    if run_denovo {
                        let arrays = detect_crispr_arrays(&c.seq, cfg);
                        for arr in arrays {
                            if gff_covered
                                .iter()
                                .any(|&(gs, ge)| arr.start < ge && gs < arr.end)
                            {
                                continue;
                            }
                            local_arrays += 1;
                            for sp in arr.spacers {
                                if sp.len() >= cfg.min_spacer_len
                                    && sp.len() <= cfg.max_spacer_len
                                    && !is_low_complexity(&sp)
                                {
                                    local_spacers.push(HostSpacer {
                                        mag_idx,
                                        contig_id: c.id.clone(),
                                        seq: sp,
                                    });
                                }
                            }
                        }
                    }
                }
                *slot = (local_spacers, local_arrays);
            });
        }
    });

    // Deduplicate identical canonical spacers within the same MAG.
    let mut seen: HashSet<(usize, Vec<u8>)> = HashSet::new();
    let mut out = Vec::new();
    let mut total_arrays = 0usize;
    for (sp_vec, n_arr) in parts {
        total_arrays += n_arr;
        for sp in sp_vec {
            let rc = revcomp_2bit(&sp.seq);
            let canon = if sp.seq <= rc { sp.seq.clone() } else { rc };
            if seen.insert((sp.mag_idx, canon)) {
                out.push(sp);
            }
        }
    }

    (out, total_arrays)
}

#[derive(Clone)]
struct OrientedSpacer {
    spacer_id: u32,
    mag_idx: u32,
    contig_id: String,
    seq: Vec<u8>,
}

#[derive(Clone, Copy)]
struct SeedEntry {
    oriented_idx: u32,
    seed_offset: u16,
}

/// Matches all host MAG CRISPR spacers against all candidate MGE contigs allowing `<= cfg.max_mismatches`.
/// Returns a map from `(mge_idx, mag_idx)` to `CrisprLinkEvidence`.
pub fn match_spacers_to_mges(
    spacers: &[HostSpacer],
    mges: &[&Contig],
    cfg: &CrisprConfig,
    threads: usize,
) -> HashMap<(usize, usize), CrisprLinkEvidence> {
    if spacers.is_empty() || mges.is_empty() {
        return HashMap::new();
    }

    // Build oriented spacer list (forward + reverse complement) and 3-seed 8-mer CSR index.
    const K: usize = 8;
    const N_BUCKETS: usize = 1 << (2 * K);
    const MASK: usize = N_BUCKETS - 1;

    let mut oriented: Vec<OrientedSpacer> = Vec::with_capacity(spacers.len() * 2);
    for (sid, sp) in spacers.iter().enumerate() {
        if sp.seq.len() < 3 * K {
            continue;
        }
        let rc = revcomp_2bit(&sp.seq);
        oriented.push(OrientedSpacer {
            spacer_id: sid as u32,
            mag_idx: sp.mag_idx as u32,
            contig_id: sp.contig_id.clone(),
            seq: sp.seq.clone(),
        });
        if rc != sp.seq {
            oriented.push(OrientedSpacer {
                spacer_id: sid as u32,
                mag_idx: sp.mag_idx as u32,
                contig_id: sp.contig_id.clone(),
                seq: rc,
            });
        }
    }

    let mut counts = vec![0u32; N_BUCKETS];
    let mut temp_seeds: Vec<(u16, SeedEntry)> = Vec::with_capacity(oriented.len() * 3);

    for (oi, osp) in oriented.iter().enumerate() {
        let l = osp.seq.len();
        let step = l / 3;
        let offsets = [0usize, step, 2 * step];
        for &off in &offsets {
            if let Some(code) = pack_kmer_8(&osp.seq[off..off + K]) {
                counts[code as usize] += 1;
                temp_seeds.push((
                    code,
                    SeedEntry {
                        oriented_idx: oi as u32,
                        seed_offset: off as u16,
                    },
                ));
            }
        }
    }

    let mut csr_offsets = vec![0u32; N_BUCKETS + 1];
    for i in 0..N_BUCKETS {
        csr_offsets[i + 1] = csr_offsets[i] + counts[i];
    }
    let mut csr_entries = vec![
        SeedEntry {
            oriented_idx: 0,
            seed_offset: 0,
        };
        temp_seeds.len()
    ];
    let mut cursor = csr_offsets[..N_BUCKETS].to_vec();
    for (code, entry) in temp_seeds {
        let idx = cursor[code as usize] as usize;
        csr_entries[idx] = entry;
        cursor[code as usize] += 1;
    }

    let n_threads = threads.max(1);
    let chunk_size = (mges.len() + n_threads - 1) / n_threads;
    let mut partial: Vec<HashMap<(usize, usize), CrisprLinkEvidence>> =
        vec![HashMap::new(); n_threads];

    std::thread::scope(|s| {
        for (chunk_idx, (chunk, slot)) in mges
            .chunks(chunk_size.max(1))
            .zip(partial.iter_mut())
            .enumerate()
        {
            let base_mge_idx = chunk_idx * chunk_size.max(1);
            let oriented_ref = &oriented;
            let csr_off_ref = &csr_offsets;
            let csr_ent_ref = &csr_entries;
            s.spawn(move || {
                let mut local_map: HashMap<(usize, usize), CrisprLinkEvidence> = HashMap::new();
                for (local_i, mge) in chunk.iter().enumerate() {
                    let mge_idx = base_mge_idx + local_i;
                    let seq = &mge.seq;
                    let mlen = seq.len();
                    if mlen < 3 * K {
                        continue;
                    }
                    // Detect CRISPR arrays on the MGE itself so self-CRISPR arrays do not trigger false protospacer links.
                    let mge_arrays = detect_crispr_arrays(seq, cfg);
                    let mask_ivs: Vec<(usize, usize)> = mge_arrays
                        .iter()
                        .map(|a| (a.start.saturating_sub(20), (a.end + 20).min(mlen)))
                        .collect();

                    // Track best mismatch per (mag_idx, spacer_id) on this MGE.
                    let mut best_by_spacer: HashMap<(usize, u32), (usize, usize)> = HashMap::new();

                    let mut kmer = 0usize;
                    let mut valid = 0usize;
                    for i in 0..mlen {
                        let b = seq[i];
                        if b >= 4 {
                            valid = 0;
                            kmer = 0;
                            continue;
                        }
                        kmer = ((kmer << 2) | (b as usize)) & MASK;
                        valid += 1;
                        if valid < K {
                            continue;
                        }
                        let pos = i + 1 - K;
                        let start_idx = csr_off_ref[kmer] as usize;
                        let end_idx = csr_off_ref[kmer + 1] as usize;
                        if start_idx == end_idx {
                            continue;
                        }
                        for ent in &csr_ent_ref[start_idx..end_idx] {
                            let off = ent.seed_offset as usize;
                            if pos < off {
                                continue;
                            }
                            let m_start = pos - off;
                            let osp = &oriented_ref[ent.oriented_idx as usize];
                            let slen = osp.seq.len();
                            if m_start + slen > mlen {
                                continue;
                            }
                            if osp.contig_id == mge.id {
                                continue;
                            }
                            if !mask_ivs.is_empty()
                                && mask_ivs
                                    .iter()
                                    .any(|&(ms, me)| m_start < me && ms < m_start + slen)
                            {
                                continue;
                            }
                            let eff_max_mm = if slen < cfg.min_len_for_2mm {
                                cfg.max_mismatches.min(1)
                            } else {
                                cfg.max_mismatches
                            };
                            if let Some(mm) =
                                hamming_within(&seq[m_start..m_start + slen], &osp.seq, eff_max_mm)
                            {
                                let key = (osp.mag_idx as usize, osp.spacer_id);
                                best_by_spacer
                                    .entry(key)
                                    .and_modify(|e| {
                                        if mm < e.0 {
                                            *e = (mm, slen);
                                        }
                                    })
                                    .or_insert((mm, slen));
                            }
                        }
                    }

                    // Aggregate distinct spacers hitting this MGE per host MAG.
                    for ((mag_idx, _sid), (mm, slen)) in best_by_spacer {
                        let ident = 1.0 - (mm as f64 / slen as f64);
                        let ev = local_map.entry((mge_idx, mag_idx)).or_insert(CrisprLinkEvidence {
                            n_spacers: 0,
                            min_mm: usize::MAX,
                            max_spacer_len: 0,
                            best_identity: 0.0,
                        });
                        ev.n_spacers += 1;
                        if mm < ev.min_mm {
                            ev.min_mm = mm;
                        }
                        if slen > ev.max_spacer_len {
                            ev.max_spacer_len = slen;
                        }
                        if ident > ev.best_identity {
                            ev.best_identity = ident;
                        }
                    }
                }
                *slot = local_map;
            });
        }
    });

    let mut merged = HashMap::new();
    for map in partial {
        for (k, v) in map {
            merged.insert(k, v);
        }
    }
    merged
}

#[inline]
fn pack_kmer_8(slice: &[u8]) -> Option<u16> {
    let mut code = 0u16;
    for &b in slice {
        if b >= 4 {
            return None;
        }
        code = (code << 2) | (b as u16);
    }
    Some(code)
}
