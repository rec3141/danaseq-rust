//! Channel 2: tRNA and exact 25-31+ bp k-mer sharing (integrated prophage / recombination anchors)
//! with host-specificity weighting across MAGs.

use std::collections::{HashMap, HashSet};

use crate::crispr::is_low_complexity;
use crate::fasta::Contig;
use crate::inputs::GffTrnaRegion;

const K: usize = 25;
const K_MASK: u64 = (1u64 << (2 * K)) - 1;
const PREFIX_BITS: usize = 18;
const PREFIX_SHIFT: usize = 2 * K - PREFIX_BITS; // 32
const N_PREFIX: usize = 1 << PREFIX_BITS;

/// Aggregated exact k-mer / tRNA anchor evidence for one `(mge_idx, mag_idx)` pair.
#[derive(Clone, Debug, Default)]
pub struct KmerAnchorEvidence {
    pub max_anchor_bp: usize,
    pub best_n_mags_sharing: usize,
    pub is_trna_anchor: bool,
    pub n_specific_anchors: usize,
    pub anchor_score: f64,
}

#[derive(Clone, Copy)]
struct MgeKmerEntry {
    canon: u64,
    mge_idx: u32,
    pos_strand: u32, // (pos << 1) | is_rev
}

#[derive(Clone, Copy)]
struct RawAnchorHit {
    mge_idx: u32,
    mag_idx: u32,
    mge_start: u32,
    match_len: u32,
    is_trna: bool,
}

/// Finds exact `>= min_anchor_bp` (default 25 bp) shared anchors between MGE contigs and host MAG contigs,
/// tagging overlaps with GFF3-annotated host tRNAs and discounting anchors shared promiscuously across many MAGs.
pub fn find_kmer_anchors(
    mges: &[&Contig],
    host_contigs: &[&Contig],
    contig_to_mag: &HashMap<String, usize>,
    gff_trnas: &[GffTrnaRegion],
    min_anchor_bp: usize,
    max_shared_mags: usize,
    threads: usize,
) -> HashMap<(usize, usize), KmerAnchorEvidence> {
    if mges.is_empty() || host_contigs.is_empty() {
        return HashMap::new();
    }

    let total_mge_bp: usize = mges.iter().map(|c| c.len()).sum();
    let stride: usize = if total_mge_bp <= 10_000_000 {
        1
    } else if total_mge_bp <= 40_000_000 {
        4
    } else {
        7
    };

    // Index canonical 25-mers of all MGE contigs at `stride`.
    let est = (total_mge_bp / stride).min(12_000_000);
    let mut entries: Vec<MgeKmerEntry> = Vec::with_capacity(est);

    for (mge_idx, c) in mges.iter().enumerate() {
        let seq = &c.seq;
        if seq.len() < K {
            continue;
        }
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        for i in 0..seq.len() {
            let b = seq[i];
            if b >= 4 {
                valid = 0;
                fwd = 0;
                rc = 0;
                continue;
            }
            fwd = ((fwd << 2) | (b as u64)) & K_MASK;
            rc = (rc >> 2) | (((3 - b) as u64) << (2 * (K - 1)));
            valid += 1;
            if valid < K {
                continue;
            }
            let pos = i + 1 - K;
            if pos % stride != 0 {
                continue;
            }
            let (canon, is_rev) = if fwd <= rc { (fwd, 0u32) } else { (rc, 1u32) };
            entries.push(MgeKmerEntry {
                canon,
                mge_idx: mge_idx as u32,
                pos_strand: ((pos as u32) << 1) | is_rev,
            });
        }
    }

    if entries.is_empty() {
        return HashMap::new();
    }

    entries.sort_unstable_by_key(|e| e.canon);

    // Filter out hyper-repetitive MGE k-mers (> 24 occurrences) to bound bucket lookup work.
    let mut filtered: Vec<MgeKmerEntry> = Vec::with_capacity(entries.len());
    let mut idx = 0usize;
    while idx < entries.len() {
        let key = entries[idx].canon;
        let mut end = idx + 1;
        while end < entries.len() && entries[end].canon == key {
            end += 1;
        }
        if end - idx <= 24 {
            filtered.extend_from_slice(&entries[idx..end]);
        }
        idx = end;
    }
    drop(entries);

    // Build 18-bit prefix directory for fast narrow binary search.
    let mut prefix_off = vec![0u32; N_PREFIX + 1];
    for e in &filtered {
        let p = (e.canon >> PREFIX_SHIFT) as usize;
        prefix_off[p + 1] += 1;
    }
    for i in 0..N_PREFIX {
        prefix_off[i + 1] += prefix_off[i];
    }

    // Index GFF3 tRNA intervals by contig ID.
    let mut trna_by_contig: HashMap<&str, Vec<(usize, usize)>> = HashMap::new();
    for t in gff_trnas {
        trna_by_contig
            .entry(t.contig_id.as_str())
            .or_default()
            .push((t.start, t.end));
    }

    let n_threads = threads.max(1);
    let chunk_size = (host_contigs.len() + n_threads - 1) / n_threads;
    let mut thread_hits: Vec<Vec<RawAnchorHit>> = vec![Vec::new(); n_threads];

    std::thread::scope(|s| {
        for (chunk, slot) in host_contigs
            .chunks(chunk_size.max(1))
            .zip(thread_hits.iter_mut())
        {
            let filt_ref = &filtered;
            let pref_ref = &prefix_off;
            let trna_ref = &trna_by_contig;
            s.spawn(move || {
                let mut local_hits: Vec<RawAnchorHit> = Vec::new();
                for hc in chunk {
                    let Some(&mag_idx) = contig_to_mag.get(&hc.id) else {
                        continue;
                    };
                    let hseq = &hc.seq;
                    let hlen = hseq.len();
                    if hlen < K {
                        continue;
                    }
                    let trna_ivs = trna_ref.get(hc.id.as_str());

                    let mut fwd = 0u64;
                    let mut rc = 0u64;
                    let mut valid = 0usize;

                    // Track best match per (mge_idx, mge_region_bin) on this host contig to avoid redundant extensions.
                    let mut seen_diag: HashSet<(u32, i64, bool)> = HashSet::new();

                    for i in 0..hlen {
                        let b = hseq[i];
                        if b >= 4 {
                            valid = 0;
                            fwd = 0;
                            rc = 0;
                            continue;
                        }
                        fwd = ((fwd << 2) | (b as u64)) & K_MASK;
                        rc = (rc >> 2) | (((3 - b) as u64) << (2 * (K - 1)));
                        valid += 1;
                        if valid < K {
                            continue;
                        }
                        let hpos = i + 1 - K;
                        let (canon, h_is_rev) = if fwd <= rc { (fwd, false) } else { (rc, true) };

                        let p = (canon >> PREFIX_SHIFT) as usize;
                        let lo = pref_ref[p] as usize;
                        let hi = pref_ref[p + 1] as usize;
                        if lo == hi {
                            continue;
                        }
                        let slice = &filt_ref[lo..hi];
                        let Ok(found) = slice.binary_search_by_key(&canon, |e| e.canon) else {
                            continue;
                        };
                        // Walk to first entry with matching canonical k-mer.
                        let mut first = found;
                        while first > 0 && slice[first - 1].canon == canon {
                            first -= 1;
                        }
                        let mut cur = first;
                        while cur < slice.len() && slice[cur].canon == canon {
                            let ent = slice[cur];
                            cur += 1;
                            let mge_idx = ent.mge_idx as usize;
                            let mge = mges[mge_idx];
                            if mge.id == hc.id {
                                continue;
                            }
                            let mpos = (ent.pos_strand >> 1) as usize;
                            let m_is_rev = (ent.pos_strand & 1) != 0;
                            let same_strand = h_is_rev == m_is_rev;

                            let mseq = &mge.seq;
                            let mlen = mseq.len();

                            // Skip non-left-maximal hits in O(1) when stride == 1.
                            if stride == 1 {
                                if same_strand {
                                    if hpos > 0
                                        && mpos > 0
                                        && hseq[hpos - 1] < 4
                                        && hseq[hpos - 1] == mseq[mpos - 1]
                                    {
                                        continue;
                                    }
                                } else if hpos > 0
                                    && mpos + K < mlen
                                    && hseq[hpos - 1] < 4
                                    && mseq[mpos + K] < 4
                                    && hseq[hpos - 1] == 3 - mseq[mpos + K]
                                {
                                    continue;
                                }
                            } else {
                                let diag = if same_strand {
                                    hpos as i64 - mpos as i64
                                } else {
                                    hpos as i64 + mpos as i64
                                };
                                if !seen_diag.insert((ent.mge_idx, diag, same_strand)) {
                                    continue;
                                }
                            }

                            // Extend maximally left and right to get exact anchor span.
                            let (h_start, m_start, match_len) =
                                extend_exact_match(hseq, hpos, mseq, mpos, K, same_strand);
                            if match_len < min_anchor_bp {
                                continue;
                            }
                            if is_low_complexity(&hseq[h_start..h_start + match_len.min(64)]) {
                                continue;
                            }
                            let h_end = h_start + match_len;
                            let is_trna = trna_ivs.map_or(false, |ivs| {
                                ivs.iter().any(|&(ts, te)| h_start < te && ts < h_end)
                            });
                            local_hits.push(RawAnchorHit {
                                mge_idx: ent.mge_idx,
                                mag_idx: mag_idx as u32,
                                mge_start: m_start as u32,
                                match_len: match_len as u32,
                                is_trna,
                            });
                        }
                    }
                }
                *slot = local_hits;
            });
        }
    });

    // Measure host specificity: count how many distinct host MAGs share each 100-bp MGE anchor bin.
    let mut region_mags: HashMap<(u32, u32), HashSet<u32>> = HashMap::new();
    let mut best_region_hit: HashMap<(u32, u32, u32), (u32, bool)> = HashMap::new();
    for hits in &thread_hits {
        for h in hits {
            let rbin = h.mge_start / 100;
            region_mags
                .entry((h.mge_idx, rbin))
                .or_default()
                .insert(h.mag_idx);
            best_region_hit
                .entry((h.mge_idx, h.mag_idx, rbin))
                .and_modify(|e| {
                    if h.match_len > e.0 {
                        e.0 = h.match_len;
                    }
                    e.1 |= h.is_trna;
                })
                .or_insert((h.match_len, h.is_trna));
        }
    }

    // Aggregate specific anchors per (mge_idx, mag_idx).
    let mut out: HashMap<(usize, usize), KmerAnchorEvidence> = HashMap::new();
    for ((mge_idx, mag_idx, rbin), (mlen, is_trna)) in best_region_hit {
        let n_mags = region_mags
            .get(&(mge_idx, rbin))
            .map_or(1, |s| s.len().max(1));
        if n_mags > max_shared_mags {
            continue;
        }
        let len_usize = mlen as usize;
        let base_score = if is_trna {
            if len_usize >= 35 {
                0.86
            } else if len_usize >= 31 {
                0.82
            } else {
                0.76
            }
        } else if len_usize >= 100 {
            0.72
        } else if len_usize >= 60 {
            0.66
        } else if len_usize >= 45 {
            0.60
        } else if len_usize >= 35 {
            0.54
        } else if len_usize >= 31 {
            0.48
        } else if len_usize >= 28 {
            0.40
        } else {
            0.30
        };
        let spec_score = base_score / (n_mags as f64).sqrt();

        let ev = out
            .entry((mge_idx as usize, mag_idx as usize))
            .or_insert_with(|| KmerAnchorEvidence {
                max_anchor_bp: 0,
                best_n_mags_sharing: usize::MAX,
                is_trna_anchor: false,
                n_specific_anchors: 0,
                anchor_score: 0.0,
            });
        ev.n_specific_anchors += 1;
        if spec_score > ev.anchor_score
            || (spec_score == ev.anchor_score && len_usize > ev.max_anchor_bp)
        {
            ev.anchor_score = spec_score;
            ev.max_anchor_bp = len_usize;
            ev.best_n_mags_sharing = n_mags;
            ev.is_trna_anchor = is_trna;
        }
    }

    // Small bonus for multiple distinct host-specific anchors on the same MGE-MAG pair.
    for ev in out.values_mut() {
        if ev.n_specific_anchors >= 2 {
            let cap = if ev.is_trna_anchor { 0.90 } else { 0.78 };
            let bonus = (0.04 * ((ev.n_specific_anchors - 1) as f64).min(2.0)).min(0.08);
            ev.anchor_score = (ev.anchor_score + bonus).min(cap);
        }
    }

    out
}

fn extend_exact_match(
    hseq: &[u8],
    hpos: usize,
    mseq: &[u8],
    mpos: usize,
    k: usize,
    same_strand: bool,
) -> (usize, usize, usize) {
    let hlen = hseq.len();
    let mlen = mseq.len();
    let mut left = 0usize;
    let mut right = 0usize;

    if same_strand {
        while hpos > left && mpos > left {
            let hb = hseq[hpos - left - 1];
            let mb = mseq[mpos - left - 1];
            if hb >= 4 || hb != mb {
                break;
            }
            left += 1;
        }
        while hpos + k + right < hlen && mpos + k + right < mlen {
            let hb = hseq[hpos + k + right];
            let mb = mseq[mpos + k + right];
            if hb >= 4 || hb != mb {
                break;
            }
            right += 1;
        }
        (hpos - left, mpos - left, left + k + right)
    } else {
        // Reverse-complement alignment: hseq[hpos + t] == 3 - mseq[mpos + k - 1 - t].
        while hpos > left && mpos + k + left < mlen {
            let hb = hseq[hpos - left - 1];
            let mb = mseq[mpos + k + left];
            if hb >= 4 || mb >= 4 || hb != 3 - mb {
                break;
            }
            left += 1;
        }
        while hpos + k + right < hlen && mpos > right {
            let hb = hseq[hpos + k + right];
            let mb = mseq[mpos - right - 1];
            if hb >= 4 || mb >= 4 || hb != 3 - mb {
                break;
            }
            right += 1;
        }
        (hpos - left, mpos - right, left + k + right)
    }
}
