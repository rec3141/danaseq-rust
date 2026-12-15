//! Unitig sequence layout from non-overlapping read overhangs and lightweight pileup polishing.

use std::collections::{BTreeMap, HashMap};
use std::thread;

use crate::align::PileupBuffer;
use crate::graph::{vertex_is_rev, vertex_read, StringGraph, Unitig};
use crate::io::{oriented_seq, twobit_to_base, ReadRecord};

/// Polished sequence and coverage metadata for a single unitig.
#[derive(Clone, Debug)]
pub struct PolishedUnitig {
    pub seq: Vec<u8>,
    pub circular: bool,
    pub depth: f64,
    pub n_reads: usize,
    pub backbone_reads: usize,
}

/// Lays out and polishes all unitigs in parallel.
pub fn layout_and_polish_unitigs(
    unitigs: &[Unitig],
    reads: &[ReadRecord],
    graph: &StringGraph,
    threads: usize,
) -> Vec<PolishedUnitig> {
    let n = unitigs.len();
    if n == 0 {
        return Vec::new();
    }
    let n_threads = threads.max(1).min(n);
    let next_u = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<Option<PolishedUnitig>> = vec![None; n];

    // Collect into per-thread buckets, then place by index for deterministic ordering.
    let mut thread_out: Vec<Vec<(usize, PolishedUnitig)>> =
        (0..n_threads).map(|_| Vec::new()).collect();

    thread::scope(|s| {
        for slot in thread_out.iter_mut() {
            let next_u = &next_u;
            s.spawn(move || loop {
                let idx = next_u.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if idx >= n {
                    break;
                }
                let res = layout_and_polish_one(&unitigs[idx], reads, graph);
                slot.push((idx, res));
            });
        }
    });

    for bucket in thread_out {
        for (idx, val) in bucket {
            results[idx] = Some(val);
        }
    }

    results.into_iter().map(|x| x.unwrap()).collect()
}

/// Lays out a single unitig by concatenating non-overlapping read overhangs and polishes it
/// via lightweight base pileup across backbone + attached contained reads.
fn layout_and_polish_one(
    utg: &Unitig,
    reads: &[ReadRecord],
    graph: &StringGraph,
) -> PolishedUnitig {
    let m = utg.vertices.len();
    if m == 0 {
        return PolishedUnitig {
            seq: Vec::new(),
            circular: false,
            depth: 0.0,
            n_reads: 0,
            backbone_reads: 0,
        };
    }

    // Step 1: construct unpolished draft sequence and track each backbone read's start coordinate.
    let mut draft: Vec<u8> = Vec::with_capacity(utg.approx_len + 64);
    // `(read_id, rev, approx_start_in_draft)`
    let mut placed_reads: Vec<(u32, bool, isize)> = Vec::with_capacity(m * 2);

    if utg.circular {
        // For a circular cycle `v_0 -> v_1 -> ... -> v_{m-1} -> v_0`:
        // `edges[m-1]` is the wrap-around edge `v_{m-1} -> v_0` whose overhang `oh_{m-1}` is the
        // non-overlapping suffix of `v_0`. Concatenating `suffix(v_0, oh_{m-1}) + suffix(v_1, oh_0)
        // + ... + suffix(v_{m-1}, oh_{m-2})` yields one exact non-redundant revolution.
        let wrap_oh = utg.edges[m - 1].overhang as usize;
        let v0 = utg.vertices[0];
        let r0_id = vertex_read(v0);
        let r0_rev = vertex_is_rev(v0);
        let r0_seq = oriented_seq(&reads[r0_id as usize].seq, r0_rev);
        let take0 = wrap_oh.min(r0_seq.len());
        let start0 = r0_seq.len() - take0;
        draft.extend_from_slice(&r0_seq[start0..]);
        // `r0` ends at draft coordinate `take0`, so it starts at `take0 - r0_seq.len()`.
        placed_reads.push((r0_id, r0_rev, take0 as isize - r0_seq.len() as isize));

        for i in 1..m {
            let vi = utg.vertices[i];
            let ri_id = vertex_read(vi);
            let ri_rev = vertex_is_rev(vi);
            let ri_seq = oriented_seq(&reads[ri_id as usize].seq, ri_rev);
            let oh = utg.edges[i - 1].overhang as usize;
            let take = oh.min(ri_seq.len());
            let suffix_start = ri_seq.len() - take;
            draft.extend_from_slice(&ri_seq[suffix_start..]);
            let end_in_draft = draft.len() as isize;
            placed_reads.push((ri_id, ri_rev, end_in_draft - ri_seq.len() as isize));
        }
    } else {
        // Linear unitig: full `v_0` plus non-overlapping overhang suffix of each `v_i`.
        let v0 = utg.vertices[0];
        let r0_id = vertex_read(v0);
        let r0_rev = vertex_is_rev(v0);
        let r0_seq = oriented_seq(&reads[r0_id as usize].seq, r0_rev);
        draft.extend_from_slice(&r0_seq);
        placed_reads.push((r0_id, r0_rev, 0));

        for i in 1..m {
            let vi = utg.vertices[i];
            let ri_id = vertex_read(vi);
            let ri_rev = vertex_is_rev(vi);
            let ri_seq = oriented_seq(&reads[ri_id as usize].seq, ri_rev);
            let oh = utg.edges[i - 1].overhang as usize;
            let take = oh.min(ri_seq.len());
            let suffix_start = ri_seq.len() - take;
            draft.extend_from_slice(&ri_seq[suffix_start..]);
            let end_in_draft = draft.len() as isize;
            placed_reads.push((ri_id, ri_rev, end_in_draft - ri_seq.len() as isize));
        }
    }

    // Add contained reads attached to each backbone read, projecting coordinates into draft frame.
    let backbone_count = placed_reads.len();
    for idx in 0..backbone_count {
        let (b_rid, b_rev, b_start) = placed_reads[idx];
        let b_len = reads[b_rid as usize].seq.len() as isize;
        for att in &graph.attachments[b_rid as usize] {
            let c_len = reads[att.contained_id as usize].seq.len() as isize;
            let (c_rev, c_start) = if !b_rev {
                (att.rev, b_start + att.offset_in_container as isize)
            } else {
                // Container is reverse-complemented on the draft, so reflect contained read's offset.
                let off_in_rc = b_len - (att.offset_in_container as isize + c_len);
                (!att.rev, b_start + off_in_rc)
            };
            placed_reads.push((att.contained_id, c_rev, c_start));
        }
    }

    let total_reads = placed_reads.len();
    let draft_len = draft.len();
    if draft_len == 0 {
        return PolishedUnitig {
            seq: draft,
            circular: utg.circular,
            depth: 0.0,
            n_reads: total_reads,
            backbone_reads: m,
        };
    }

    // Step 2: pile up backbone + attached contained reads onto `draft`.
    let mut pileup = PileupBuffer::new(draft_len, utg.circular);
    for &(rid, rev, approx_start) in &placed_reads {
        let r_seq = oriented_seq(&reads[rid as usize].seq, rev);
        pileup.add_read(&draft, &r_seq, approx_start);
    }

    // Group insertion votes by draft coordinate.
    let mut ins_by_pos: HashMap<usize, Vec<Vec<u8>>> = HashMap::new();
    for (pos, ins_seq) in pileup.insertions {
        ins_by_pos.entry(pos as usize).or_default().push(ins_seq);
    }

    // Step 3: emit majority-vote consensus sequence and compute mean depth.
    let mut polished: Vec<u8> = Vec::with_capacity(draft_len + 64);
    let mut depth_sum: u64 = 0;

    for p in 0..draft_len {
        let c = pileup.counts[p];
        let total_d = c[0] + c[1] + c[2] + c[3] + c[4];
        depth_sum += (c[0] + c[1] + c[2] + c[3]) as u64;

        if total_d < 3 {
            // Very low coverage (e.g., extreme linear contig tip): retain draft base.
            polished.push(draft[p]);
        } else if c[4] * 2 > total_d {
            // Strict majority deletion: omit base.
        } else {
            let mut best_b = 0usize;
            let mut best_c = c[0];
            for b in 1..4usize {
                if c[b] > best_c {
                    best_c = c[b];
                    best_b = b;
                }
            }
            if best_c > 0 {
                polished.push(twobit_to_base(best_b as u8));
            } else {
                polished.push(draft[p]);
            }
        }

        // Emit consensus insertion if strict majority of reads covering `p` insert bases after `p`.
        if total_d >= 3 {
            if let Some(ins_list) = ins_by_pos.get(&p) {
                if ins_list.len() * 2 > total_d as usize {
                    let mut freq: BTreeMap<&[u8], usize> = BTreeMap::new();
                    for seq in ins_list {
                        *freq.entry(seq.as_slice()).or_insert(0) += 1;
                    }
                    if let Some((&best_ins, _)) = freq
                        .iter()
                        .max_by(|(s1, c1), (s2, c2)| c1.cmp(c2).then_with(|| s2.cmp(s1)))
                    {
                        polished.extend_from_slice(best_ins);
                    }
                }
            }
        }
    }

    let mean_depth = if draft_len > 0 {
        (depth_sum as f64) / (draft_len as f64)
    } else {
        0.0
    };

    // Fallback depth estimate from total placed read bases if pileup had zero aligned reads.
    let final_depth = if mean_depth > 0.0 {
        mean_depth
    } else {
        let read_bp: usize = placed_reads
            .iter()
            .map(|&(rid, _, _)| reads[rid as usize].seq.len())
            .sum();
        (read_bp as f64) / (draft_len.max(1) as f64)
    };

    PolishedUnitig {
        seq: polished,
        circular: utg.circular,
        depth: final_depth,
        n_reads: total_reads,
        backbone_reads: m,
    }
}
