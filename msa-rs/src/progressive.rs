//! Parallel progressive multiple sequence alignment along the guide tree using `std::thread::scope`.

use std::sync::{Condvar, Mutex};

use crate::dp::{align_subalignments_with_ws, BandConfig, DpWorkspace};
use crate::scoring::ScoringParams;
use crate::tree::GuideTree;

/// Intermediate aligned block stored at a completed tree node.
struct SubAlignment {
    seq_indices: Vec<usize>,
    cols: Vec<Vec<u8>>,
}

/// Runs progressive profile-to-profile alignment bottom-up along `tree`.
/// Returns aligned encoded sequences ordered by original input index `0..encoded_seqs.len()`.
pub fn progressive_align(
    encoded_seqs: &[Vec<u8>],
    tree: &GuideTree,
    scoring: &ScoringParams,
    threads: usize,
    band_cfg: BandConfig,
) -> Vec<Vec<u8>> {
    let n = encoded_seqs.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![encoded_seqs[0].clone()];
    }

    let total_nodes = tree.nodes.len();
    let mut slots: Vec<Option<SubAlignment>> = (0..total_nodes).map(|_| None).collect();
    for i in 0..n {
        slots[i] = Some(SubAlignment {
            seq_indices: vec![i],
            cols: vec![encoded_seqs[i].clone()],
        });
    }

    let root_align = if threads <= 1 || n < 4 {
        run_serial(tree, scoring, band_cfg, slots)
    } else {
        run_parallel(tree, scoring, threads, band_cfg, slots)
    };

    // Reorder aligned sequences back to input sequence indices `0..n`.
    let mut ordered: Vec<Vec<u8>> = vec![Vec::new(); n];
    for (seq_idx, aligned_row) in root_align
        .seq_indices
        .into_iter()
        .zip(root_align.cols.into_iter())
    {
        ordered[seq_idx] = aligned_row;
    }
    ordered
}

fn run_serial(
    tree: &GuideTree,
    scoring: &ScoringParams,
    band_cfg: BandConfig,
    mut slots: Vec<Option<SubAlignment>>,
) -> SubAlignment {
    let n = tree.n_seqs;
    let mut ws = DpWorkspace::new();
    // Tree nodes are appended in topological child-before-parent order.
    for node_id in n..tree.nodes.len() {
        let left_id = tree.nodes[node_id].left.expect("internal node missing left");
        let right_id = tree.nodes[node_id].right.expect("internal node missing right");
        let left_sub = slots[left_id].take().expect("left child alignment missing");
        let right_sub = slots[right_id].take().expect("right child alignment missing");

        let merged_cols = align_subalignments_with_ws(
            &left_sub.cols,
            &right_sub.cols,
            scoring,
            tree.nodes[node_id].merge_dist,
            band_cfg,
            &mut ws,
        );
        let mut merged_indices = left_sub.seq_indices;
        merged_indices.extend_from_slice(&right_sub.seq_indices);

        slots[node_id] = Some(SubAlignment {
            seq_indices: merged_indices,
            cols: merged_cols,
        });
    }
    slots[tree.root].take().expect("root alignment missing")
}

struct DagState {
    slots: Vec<Option<SubAlignment>>,
    deps_remaining: Vec<u8>,
    ready: Vec<usize>,
    done: bool,
}

fn run_parallel(
    tree: &GuideTree,
    scoring: &ScoringParams,
    threads: usize,
    band_cfg: BandConfig,
    slots: Vec<Option<SubAlignment>>,
) -> SubAlignment {
    let n = tree.n_seqs;
    let total = tree.nodes.len();
    let mut deps_remaining = vec![0u8; total];
    let mut ready = Vec::new();

    // Compute distance to root so workers prioritize critical-path nodes farthest from the root.
    let mut depth_to_root = vec![0usize; total];
    for node_id in (0..total).rev() {
        if let Some(p) = tree.nodes[node_id].parent {
            depth_to_root[node_id] = depth_to_root[p] + 1;
        }
    }

    for node_id in n..total {
        let l = tree.nodes[node_id].left.expect("internal node missing left");
        let r = tree.nodes[node_id].right.expect("internal node missing right");
        let mut deps = 0u8;
        if l >= n {
            deps += 1;
        }
        if r >= n {
            deps += 1;
        }
        deps_remaining[node_id] = deps;
        if deps == 0 {
            ready.push(node_id);
        }
    }

    let num_workers = threads.min((n / 2).max(1));
    let shared = (
        Mutex::new(DagState {
            slots,
            deps_remaining,
            ready,
            done: false,
        }),
        Condvar::new(),
    );

    let depth_ref = &depth_to_root;
    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_workers);
        for _ in 0..num_workers {
            let shared_ref = &shared;
            handles.push(s.spawn(move || {
                let (lock, cvar) = shared_ref;
                let mut ws = DpWorkspace::new();
                loop {
                    let task = {
                        let mut st = lock.lock().expect("dag mutex poisoned");
                        while st.ready.is_empty() && !st.done {
                            st = cvar.wait(st).expect("dag condvar wait failed");
                        }
                        if st.done {
                            break;
                        }
                        // Pop the ready node with greatest depth to root (critical path first).
                        let mut best_pos = 0usize;
                        let mut best_depth = depth_ref[st.ready[0]];
                        for (pos, &nid) in st.ready.iter().enumerate().skip(1) {
                            let d = depth_ref[nid];
                            if d > best_depth {
                                best_depth = d;
                                best_pos = pos;
                            }
                        }
                        let node_id = st.ready.swap_remove(best_pos);
                        let l = tree.nodes[node_id].left.unwrap();
                        let r = tree.nodes[node_id].right.unwrap();
                        let left_sub = st.slots[l].take().expect("left alignment missing");
                        let right_sub = st.slots[r].take().expect("right alignment missing");
                        (node_id, left_sub, right_sub)
                    };

                    let (node_id, left_sub, right_sub) = task;
                    let merged_cols = align_subalignments_with_ws(
                        &left_sub.cols,
                        &right_sub.cols,
                        scoring,
                        tree.nodes[node_id].merge_dist,
                        band_cfg,
                        &mut ws,
                    );
                    let mut merged_indices = left_sub.seq_indices;
                    merged_indices.extend_from_slice(&right_sub.seq_indices);

                    let mut st = lock.lock().expect("dag mutex poisoned");
                    st.slots[node_id] = Some(SubAlignment {
                        seq_indices: merged_indices,
                        cols: merged_cols,
                    });
                    if node_id == tree.root {
                        st.done = true;
                        cvar.notify_all();
                        break;
                    } else if let Some(parent_id) = tree.nodes[node_id].parent {
                        st.deps_remaining[parent_id] -= 1;
                        if st.deps_remaining[parent_id] == 0 {
                            st.ready.push(parent_id);
                            cvar.notify_one();
                        }
                    }
                }
            }));
        }
        for h in handles {
            h.join().expect("progressive worker panicked");
        }
    });

    let mut st = shared.0.into_inner().expect("dag mutex poisoned");
    st.slots[tree.root].take().expect("root alignment missing")
}
