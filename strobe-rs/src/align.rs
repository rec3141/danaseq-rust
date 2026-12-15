//! NAM (Non-overlapping Approximate Match) clustering, ungapped fast-path verification,
//! banded Gotoh affine-gap semi-global/soft-clipped DP, and 11-mer anchored mate rescue.

use crate::index::StrobeIndex;
use crate::seq::{revcomp_into, BASE_TO_2BIT};
use crate::strobe::{extract_open_syncmers, link_randstrobes, mix64, Randstrobe, Syncmer};

/// Alignment scoring parameters (Strobealign 0.17.0 short-read defaults: A=2, B=8, O=12, E=1, L=10).
#[derive(Clone, Copy, Debug)]
pub struct AlignConfig {
    pub match_score: i32,
    pub mismatch_pen: i32,
    pub gap_open: i32,
    pub gap_ext: i32,
    pub clip_pen: i32,
    pub min_score: i32,
    pub max_seed_occ: usize,
    pub soft_seed_occ: usize,
    pub max_nams: usize,
    pub band_half_width: i32,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_pen: 8,
            gap_open: 12,
            gap_ext: 1,
            clip_pen: 10,
            min_score: 30,
            max_seed_occ: 500,
            soft_seed_occ: 50,
            max_nams: 24,
            band_half_width: 16,
        }
    }
}

/// Single CIGAR operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CigarOp {
    M(u32),
    I(u32),
    D(u32),
    S(u32),
}

impl CigarOp {
    #[inline]
    pub fn len(self) -> u32 {
        match self {
            CigarOp::M(n) | CigarOp::I(n) | CigarOp::D(n) | CigarOp::S(n) => n,
        }
    }

    #[inline]
    pub fn code(self) -> u8 {
        match self {
            CigarOp::M(_) => b'M',
            CigarOp::I(_) => b'I',
            CigarOp::D(_) => b'D',
            CigarOp::S(_) => b'S',
        }
    }

    #[inline]
    pub fn ref_len(self) -> u32 {
        match self {
            CigarOp::M(n) | CigarOp::D(n) => n,
            CigarOp::I(_) | CigarOp::S(_) => 0,
        }
    }

    #[inline]
    pub fn query_len(self) -> u32 {
        match self {
            CigarOp::M(n) | CigarOp::I(n) | CigarOp::S(n) => n,
            CigarOp::D(_) => 0,
        }
    }
}

/// Verified read alignment on a reference contig.
#[derive(Clone, Debug)]
pub struct Alignment {
    pub ref_id: u32,
    /// 0-based leftmost reference start coordinate.
    pub pos: u32,
    /// 0-based exclusive reference end coordinate.
    pub ref_end: u32,
    pub is_rev: bool,
    pub score: i32,
    pub nm: u32,
    pub aligned_qlen: u32,
    pub cigar: Vec<CigarOp>,
}

/// Raw randstrobe (weight=2) or partial strobe-1 (weight=1) seed hit.
#[derive(Clone, Copy, Debug)]
pub struct SeedHit {
    pub ref_id: u32,
    pub strand: u8,
    pub weight: u8,
    pub q_start: u32,
    pub q_end: u32,
    pub r_start: u32,
    pub r_end: u32,
    pub diag: i32,
}

/// Non-overlapping Approximate Match (NAM) formed by merging collinear seed hits.
#[derive(Clone, Copy, Debug)]
pub struct Nam {
    pub ref_id: u32,
    pub strand: u8,
    pub q_start: u32,
    pub q_end: u32,
    pub r_start: u32,
    pub r_end: u32,
    pub diag_min: i32,
    pub diag_max: i32,
    pub n_hits: u32,
    pub score: u32,
}

impl Nam {
    #[inline]
    pub fn est_r0(&self) -> i64 {
        self.r_start as i64 - self.q_start as i64
    }

    #[inline]
    pub fn diag_spread(&self) -> i32 {
        self.diag_max - self.diag_min
    }
}

/// Reusable per-thread working buffers to avoid per-read heap allocations.
pub struct AlignScratch {
    pub rc_seq: Vec<u8>,
    pub sync_buf: Vec<Syncmer>,
    pub sync_rc_buf: Vec<Syncmer>,
    pub strobes_fwd: Vec<Randstrobe>,
    pub strobes_rc: Vec<Randstrobe>,
    pub hits: Vec<SeedHit>,
    pub nams: Vec<Nam>,
    h_prev: Vec<i32>,
    h_curr: Vec<i32>,
    e_prev: Vec<i32>,
    e_curr: Vec<i32>,
    tb: Vec<u8>,
    rescue_diags: Vec<i32>,
}

impl AlignScratch {
    pub fn new() -> Self {
        Self {
            rc_seq: Vec::with_capacity(512),
            sync_buf: Vec::with_capacity(128),
            sync_rc_buf: Vec::with_capacity(128),
            strobes_fwd: Vec::with_capacity(128),
            strobes_rc: Vec::with_capacity(128),
            hits: Vec::with_capacity(256),
            nams: Vec::with_capacity(32),
            h_prev: Vec::with_capacity(128),
            h_curr: Vec::with_capacity(128),
            e_prev: Vec::with_capacity(128),
            e_curr: Vec::with_capacity(128),
            tb: Vec::with_capacity(512 * 64),
            rescue_diags: Vec::with_capacity(64),
        }
    }
}

impl Default for AlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

/// Extracts randstrobes on both strands of `seq`, queries `index`, and clusters collinear NAMs.
/// `tie_seed` breaks equal-score NAM ties deterministically per read to avoid piling multi-mappers
/// onto low-index contigs.
pub fn find_nams(
    seq: &[u8],
    tie_seed: u64,
    index: &StrobeIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
    out_nams: &mut Vec<Nam>,
) {
    out_nams.clear();
    let k = index.params.k as u32;
    if seq.len() < index.params.k {
        return;
    }

    revcomp_into(seq, &mut scratch.rc_seq);
    extract_open_syncmers(seq, &index.params, &mut scratch.sync_buf);
    link_randstrobes(&scratch.sync_buf, &index.params, &mut scratch.strobes_fwd);
    extract_open_syncmers(&scratch.rc_seq, &index.params, &mut scratch.sync_rc_buf);
    link_randstrobes(&scratch.sync_rc_buf, &index.params, &mut scratch.strobes_rc);

    scratch.hits.clear();
    let hard_cap = cfg.max_seed_occ.max(index.filter_cutoff as usize);
    let soft_cap = cfg.soft_seed_occ.min(hard_cap);
    let partial_cap = soft_cap.min(35);

    // First pass: collect full randstrobe hits and partial strobe-1 fallback hits.
    let mut skipped_medium = false;
    collect_strand_hits(
        &scratch.strobes_fwd,
        &scratch.sync_buf,
        0,
        k,
        index,
        soft_cap,
        partial_cap,
        hard_cap,
        &mut scratch.hits,
        &mut skipped_medium,
    );
    collect_strand_hits(
        &scratch.strobes_rc,
        &scratch.sync_rc_buf,
        1,
        k,
        index,
        soft_cap,
        partial_cap,
        hard_cap,
        &mut scratch.hits,
        &mut skipped_medium,
    );

    // If low-multiplicity seeds yielded few hits, expand medium-multiplicity seeds up to hard_cap.
    if skipped_medium && scratch.hits.len() < 4 {
        collect_medium_hits(
            &scratch.strobes_fwd,
            &scratch.sync_buf,
            0,
            k,
            index,
            soft_cap,
            partial_cap,
            hard_cap,
            &mut scratch.hits,
        );
        collect_medium_hits(
            &scratch.strobes_rc,
            &scratch.sync_rc_buf,
            1,
            k,
            index,
            soft_cap,
            partial_cap,
            hard_cap,
            &mut scratch.hits,
        );
    }

    if scratch.hits.is_empty() {
        return;
    }

    cluster_hits_to_nams(&mut scratch.hits, seq.len() as u32, cfg.max_nams, tie_seed, out_nams);
}

#[allow(clippy::too_many_arguments)]
fn collect_strand_hits(
    strobes: &[Randstrobe],
    syncmers: &[Syncmer],
    strand: u8,
    k: u32,
    index: &StrobeIndex,
    soft_cap: usize,
    partial_cap: usize,
    hard_cap: usize,
    hits: &mut Vec<SeedHit>,
    skipped_medium: &mut bool,
) {
    for st in strobes {
        let (full, main) = index.query_full_and_main(st.hash);
        if !full.is_empty() {
            let n = full.len();
            if n > hard_cap {
                continue;
            }
            if n > soft_cap {
                *skipped_medium = true;
                continue;
            }
            let q_s = st.pos1;
            let q_e = st.pos2 + k;
            for e in full {
                let r_s = e.pos1();
                let r_e = e.pos2() + k;
                hits.push(SeedHit {
                    ref_id: e.ref_id(),
                    strand: strand ^ e.strand(),
                    weight: 2,
                    q_start: q_s,
                    q_end: q_e,
                    r_start: r_s,
                    r_end: r_e,
                    diag: r_s as i32 - q_s as i32,
                });
            }
        } else if !main.is_empty() {
            let n = main.len();
            if n > hard_cap {
                continue;
            }
            if n > partial_cap {
                *skipped_medium = true;
                continue;
            }
            let q_s = st.pos1;
            let q_e = q_s + k;
            for e in main {
                let r_s = e.pos1();
                hits.push(SeedHit {
                    ref_id: e.ref_id(),
                    strand: strand ^ e.strand(),
                    weight: 1,
                    q_start: q_s,
                    q_end: q_e,
                    r_start: r_s,
                    r_end: r_s + k,
                    diag: r_s as i32 - q_s as i32,
                });
            }
        }
    }

    // Only query trailing syncmers (which lacked a strobe-2 partner) when randstrobe hits are sparse.
    if hits.len() < 4 {
        let tail_start = syncmers.len().saturating_sub(index.params.w_min);
        for sync in &syncmers[tail_start..] {
            let main = index.query_main(sync.hash);
            let n = main.len();
            if n == 0 || n > hard_cap {
                continue;
            }
            if n > partial_cap {
                *skipped_medium = true;
                continue;
            }
            let q_s = sync.pos;
            let q_e = q_s + k;
            for e in main {
                let r_s = e.pos1();
                hits.push(SeedHit {
                    ref_id: e.ref_id(),
                    strand: strand ^ e.strand(),
                    weight: 1,
                    q_start: q_s,
                    q_end: q_e,
                    r_start: r_s,
                    r_end: r_s + k,
                    diag: r_s as i32 - q_s as i32,
                });
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn collect_medium_hits(
    strobes: &[Randstrobe],
    syncmers: &[Syncmer],
    strand: u8,
    k: u32,
    index: &StrobeIndex,
    soft_cap: usize,
    partial_cap: usize,
    hard_cap: usize,
    hits: &mut Vec<SeedHit>,
) {
    for st in strobes {
        let (full, main) = index.query_full_and_main(st.hash);
        if !full.is_empty() {
            let n = full.len();
            if n <= soft_cap || n > hard_cap {
                continue;
            }
            let q_s = st.pos1;
            let q_e = st.pos2 + k;
            for e in full {
                let r_s = e.pos1();
                let r_e = e.pos2() + k;
                hits.push(SeedHit {
                    ref_id: e.ref_id(),
                    strand: strand ^ e.strand(),
                    weight: 2,
                    q_start: q_s,
                    q_end: q_e,
                    r_start: r_s,
                    r_end: r_e,
                    diag: r_s as i32 - q_s as i32,
                });
            }
        } else if !main.is_empty() {
            let n = main.len();
            if n <= partial_cap || n > hard_cap {
                continue;
            }
            let q_s = st.pos1;
            let q_e = q_s + k;
            for e in main {
                let r_s = e.pos1();
                hits.push(SeedHit {
                    ref_id: e.ref_id(),
                    strand: strand ^ e.strand(),
                    weight: 1,
                    q_start: q_s,
                    q_end: q_e,
                    r_start: r_s,
                    r_end: r_s + k,
                    diag: r_s as i32 - q_s as i32,
                });
            }
        }
    }

    let tail_start = syncmers.len().saturating_sub(index.params.w_min);
    for sync in &syncmers[tail_start..] {
        let main = index.query_main(sync.hash);
        let n = main.len();
        if n <= partial_cap || n > hard_cap {
            continue;
        }
        let q_s = sync.pos;
        let q_e = q_s + k;
        for e in main {
            let r_s = e.pos1();
            hits.push(SeedHit {
                ref_id: e.ref_id(),
                strand: strand ^ e.strand(),
                weight: 1,
                q_start: q_s,
                q_end: q_e,
                r_start: r_s,
                r_end: r_s + k,
                diag: r_s as i32 - q_s as i32,
            });
        }
    }
}

/// Clusters sorted seed hits into collinear NAMs and retains top `max_nams` candidates.
pub fn cluster_hits_to_nams(
    hits: &mut [SeedHit],
    read_len: u32,
    max_nams: usize,
    tie_seed: u64,
    out_nams: &mut Vec<Nam>,
) {
    out_nams.clear();
    if hits.is_empty() {
        return;
    }

    hits.sort_unstable_by_key(|h| (h.ref_id, h.strand, h.r_start, h.q_start));

    const MAX_DIAG_DIFF: i32 = 30;
    let max_span = read_len + 48;

    let mut group_start = 0usize;
    for h in hits.iter() {
        // Close previous (ref_id, strand) group when contig or strand changes.
        if group_start < out_nams.len() {
            let prev = &out_nams[group_start];
            if prev.ref_id != h.ref_id || prev.strand != h.strand {
                group_start = out_nams.len();
            }
        }

        let mut best_nam_idx: Option<usize> = None;
        let mut best_diag_err = i32::MAX;
        for idx in group_start..out_nams.len() {
            let nam = &out_nams[idx];
            if h.r_end.saturating_sub(nam.r_start) > max_span {
                continue;
            }
            let d_err = if h.diag < nam.diag_min {
                nam.diag_min - h.diag
            } else if h.diag > nam.diag_max {
                h.diag - nam.diag_max
            } else {
                0
            };
            if d_err <= MAX_DIAG_DIFF && (nam.diag_max.max(h.diag) - nam.diag_min.min(h.diag)) <= MAX_DIAG_DIFF {
                if d_err < best_diag_err {
                    best_diag_err = d_err;
                    best_nam_idx = Some(idx);
                }
            }
        }

        if let Some(idx) = best_nam_idx {
            let nam = &mut out_nams[idx];
            nam.q_start = nam.q_start.min(h.q_start);
            nam.q_end = nam.q_end.max(h.q_end);
            nam.r_start = nam.r_start.min(h.r_start);
            nam.r_end = nam.r_end.max(h.r_end);
            nam.diag_min = nam.diag_min.min(h.diag);
            nam.diag_max = nam.diag_max.max(h.diag);
            nam.n_hits += h.weight as u32;
        } else {
            out_nams.push(Nam {
                ref_id: h.ref_id,
                strand: h.strand,
                q_start: h.q_start,
                q_end: h.q_end,
                r_start: h.r_start,
                r_end: h.r_end,
                diag_min: h.diag,
                diag_max: h.diag,
                n_hits: h.weight as u32,
                score: 0,
            });
        }
    }

    for nam in out_nams.iter_mut() {
        let q_span = nam.q_end.saturating_sub(nam.q_start);
        nam.score = nam.n_hits * 4 + q_span / 4;
    }

    out_nams.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| b.n_hits.cmp(&a.n_hits))
            .then_with(|| (b.q_end - b.q_start).cmp(&(a.q_end - a.q_start)))
            .then_with(|| {
                let ha = mix64(tie_seed ^ ((a.ref_id as u64) << 32) ^ (a.r_start as u64));
                let hb = mix64(tie_seed ^ ((b.ref_id as u64) << 32) ^ (b.r_start as u64));
                ha.cmp(&hb)
            })
    });
    if out_nams.len() > max_nams {
        out_nams.truncate(max_nams);
    }
}

/// Aligns an oriented query sequence against `ref_id` around estimated start `est_r0`.
/// Uses an O(L) ungapped fast path when provably optimal and falls back to banded Gotoh DP.
pub fn align_candidate(
    query: &[u8],
    is_rev: bool,
    ref_id: u32,
    ref_seq: &[u8],
    est_r0: i64,
    diag_spread: i32,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<Alignment> {
    let qlen = query.len();
    if qlen == 0 || ref_seq.is_empty() {
        return None;
    }

    // Fast path: ungapped Hamming verification when the read fits completely inside the contig.
    if est_r0 >= 0 && (est_r0 as usize + qlen) <= ref_seq.len() {
        let r0 = est_r0 as usize;
        let rsub = &ref_seq[r0..r0 + qlen];
        let mut mm = 0u32;
        let mut n_pen = 0u32;
        let mut edge_mm = 0u32;
        let edge_cut = 8.min(qlen);
        let right_edge = qlen.saturating_sub(8);

        for i in 0..qlen {
            let qb = query[i];
            let rb = rsub[i];
            if qb != rb || qb == b'N' {
                if qb == b'N' || rb == b'N' {
                    n_pen += 1;
                } else {
                    mm += 1;
                }
                if i < edge_cut || i >= right_edge {
                    edge_mm += 1;
                }
            }
        }

        let total_diff = mm + n_pen;
        // Ungapped is optimal for <= 1 mismatch anywhere, or <= 5 mismatches with
        // zero diagonal spread across NAM hits and clean 8-bp ends (no end soft-clipping).
        let fast_accept = total_diff <= 1 || (total_diff <= 5 && diag_spread == 0 && edge_mm == 0);
        if fast_accept {
            let matches = (qlen as u32 - total_diff) as i32;
            let score = matches * cfg.match_score - (mm as i32) * cfg.mismatch_pen - (n_pen as i32);
            if score >= cfg.min_score {
                // SAM NM counts every base where query != ref (including N vs non-N).
                let mut nm = 0u32;
                for i in 0..qlen {
                    if query[i] != rsub[i] {
                        nm += 1;
                    }
                }
                return Some(Alignment {
                    ref_id,
                    pos: r0 as u32,
                    ref_end: (r0 + qlen) as u32,
                    is_rev,
                    score,
                    nm,
                    aligned_qlen: qlen as u32,
                    cigar: vec![CigarOp::M(qlen as u32)],
                });
            }
        }
    }

    let band = cfg.band_half_width.max(diag_spread + 8).min(48);
    banded_gotoh_align(query, is_rev, ref_id, ref_seq, est_r0, band, cfg, scratch)
}

/// Banded Gotoh affine-gap semi-global aligner with exact end soft-clipping (`clip_pen`).
pub fn banded_gotoh_align(
    query: &[u8],
    is_rev: bool,
    ref_id: u32,
    ref_seq: &[u8],
    est_r0: i64,
    band: i32,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<Alignment> {
    const NEG_INF: i32 = -1_000_000_000;

    let m = query.len();
    if m == 0 || ref_seq.is_empty() {
        return None;
    }

    let pad = (band as i64) + 16;
    let r_lo = (est_r0 - pad).max(0) as usize;
    let r_hi = (est_r0 + m as i64 + pad).min(ref_seq.len() as i64).max(r_lo as i64) as usize;
    if r_lo >= r_hi {
        return None;
    }
    let rslice = &ref_seq[r_lo..r_hi];
    let n = rslice.len();
    let center_j0 = (est_r0 - r_lo as i64) as i32;

    let bw = (2 * band + 1) as usize;
    scratch.h_prev.clear();
    scratch.h_prev.resize(bw, NEG_INF);
    scratch.h_curr.clear();
    scratch.h_curr.resize(bw, NEG_INF);
    scratch.e_prev.clear();
    scratch.e_prev.resize(bw, NEG_INF);
    scratch.e_curr.clear();
    scratch.e_curr.resize(bw, NEG_INF);

    let tb_size = (m + 1) * bw;
    scratch.tb.clear();
    scratch.tb.resize(tb_size, 0);

    // Row 0: free reference start within valid slice bounds.
    for col in 0..bw {
        let j = center_j0 + col as i32 - band;
        if j >= 0 && j <= n as i32 {
            scratch.h_prev[col] = 0;
        }
    }

    let a_score = cfg.match_score;
    let b_pen = cfg.mismatch_pen;
    let go_ge = cfg.gap_open + cfg.gap_ext;
    let ge = cfg.gap_ext;
    let clip_pen = cfg.clip_pen;

    let mut best_score = NEG_INF;
    let mut best_i = 0usize;
    let mut best_col = 0usize;
    let mut best_j = 0i32;

    for i in 1..=m {
        let qb = query[i - 1];
        let row_off = i * bw;
        let mut f_left = NEG_INF;

        for col in 0..bw {
            let j = center_j0 + i as i32 + col as i32 - band;
            if j < 0 || j > n as i32 {
                scratch.h_curr[col] = NEG_INF;
                scratch.e_curr[col] = NEG_INF;
                f_left = NEG_INF;
                continue;
            }

            // E(i, j): insertion in query from (i - 1, j) => col + 1 in previous row.
            let (e_val, tb_e) = if col + 1 < bw {
                let open_e = scratch.h_prev[col + 1] - go_ge;
                let ext_e = scratch.e_prev[col + 1] - ge;
                if ext_e >= open_e {
                    (ext_e, 1u8)
                } else {
                    (open_e, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };
            scratch.e_curr[col] = e_val;

            // F(i, j): deletion in query from (i, j - 1) => col - 1 in current row.
            let (f_val, tb_f) = if col > 0 && j > 0 {
                let open_f = scratch.h_curr[col - 1] - go_ge;
                let ext_f = f_left - ge;
                if ext_f >= open_f {
                    (ext_f, 1u8)
                } else {
                    (open_f, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };
            f_left = f_val;

            // M(i, j): diagonal match/mismatch from (i - 1, j - 1) => same col in previous row.
            let m_val = if j > 0 && scratch.h_prev[col] > NEG_INF / 2 {
                let rb = rslice[(j - 1) as usize];
                let sub = if qb == rb && qb != b'N' {
                    a_score
                } else if qb == b'N' || rb == b'N' {
                    -1
                } else {
                    -b_pen
                };
                scratch.h_prev[col] + sub
            } else {
                NEG_INF
            };

            // Left soft-clip restart: pay -clip_pen to skip query[0..i].
            let restart_val = -clip_pen;

            let mut h_val = m_val;
            let mut h_src = 0u8;
            if e_val > h_val {
                h_val = e_val;
                h_src = 1;
            }
            if f_val > h_val {
                h_val = f_val;
                h_src = 2;
            }
            if restart_val > h_val {
                h_val = restart_val;
                h_src = 3;
            }

            scratch.h_curr[col] = h_val;
            scratch.tb[row_off + col] = h_src | (tb_e << 2) | (tb_f << 3);

            let cand_score = if i == m { h_val } else { h_val - clip_pen };
            if cand_score > best_score {
                best_score = cand_score;
                best_i = i;
                best_col = col;
                best_j = j;
            }
        }

        std::mem::swap(&mut scratch.h_prev, &mut scratch.h_curr);
        std::mem::swap(&mut scratch.e_prev, &mut scratch.e_curr);
    }

    if best_score < cfg.min_score || best_i == 0 {
        return None;
    }

    // Traceback from (best_i, best_col, best_j).
    let mut rev_ops: Vec<CigarOp> = Vec::with_capacity(16);
    if best_i < m {
        rev_ops.push(CigarOp::S((m - best_i) as u32));
    }

    let mut i = best_i;
    let mut col = best_col;
    let mut j = best_j;
    let mut state = 0u8; // 0 = H, 1 = E (I), 2 = F (D)

    while i > 0 {
        let code = scratch.tb[i * bw + col];
        if state == 0 {
            match code & 3 {
                0 => {
                    push_cigar_merged(&mut rev_ops, CigarOp::M(1));
                    i -= 1;
                    j -= 1;
                }
                1 => {
                    state = 1;
                }
                2 => {
                    state = 2;
                }
                _ => {
                    // Left soft-clip restart.
                    break;
                }
            }
        } else if state == 1 {
            push_cigar_merged(&mut rev_ops, CigarOp::I(1));
            if ((code >> 2) & 1) == 0 {
                state = 0;
            }
            i -= 1;
            col += 1;
        } else {
            push_cigar_merged(&mut rev_ops, CigarOp::D(1));
            if ((code >> 3) & 1) == 0 {
                state = 0;
            }
            col -= 1;
            j -= 1;
        }
    }

    if i > 0 {
        push_cigar_merged(&mut rev_ops, CigarOp::S(i as u32));
    }

    rev_ops.reverse();

    let ref_start = (r_lo as i32 + j) as usize;
    let mut ref_pos = ref_start;
    let mut q_pos = 0usize;
    let mut nm = 0u32;
    let mut aligned_qlen = 0u32;

    for &op in &rev_ops {
        match op {
            CigarOp::M(len) => {
                let l = len as usize;
                for off in 0..l {
                    if query[q_pos + off] != ref_seq[ref_pos + off] {
                        nm += 1;
                    }
                }
                q_pos += l;
                ref_pos += l;
                aligned_qlen += len;
            }
            CigarOp::I(len) => {
                q_pos += len as usize;
                nm += len;
                aligned_qlen += len;
            }
            CigarOp::D(len) => {
                ref_pos += len as usize;
                nm += len;
            }
            CigarOp::S(len) => {
                q_pos += len as usize;
            }
        }
    }

    // Require at least 30% of the read (or >= 25 bp) to align non-clipped.
    let min_aligned = ((m as u32 * 3) / 10).max(25).min(m as u32);
    if aligned_qlen < min_aligned {
        return None;
    }

    Some(Alignment {
        ref_id,
        pos: ref_start as u32,
        ref_end: ref_pos as u32,
        is_rev,
        score: best_score,
        nm,
        aligned_qlen,
        cigar: rev_ops,
    })
}

#[inline]
fn push_cigar_merged(ops: &mut Vec<CigarOp>, op: CigarOp) {
    if let Some(last) = ops.last_mut() {
        match (*last, op) {
            (CigarOp::M(a), CigarOp::M(b)) => {
                *last = CigarOp::M(a + b);
                return;
            }
            (CigarOp::I(a), CigarOp::I(b)) => {
                *last = CigarOp::I(a + b);
                return;
            }
            (CigarOp::D(a), CigarOp::D(b)) => {
                *last = CigarOp::D(a + b);
                return;
            }
            (CigarOp::S(a), CigarOp::S(b)) => {
                *last = CigarOp::S(a + b);
                return;
            }
            _ => {}
        }
    }
    ops.push(op);
}

/// Rescues an unmapped/discordant mate inside `[win_start, win_end)` on `ref_id` using
/// a fast 9-mer Bloom-filtered diagonal scan followed by `align_candidate`.
pub fn rescue_mate_in_window(
    query: &[u8],
    is_rev: bool,
    ref_id: u32,
    ref_seq: &[u8],
    win_start: usize,
    win_end: usize,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<Alignment> {
    const K9: usize = 9;
    const K9_MASK: u32 = (1u32 << (2 * K9)) - 1;

    let qlen = query.len();
    let win_end = win_end.min(ref_seq.len());
    if qlen < K9 || win_start + K9 > win_end {
        return None;
    }

    // Extract up to 24 evenly spaced 9-mers from query (dense enough to rescue high-NM and soft-clipped mates).
    let mut seeds = [(0u16, 0u32); 24];
    let mut n_seeds = 0usize;
    let mut bloom = [0u64; 8]; // 512-bit fast pre-filter

    let max_start = qlen - K9;
    let step = (max_start / 23).max(1);
    let mut pos = 0usize;
    while pos <= max_start && n_seeds < 24 {
        if let Some(code) = encode_kmer_n(&query[pos..pos + K9]) {
            seeds[n_seeds] = (pos as u16, code);
            n_seeds += 1;
            let h = (code.wrapping_mul(0x9e37_79b1) >> 23) as usize;
            bloom[h >> 6] |= 1u64 << (h & 63);
        }
        pos += step;
    }

    if n_seeds == 0 {
        return None;
    }

    // Single pass over the rescue window to vote on diagonals.
    scratch.rescue_diags.clear();
    let wslice = &ref_seq[win_start..win_end];
    let mut rcode = 0u32;
    let mut valid = 0usize;

    for (i, &b) in wslice.iter().enumerate() {
        let c = BASE_TO_2BIT[b as usize];
        if c >= 4 {
            valid = 0;
            rcode = 0;
            continue;
        }
        rcode = ((rcode << 2) | c as u32) & K9_MASK;
        valid += 1;
        if valid >= K9 {
            let h = (rcode.wrapping_mul(0x9e37_79b1) >> 23) as usize;
            if ((bloom[h >> 6] >> (h & 63)) & 1) != 0 {
                let r_pos = (win_start + i + 1 - K9) as i32;
                for &(q_pos, scode) in &seeds[..n_seeds] {
                    if scode == rcode {
                        scratch.rescue_diags.push(r_pos - q_pos as i32);
                    }
                }
            }
        }
    }

    if scratch.rescue_diags.is_empty() {
        return None;
    }

    scratch.rescue_diags.sort_unstable();
    // Pick up to 2 best diagonal clusters (within +-16 bp).
    let mut best_diag = scratch.rescue_diags[0];
    let mut best_cnt = 0usize;
    let mut second_diag = None;
    let mut second_cnt = 0usize;

    let dlen = scratch.rescue_diags.len();
    let mut i = 0;
    while i < dlen {
        let mut j = i + 1;
        while j < dlen && scratch.rescue_diags[j] - scratch.rescue_diags[i] <= 16 {
            j += 1;
        }
        let cnt = j - i;
        let mid_diag = scratch.rescue_diags[(i + j - 1) / 2];
        if cnt > best_cnt {
            if (mid_diag - best_diag).abs() > 24 && best_cnt > 0 {
                second_diag = Some(best_diag);
                second_cnt = best_cnt;
            }
            best_cnt = cnt;
            best_diag = mid_diag;
        } else if cnt > second_cnt && (mid_diag - best_diag).abs() > 24 {
            second_cnt = cnt;
            second_diag = Some(mid_diag);
        }
        i += 1;
    }

    let mut best_aln = align_candidate(
        query,
        is_rev,
        ref_id,
        ref_seq,
        best_diag as i64,
        16,
        cfg,
        scratch,
    );
    if let Some(d2) = second_diag {
        if second_cnt >= 2 {
            if let Some(aln2) = align_candidate(
                query,
                is_rev,
                ref_id,
                ref_seq,
                d2 as i64,
                16,
                cfg,
                scratch,
            ) {
                if best_aln.as_ref().map_or(true, |a| aln2.score > a.score) {
                    best_aln = Some(aln2);
                }
            }
        }
    }
    best_aln
}

#[inline]
fn encode_kmer_n(seq: &[u8]) -> Option<u32> {
    let mut v = 0u32;
    for &b in seq {
        let c = BASE_TO_2BIT[b as usize];
        if c >= 4 {
            return None;
        }
        v = (v << 2) | (c as u32);
    }
    Some(v)
}
