use std::collections::{HashMap, VecDeque};
use std::io;
use std::path::Path;
use std::thread;
use std::time::Instant;

use crate::bam::{AlignHeader, AlignRecord, BaiIndex, BamReader, ReadRecordStatus, SamReader};
use crate::fasta::Contig;
use crate::pileup::{
    normalize_cigar, NormOp, WindowEditStats, WindowPileup, DEFAULT_QUAL, MAX_QUAL_WEIGHT,
};
use crate::poa::{poa_polish_window, ReadSlice};

/// Polishing mode selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PolishMode {
    /// Fast CIGAR pileup with automatic POA refinement on complex multi-indel windows.
    Auto,
    /// Exact CIGAR pileup and insertion-column consensus only.
    Pileup,
    /// Windowed SPOA partial order alignment on all covered windows.
    Poa,
}

impl PolishMode {
    pub fn as_str(&self) -> &'static str {
        match self {
            PolishMode::Auto => "auto",
            PolishMode::Pileup => "pileup",
            PolishMode::Poa => "poa",
        }
    }
}

/// Configuration parameters for consensus polishing.
#[derive(Clone, Debug)]
pub struct PolishConfig {
    pub min_cov: usize,
    pub min_mapq: u8,
    pub window: usize,
    pub overlap: usize,
    pub max_depth: usize,
    pub poa_threshold: f64,
    pub mode: PolishMode,
    pub threads: usize,
}

impl Default for PolishConfig {
    fn default() -> Self {
        Self {
            min_cov: 3,
            min_mapq: 10,
            window: 500,
            overlap: 50,
            max_depth: 40,
            poa_threshold: 0.05,
            mode: PolishMode::Auto,
            threads: 2,
        }
    }
}

/// Input alignment source (binary BGZF BAM or plain-text SAM).
pub enum AlignInput<'a> {
    Bam(&'a Path),
    Sam(&'a Path),
}

/// Per-contig polishing statistics.
#[derive(Clone, Debug, Default)]
pub struct ContigStats {
    pub name: String,
    pub draft_len: u64,
    pub polished_len: u64,
    pub reads_used: u64,
    pub low_cov_bases: u64,
    pub snps_fixed: u64,
    pub dels_fixed: u64,
    pub ins_events_fixed: u64,
    pub ins_bases_added: u64,
    pub homopolymer_edits: u64,
    pub total_windows: u64,
    pub poa_windows: u64,
}

/// Run-level polishing summary and metrics.
#[derive(Clone, Debug, Default)]
pub struct PolishStats {
    pub mode: String,
    pub contigs_total: usize,
    pub contigs_with_reads: usize,
    pub reads_accepted: u64,
    pub reads_filtered: u64,
    pub total_draft_bases: u64,
    pub total_polished_bases: u64,
    pub total_low_cov_bases: u64,
    pub total_snps_fixed: u64,
    pub total_dels_fixed: u64,
    pub total_ins_events_fixed: u64,
    pub total_ins_bases_added: u64,
    pub total_homopolymer_edits: u64,
    pub total_windows: u64,
    pub poa_windows_triggered: u64,
    pub elapsed_secs: f64,
    pub throughput_mbp_per_s: f64,
    pub per_contig: Vec<ContigStats>,
}

impl PolishStats {
    /// Serializes summary metrics to formatted JSON without external dependencies.
    pub fn to_json(&self) -> String {
        let total_edits = self.total_snps_fixed + self.total_dels_fixed + self.total_ins_events_fixed;
        let edits_per_kb = if self.total_draft_bases > 0 {
            (total_edits as f64) * 1000.0 / (self.total_draft_bases as f64)
        } else {
            0.0
        };
        let mut s = String::with_capacity(2048);
        s.push_str("{\n");
        s.push_str(&format!("  \"mode\": \"{}\",\n", json_escape(&self.mode)));
        s.push_str(&format!("  \"contigs_total\": {},\n", self.contigs_total));
        s.push_str(&format!(
            "  \"contigs_with_reads\": {},\n",
            self.contigs_with_reads
        ));
        s.push_str(&format!("  \"reads_accepted\": {},\n", self.reads_accepted));
        s.push_str(&format!("  \"reads_filtered\": {},\n", self.reads_filtered));
        s.push_str(&format!(
            "  \"total_draft_bases\": {},\n",
            self.total_draft_bases
        ));
        s.push_str(&format!(
            "  \"total_polished_bases\": {},\n",
            self.total_polished_bases
        ));
        s.push_str(&format!(
            "  \"total_low_cov_bases\": {},\n",
            self.total_low_cov_bases
        ));
        s.push_str(&format!(
            "  \"total_snps_fixed\": {},\n",
            self.total_snps_fixed
        ));
        s.push_str(&format!(
            "  \"total_dels_fixed\": {},\n",
            self.total_dels_fixed
        ));
        s.push_str(&format!(
            "  \"total_ins_events_fixed\": {},\n",
            self.total_ins_events_fixed
        ));
        s.push_str(&format!(
            "  \"total_ins_bases_added\": {},\n",
            self.total_ins_bases_added
        ));
        s.push_str(&format!(
            "  \"total_homopolymer_edits\": {},\n",
            self.total_homopolymer_edits
        ));
        s.push_str(&format!("  \"total_edits\": {},\n", total_edits));
        s.push_str(&format!("  \"edits_per_kb\": {:.4},\n", edits_per_kb));
        s.push_str(&format!("  \"total_windows\": {},\n", self.total_windows));
        s.push_str(&format!(
            "  \"poa_windows_triggered\": {},\n",
            self.poa_windows_triggered
        ));
        s.push_str(&format!("  \"elapsed_secs\": {:.6},\n", self.elapsed_secs));
        s.push_str(&format!(
            "  \"throughput_mbp_per_s\": {:.4},\n",
            self.throughput_mbp_per_s
        ));
        s.push_str("  \"contigs\": [\n");
        for (i, c) in self.per_contig.iter().enumerate() {
            let comma = if i + 1 < self.per_contig.len() { "," } else { "" };
            s.push_str(&format!(
                "    {{\"name\": \"{}\", \"draft_len\": {}, \"polished_len\": {}, \"reads_used\": {}, \"low_cov_bases\": {}, \"snps_fixed\": {}, \"dels_fixed\": {}, \"ins_events_fixed\": {}, \"ins_bases_added\": {}, \"homopolymer_edits\": {}, \"total_windows\": {}, \"poa_windows\": {}}}{}\n",
                json_escape(&c.name),
                c.draft_len,
                c.polished_len,
                c.reads_used,
                c.low_cov_bases,
                c.snps_fixed,
                c.dels_fixed,
                c.ins_events_fixed,
                c.ins_bases_added,
                c.homopolymer_edits,
                c.total_windows,
                c.poa_windows,
                comma
            ));
        }
        s.push_str("  ]\n");
        s.push_str("}\n");
        s
    }
}

fn json_escape(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

/// Active state for one reference window `[core_start, core_end)`.
struct WindowState {
    pileup: WindowPileup,
    ext_start: usize,
    ext_end: usize,
    slices: Vec<ReadSlice>,
    /// Cached index and rank key of the weakest slice currently in `slices`.
    min_slice_idx: usize,
    min_slice_key: (u8, usize, u8, u32),
}

impl WindowState {
    fn new(win_idx: usize, contig_len: usize, cfg: &PolishConfig) -> Self {
        let core_start = win_idx * cfg.window;
        let core_end = (core_start + cfg.window).min(contig_len);
        let ext_start = core_start.saturating_sub(cfg.overlap);
        let ext_end = (core_end + cfg.overlap).min(contig_len);
        Self {
            pileup: WindowPileup::new(core_start, core_end),
            ext_start,
            ext_end,
            slices: Vec::new(),
            min_slice_idx: 0,
            min_slice_key: (0, 0, 0, 0),
        }
    }

    #[inline]
    fn accepts_slice_key(&self, key: (u8, usize, u8, u32), max_depth: usize) -> bool {
        if max_depth == 0 {
            return false;
        }
        self.slices.len() < max_depth || key > self.min_slice_key
    }

    fn insert_slice(&mut self, slice: ReadSlice, max_depth: usize) {
        if max_depth == 0 {
            return;
        }
        let key = slice.rank_key();
        if self.slices.len() < max_depth {
            let idx = self.slices.len();
            self.slices.push(slice);
            if idx == 0 || key < self.min_slice_key {
                self.min_slice_idx = idx;
                self.min_slice_key = key;
            }
        } else if key > self.min_slice_key {
            self.slices[self.min_slice_idx] = slice;
            let mut best_min_idx = 0usize;
            let mut best_min_key = self.slices[0].rank_key();
            for (i, s) in self.slices.iter().enumerate().skip(1) {
                let k = s.rank_key();
                if k < best_min_key {
                    best_min_key = k;
                    best_min_idx = i;
                }
            }
            self.min_slice_idx = best_min_idx;
            self.min_slice_key = best_min_key;
        }
    }
}

/// Polishes a single finalized `WindowState` using pileup, POA, or auto mode.
fn finalize_window(
    mut ws: WindowState,
    draft: &[u8],
    cfg: &PolishConfig,
) -> (Vec<u8>, WindowEditStats) {
    let core_start = ws.pileup.core_start;
    let core_end = ws.pileup.core_end;

    match cfg.mode {
        PolishMode::Pileup => ws.pileup.call_consensus(draft, cfg.min_cov),
        PolishMode::Poa => {
            if ws.slices.len() >= cfg.min_cov {
                poa_polish_window(
                    draft,
                    ws.ext_start,
                    ws.ext_end,
                    core_start,
                    core_end,
                    &ws.slices,
                    &ws.pileup.raw_depth,
                    cfg.min_cov,
                )
            } else {
                ws.pileup.call_consensus(draft, cfg.min_cov)
            }
        }
        PolishMode::Auto => {
            let disc = ws.pileup.compute_indel_discordance(cfg.min_cov);
            if disc > cfg.poa_threshold && ws.slices.len() >= cfg.min_cov {
                let (seq, mut stats) = poa_polish_window(
                    draft,
                    ws.ext_start,
                    ws.ext_end,
                    core_start,
                    core_end,
                    &ws.slices,
                    &ws.pileup.raw_depth,
                    cfg.min_cov,
                );
                stats.indel_discordance = disc;
                (seq, stats)
            } else {
                let (seq, mut stats) = ws.pileup.call_consensus(draft, cfg.min_cov);
                stats.indel_discordance = disc;
                (seq, stats)
            }
        }
    }
}

/// Polishes a batch of completed windows in parallel using `std::thread::scope`.
fn finalize_window_batch(
    batch: Vec<WindowState>,
    draft: &[u8],
    cfg: &PolishConfig,
) -> Vec<(Vec<u8>, WindowEditStats)> {
    let n = batch.len();
    if n == 0 {
        return Vec::new();
    }
    let threads = cfg.threads.max(1).min(n);
    if threads == 1 || n <= 2 {
        return batch
            .into_iter()
            .map(|ws| finalize_window(ws, draft, cfg))
            .collect();
    }

    let chunk_size = (n + threads - 1) / threads;
    let mut chunks: Vec<Vec<WindowState>> = Vec::with_capacity(threads);
    let mut iter = batch.into_iter();
    for _ in 0..threads {
        let mut part = Vec::with_capacity(chunk_size);
        for _ in 0..chunk_size {
            if let Some(ws) = iter.next() {
                part.push(ws);
            } else {
                break;
            }
        }
        if !part.is_empty() {
            chunks.push(part);
        }
    }

    let mut out_parts: Vec<Vec<(Vec<u8>, WindowEditStats)>> = vec![Vec::new(); chunks.len()];
    thread::scope(|s| {
        for (part, out_slot) in chunks.into_iter().zip(out_parts.iter_mut()) {
            s.spawn(move || {
                let mut res = Vec::with_capacity(part.len());
                for ws in part {
                    res.push(finalize_window(ws, draft, cfg));
                }
                *out_slot = res;
            });
        }
    });

    let mut results = Vec::with_capacity(n);
    for part in out_parts {
        results.extend(part);
    }
    results
}

/// Streaming per-contig window accumulator that flushes completed windows in batches.
struct ContigAccumulator {
    draft_idx: usize,
    contig_len: usize,
    num_windows: usize,
    next_flush_win: usize,
    active: VecDeque<Option<WindowState>>,
    polished: Vec<u8>,
    stats: ContigStats,
}

impl ContigAccumulator {
    fn new(draft_idx: usize, name: String, contig_len: usize, window_size: usize) -> Self {
        let num_windows = if contig_len == 0 {
            0
        } else {
            (contig_len + window_size - 1) / window_size
        };
        Self {
            draft_idx,
            contig_len,
            num_windows,
            next_flush_win: 0,
            active: VecDeque::new(),
            polished: Vec::with_capacity(contig_len + contig_len / 32),
            stats: ContigStats {
                name,
                draft_len: contig_len as u64,
                total_windows: num_windows as u64,
                ..Default::default()
            },
        }
    }

    #[inline]
    fn get_or_create_window(&mut self, w: usize, cfg: &PolishConfig) -> &mut WindowState {
        let rel = w - self.next_flush_win;
        while self.active.len() <= rel {
            self.active.push_back(None);
        }
        if self.active[rel].is_none() {
            self.active[rel] = Some(WindowState::new(w, self.contig_len, cfg));
        }
        self.active[rel].as_mut().unwrap()
    }

    /// Accumulates one normalized alignment record into overlapping windows.
    fn add_read(
        &mut self,
        rec: &AlignRecord,
        norm_ops: &[NormOp],
        draft: &[u8],
        cfg: &PolishConfig,
    ) {
        if norm_ops.is_empty() || self.contig_len == 0 {
            return;
        }
        self.stats.reads_used += 1;

        let qual_at = |qi: usize| -> u32 {
            if rec.has_qual && qi < rec.qual.len() {
                (rec.qual[qi] as u32).clamp(1, MAX_QUAL_WEIGHT)
            } else {
                DEFAULT_QUAL
            }
        };

        let wsize = cfg.window;
        let mut r_start = usize::MAX;
        let mut r_end = 0usize;

        // Pass 1: accumulate exact CIGAR pileup votes and interior gap spans.
        let mut prev_r_end: Option<usize> = None;
        let mut prev_was_ins = false;
        let mut prev_q_end = 0usize;

        for op in norm_ops {
            match *op {
                NormOp::Match { rpos, qpos, len } => {
                    if rpos < r_start {
                        r_start = rpos;
                    }
                    if rpos + len > r_end {
                        r_end = rpos + len;
                    }

                    // Count gap immediately preceding this Match if contiguous with prior Match/Del.
                    if let Some(pe) = prev_r_end {
                        if !prev_was_ins && pe == rpos && pe > 0 && pe < self.contig_len {
                            let gap_pos = pe - 1;
                            let w_idx = gap_pos / wsize;
                            if w_idx >= self.next_flush_win && w_idx < self.num_windows {
                                let w = ((qual_at(prev_q_end.saturating_sub(1)) + qual_at(qpos))
                                    / 2)
                                .clamp(1, MAX_QUAL_WEIGHT);
                                self.get_or_create_window(w_idx, cfg)
                                    .pileup
                                    .add_gap_span(gap_pos, w);
                            }
                        }
                    }

                    // Dispatch base votes and internal gap spans chunked by window.
                    let mut off = 0usize;
                    while off < len {
                        let gp = rpos + off;
                        let w_idx = gp / wsize;
                        let win_end = ((w_idx + 1) * wsize).min(self.contig_len);
                        let run = (len - off).min(win_end.saturating_sub(gp));
                        if run == 0 {
                            break;
                        }
                        if w_idx >= self.next_flush_win && w_idx < self.num_windows {
                            let ws = self.get_or_create_window(w_idx, cfg);
                            for k in 0..run {
                                let p = gp + k;
                                let qi = qpos + off + k;
                                let q = qual_at(qi);
                                ws.pileup.add_base(p, rec.seq[qi], q);
                                if off + k + 1 < len {
                                    let q_next = qual_at(qi + 1);
                                    ws.pileup.add_gap_span(p, (q + q_next) / 2);
                                }
                            }
                        }
                        off += run;
                    }

                    prev_r_end = Some(rpos + len);
                    prev_was_ins = false;
                    prev_q_end = qpos + len;
                }
                NormOp::Del { rpos, len, weight } => {
                    if rpos < r_start {
                        r_start = rpos;
                    }
                    if rpos + len > r_end {
                        r_end = rpos + len;
                    }
                    if let Some(pe) = prev_r_end {
                        if !prev_was_ins && pe == rpos && pe > 0 && pe < self.contig_len {
                            let gap_pos = pe - 1;
                            let w_idx = gap_pos / wsize;
                            if w_idx >= self.next_flush_win && w_idx < self.num_windows {
                                self.get_or_create_window(w_idx, cfg)
                                    .pileup
                                    .add_gap_span(gap_pos, weight);
                            }
                        }
                    }

                    let mut off = 0usize;
                    while off < len {
                        let gp = rpos + off;
                        let w_idx = gp / wsize;
                        let win_end = ((w_idx + 1) * wsize).min(self.contig_len);
                        let run = (len - off).min(win_end.saturating_sub(gp));
                        if run == 0 {
                            break;
                        }
                        if w_idx >= self.next_flush_win && w_idx < self.num_windows {
                            let ws = self.get_or_create_window(w_idx, cfg);
                            for k in 0..run {
                                let p = gp + k;
                                ws.pileup.add_del(p, weight);
                                if off + k + 1 < len {
                                    ws.pileup.add_gap_span(p, weight);
                                }
                            }
                        }
                        off += run;
                    }

                    prev_r_end = Some(rpos + len);
                    prev_was_ins = false;
                }
                NormOp::Ins {
                    gap_after,
                    qpos,
                    len,
                    weight,
                } => {
                    let w_idx = gap_after / wsize;
                    if w_idx >= self.next_flush_win && w_idx < self.num_windows {
                        let ws = self.get_or_create_window(w_idx, cfg);
                        ws.pileup.add_gap_span(gap_after, weight);
                        ws.pileup.add_ins(gap_after, &rec.seq[qpos..qpos + len], weight);
                    }
                    prev_was_ins = true;
                    prev_q_end = qpos + len;
                }
            }
        }

        // Pass 2: optionally collect bounded top-depth read slices for POA windows.
        if cfg.mode == PolishMode::Pileup || r_start >= r_end {
            return;
        }

        let mean_q = (rec.mean_qual().round() as u32).clamp(1, MAX_QUAL_WEIGHT);
        let first_w = r_start.saturating_sub(cfg.overlap) / wsize;
        let last_w = ((r_end + cfg.overlap) / wsize).min(self.num_windows.saturating_sub(1));
        let first_w = first_w.max(self.next_flush_win);

        for w in first_w..=last_w {
            let core_start = w * wsize;
            let core_end = (core_start + wsize).min(self.contig_len);
            let ext_start = core_start.saturating_sub(cfg.overlap);
            let ext_end = (core_end + cfg.overlap).min(self.contig_len);

            let ov_start = r_start.max(ext_start);
            let ov_end = r_end.min(ext_end);
            if ov_start >= ov_end {
                continue;
            }
            let spans_left = r_start <= ext_start;
            let spans_right = r_end >= ext_end;
            let span_flag = (spans_left as u8) + (spans_right as u8);
            let candidate_key = (span_flag, ov_end - ov_start, rec.mapq, mean_q);

            let ws = self.get_or_create_window(w, cfg);
            if !ws.accepts_slice_key(candidate_key, cfg.max_depth) {
                continue;
            }

            if let Some(slice) = extract_read_slice(
                rec,
                norm_ops,
                ext_start,
                ext_end,
                spans_left,
                spans_right,
                mean_q,
            ) {
                let max_allowed = (ext_end - ext_start) * 3 + 64;
                if slice.seq.len() <= max_allowed {
                    ws.insert_slice(slice, cfg.max_depth);
                }
            }
        }
        let _ = draft;
    }

    /// Flushes windows `[next_flush_win .. target_end_win)` when `target_end_win > next_flush_win`.
    fn flush_until(&mut self, target_end_win: usize, draft: &[u8], cfg: &PolishConfig) {
        let end_w = target_end_win.min(self.num_windows);
        if end_w <= self.next_flush_win {
            return;
        }
        let count = end_w - self.next_flush_win;
        let mut batch = Vec::with_capacity(count);
        for w in self.next_flush_win..end_w {
            let ws_opt = self.active.pop_front().flatten();
            let ws = ws_opt.unwrap_or_else(|| WindowState::new(w, self.contig_len, cfg));
            batch.push(ws);
        }
        self.next_flush_win = end_w;

        let results = finalize_window_batch(batch, draft, cfg);
        for (seq, st) in results {
            self.polished.extend_from_slice(&seq);
            self.stats.low_cov_bases += st.low_cov_bases;
            self.stats.snps_fixed += st.snps_fixed;
            self.stats.dels_fixed += st.dels_fixed;
            self.stats.ins_events_fixed += st.ins_events_fixed;
            self.stats.ins_bases_added += st.ins_bases_added;
            self.stats.homopolymer_edits += st.homopolymer_edits;
            if st.used_poa {
                self.stats.poa_windows += 1;
            }
        }
    }

    fn finish(mut self, draft: &[u8], cfg: &PolishConfig) -> (Vec<u8>, ContigStats) {
        self.flush_until(self.num_windows, draft, cfg);
        self.stats.polished_len = self.polished.len() as u64;
        (self.polished, self.stats)
    }
}

/// Extracts the exact query slice aligned to `[ext_start, ext_end)` from normalized CIGAR ops.
fn extract_read_slice(
    rec: &AlignRecord,
    norm_ops: &[NormOp],
    ext_start: usize,
    ext_end: usize,
    spans_left: bool,
    spans_right: bool,
    mean_q: u32,
) -> Option<ReadSlice> {
    let mut min_q = usize::MAX;
    let mut max_q = 0usize;
    let mut min_r = usize::MAX;
    let mut max_r = 0usize;

    for op in norm_ops {
        match *op {
            NormOp::Match { rpos, qpos, len } => {
                if rpos + len <= ext_start {
                    continue;
                }
                if rpos >= ext_end {
                    break;
                }
                let a = rpos.max(ext_start);
                let b = (rpos + len).min(ext_end);
                if a < b {
                    let qa = qpos + (a - rpos);
                    let qb = qpos + (b - rpos);
                    min_q = min_q.min(qa);
                    max_q = max_q.max(qb);
                    min_r = min_r.min(a);
                    max_r = max_r.max(b);
                }
            }
            NormOp::Del { rpos, len, .. } => {
                if rpos + len <= ext_start {
                    continue;
                }
                if rpos >= ext_end {
                    break;
                }
                let a = rpos.max(ext_start);
                let b = (rpos + len).min(ext_end);
                if a < b {
                    min_r = min_r.min(a);
                    max_r = max_r.max(b);
                }
            }
            NormOp::Ins {
                gap_after,
                qpos,
                len,
                ..
            } => {
                if gap_after >= ext_start && gap_after + 1 < ext_end {
                    min_q = min_q.min(qpos);
                    max_q = max_q.max(qpos + len);
                }
            }
        }
    }

    if min_q >= max_q || min_r >= max_r || max_q > rec.seq.len() {
        return None;
    }

    Some(ReadSlice {
        seq: rec.seq[min_q..max_q].to_vec(),
        mean_q,
        mapq: rec.mapq,
        local_start: min_r - ext_start,
        local_end: max_r - ext_start,
        spans_left,
        spans_right,
    })
}

/// Polishes `drafts` using aligned reads from `input` (BAM or SAM) according to `cfg`.
pub fn polish_assembly(
    drafts: &[Contig],
    input: AlignInput<'_>,
    cfg: &PolishConfig,
) -> io::Result<(Vec<Contig>, PolishStats)> {
    let t0 = Instant::now();

    let (mut polished, mut contig_stats) = init_polish_state(drafts, cfg.window);

    let mut reads_accepted = 0u64;
    let mut reads_filtered = 0u64;

    match input {
        AlignInput::Bam(path) => {
            let mut reader = BamReader::open(path, cfg.threads)?;
            let header = reader.header.clone();
            let (target_mask, ref_to_draft, target_refs) = build_target_map(&header, drafts);

            if !target_refs.is_empty() {
                let bai_opt = if reader.seekable && header.coordinate_sorted && target_refs[0] > 0 {
                    match BaiIndex::load_for_bam_checked(
                        path,
                        header.refs.len(),
                        reader.file_len.unwrap_or(0),
                    ) {
                        Some(Ok(bai)) => Some(bai),
                        Some(Err(e)) => {
                            eprintln!(
                                "[lr-polish-rs] warning: ignoring incompatible BAI index for {}: {}; streaming BAM",
                                path.display(),
                                e
                            );
                            None
                        }
                        None => None,
                    }
                } else {
                    None
                };

                let outcome = if let Some(bai) = bai_opt {
                    drop(reader);
                    run_bai_indexed_bam(
                        path,
                        &header,
                        &bai,
                        &target_refs,
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?
                } else if header.coordinate_sorted && reader.seekable {
                    run_sorted_stream(
                        |min_mapq, mask, rec| reader.read_next(min_mapq, mask, rec),
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?
                } else {
                    let warn_label = if header.coordinate_sorted {
                        Some("BAM")
                    } else {
                        None
                    };
                    run_unsorted_stream(
                        |min_mapq, mask, rec| reader.read_next(min_mapq, mask, rec),
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        warn_label,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?;
                    StreamOutcome::Completed
                };

                if let StreamOutcome::OutOfOrder(detail) = outcome {
                    eprintln!(
                        "[lr-polish-rs] warning: BAM header declares SO:coordinate but records are out of order ({}); falling back to unsorted streaming",
                        detail
                    );
                    let (reset_pol, reset_st) = init_polish_state(drafts, cfg.window);
                    polished = reset_pol;
                    contig_stats = reset_st;
                    reads_accepted = 0;
                    reads_filtered = 0;
                    let mut fallback_reader = BamReader::open(path, cfg.threads)?;
                    run_unsorted_stream(
                        |min_mapq, mask, rec| fallback_reader.read_next(min_mapq, mask, rec),
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        None,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?;
                }
            }
        }
        AlignInput::Sam(path) => {
            let mut reader = SamReader::open(path)?;
            let header = reader.header.clone();
            let (target_mask, ref_to_draft, target_refs) = build_target_map(&header, drafts);

            if !target_refs.is_empty() {
                let outcome = if header.coordinate_sorted && reader.seekable {
                    run_sorted_stream(
                        |min_mapq, mask, rec| reader.read_next(min_mapq, mask, rec),
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?
                } else {
                    // Non-seekable streams cannot be replayed after early window flushes, so
                    // accumulate in one pass without discarding reads.
                    let warn_label = if header.coordinate_sorted {
                        Some("SAM")
                    } else {
                        None
                    };
                    run_unsorted_stream(
                        |min_mapq, mask, rec| reader.read_next(min_mapq, mask, rec),
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        warn_label,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?;
                    StreamOutcome::Completed
                };

                if let StreamOutcome::OutOfOrder(detail) = outcome {
                    eprintln!(
                        "[lr-polish-rs] warning: SAM header declares SO:coordinate but records are out of order ({}); falling back to unsorted streaming",
                        detail
                    );
                    let (reset_pol, reset_st) = init_polish_state(drafts, cfg.window);
                    polished = reset_pol;
                    contig_stats = reset_st;
                    reads_accepted = 0;
                    reads_filtered = 0;
                    let mut fallback_reader = SamReader::open(path)?;
                    run_unsorted_stream(
                        |min_mapq, mask, rec| fallback_reader.read_next(min_mapq, mask, rec),
                        &target_mask,
                        &ref_to_draft,
                        drafts,
                        cfg,
                        None,
                        &mut polished,
                        &mut contig_stats,
                        &mut reads_accepted,
                        &mut reads_filtered,
                    )?;
                }
            }
        }
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let mut stats = PolishStats {
        mode: cfg.mode.as_str().to_string(),
        contigs_total: drafts.len(),
        reads_accepted,
        reads_filtered,
        elapsed_secs: elapsed,
        ..Default::default()
    };

    for c in &contig_stats {
        if c.reads_used > 0 {
            stats.contigs_with_reads += 1;
        }
        stats.total_draft_bases += c.draft_len;
        stats.total_polished_bases += c.polished_len;
        stats.total_low_cov_bases += c.low_cov_bases;
        stats.total_snps_fixed += c.snps_fixed;
        stats.total_dels_fixed += c.dels_fixed;
        stats.total_ins_events_fixed += c.ins_events_fixed;
        stats.total_ins_bases_added += c.ins_bases_added;
        stats.total_homopolymer_edits += c.homopolymer_edits;
        stats.total_windows += c.total_windows;
        stats.poa_windows_triggered += c.poa_windows;
    }
    stats.throughput_mbp_per_s = if elapsed > 0.0 {
        (stats.total_draft_bases as f64 / 1_000_000.0) / elapsed
    } else {
        0.0
    };
    stats.per_contig = contig_stats;

    Ok((polished, stats))
}

enum StreamOutcome {
    Completed,
    OutOfOrder(String),
}

fn init_polish_state(drafts: &[Contig], window: usize) -> (Vec<Contig>, Vec<ContigStats>) {
    let polished = drafts.to_vec();
    let contig_stats = drafts
        .iter()
        .map(|c| {
            let nw = if c.seq.is_empty() {
                0
            } else {
                (c.seq.len() + window - 1) / window
            };
            ContigStats {
                name: c.name.clone(),
                draft_len: c.seq.len() as u64,
                polished_len: c.seq.len() as u64,
                low_cov_bases: c.seq.len() as u64,
                total_windows: nw as u64,
                ..Default::default()
            }
        })
        .collect();
    (polished, contig_stats)
}

fn build_target_map(
    header: &AlignHeader,
    drafts: &[Contig],
) -> (Vec<bool>, Vec<Option<usize>>, Vec<usize>) {
    let n_ref = header.refs.len();
    let mut target_mask = vec![false; n_ref];
    let mut ref_to_draft = vec![None; n_ref];
    let mut target_refs = Vec::new();

    for (d_idx, c) in drafts.iter().enumerate() {
        if let Some(&ref_id) = header.name_to_id.get(&c.name) {
            if !target_mask[ref_id] {
                target_mask[ref_id] = true;
                ref_to_draft[ref_id] = Some(d_idx);
                target_refs.push(ref_id);
            }
        }
    }
    target_refs.sort_unstable();
    (target_mask, ref_to_draft, target_refs)
}

#[allow(clippy::too_many_arguments)]
fn run_bai_indexed_bam(
    path: &Path,
    header: &AlignHeader,
    bai: &BaiIndex,
    target_refs: &[usize],
    target_mask: &[bool],
    ref_to_draft: &[Option<usize>],
    drafts: &[Contig],
    cfg: &PolishConfig,
    polished: &mut [Contig],
    contig_stats: &mut [ContigStats],
    reads_accepted: &mut u64,
    reads_filtered: &mut u64,
) -> io::Result<StreamOutcome> {
    const FLUSH_BATCH: usize = 64;
    let mut rec = AlignRecord::default();
    let mut norm_ops = Vec::with_capacity(512);

    for &ref_id in target_refs {
        let Some(range) = bai.ref_ranges.get(ref_id).copied().flatten() else {
            continue;
        };
        let Some(d_idx) = ref_to_draft[ref_id] else {
            continue;
        };
        let draft_seq = &drafts[d_idx].seq;
        let mut acc = ContigAccumulator::new(
            d_idx,
            drafts[d_idx].name.clone(),
            draft_seq.len(),
            cfg.window,
        );

        let mut reader = BamReader::open_at_voffset(path, header.clone(), range.min_voffset)?;
        let mut seen_target_ref = false;
        let mut seen_unplaced = false;
        let mut seen_higher_ref = false;
        let mut last_pos: Option<usize> = None;
        loop {
            let rec_voff = reader.current_voffset().unwrap_or(u64::MAX);
            match reader.read_next(cfg.min_mapq, target_mask, &mut rec)? {
                ReadRecordStatus::Eof => break,
                ReadRecordStatus::Filtered { ref_id: r_id, pos } => {
                    if r_id < 0 {
                        if rec_voff < range.max_end_voffset {
                            seen_unplaced = true;
                            continue;
                        }
                        break;
                    }
                    let r = r_id as usize;
                    if r < ref_id {
                        if seen_target_ref || seen_unplaced || seen_higher_ref {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "ref {} after ref {} inside BAI range",
                                r, ref_id
                            )));
                        }
                        continue;
                    }
                    if r > ref_id {
                        if seen_unplaced {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "mapped ref {} after unplaced record inside BAI range",
                                r
                            )));
                        }
                        if rec_voff < range.max_end_voffset {
                            seen_higher_ref = true;
                            continue;
                        }
                        break;
                    }
                    if seen_unplaced {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "mapped ref {} after unplaced record inside BAI range",
                            ref_id
                        )));
                    }
                    if seen_higher_ref {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "ref {} interleaved after higher reference inside BAI range",
                            ref_id
                        )));
                    }
                    if rec_voff >= range.max_end_voffset {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "record for ref {} extends past BAI chunk end",
                            ref_id
                        )));
                    }
                    seen_target_ref = true;
                    if pos >= 0 {
                        let p = pos as usize;
                        if let Some(prev_p) = last_pos {
                            if p < prev_p {
                                return Ok(StreamOutcome::OutOfOrder(format!(
                                    "ref {} pos {} < {}",
                                    ref_id, p, prev_p
                                )));
                            }
                        }
                        last_pos = Some(p);
                    }
                    *reads_filtered += 1;
                }
                ReadRecordStatus::Record => {
                    if rec.ref_id < ref_id {
                        if seen_target_ref || seen_unplaced || seen_higher_ref {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "ref {} after ref {} inside BAI range",
                                rec.ref_id, ref_id
                            )));
                        }
                        continue;
                    }
                    if rec.ref_id > ref_id {
                        if seen_unplaced {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "mapped ref {} after unplaced record inside BAI range",
                                rec.ref_id
                            )));
                        }
                        if rec_voff < range.max_end_voffset {
                            seen_higher_ref = true;
                            continue;
                        }
                        break;
                    }
                    if seen_unplaced {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "mapped ref {} after unplaced record inside BAI range",
                            ref_id
                        )));
                    }
                    if seen_higher_ref {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "ref {} interleaved after higher reference inside BAI range",
                            ref_id
                        )));
                    }
                    if rec_voff >= range.max_end_voffset {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "record for ref {} extends past BAI chunk end",
                            ref_id
                        )));
                    }
                    seen_target_ref = true;
                    if let Some(prev_p) = last_pos {
                        if rec.pos < prev_p {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "ref {} pos {} < {}",
                                ref_id, rec.pos, prev_p
                            )));
                        }
                    }
                    last_pos = Some(rec.pos);
                    *reads_accepted += 1;
                    let ready_end = rec.pos.saturating_sub(cfg.overlap) / cfg.window;
                    if ready_end >= acc.next_flush_win + FLUSH_BATCH {
                        acc.flush_until(ready_end, draft_seq, cfg);
                    }
                    normalize_cigar(&rec, draft_seq, &mut norm_ops);
                    acc.add_read(&rec, &norm_ops, draft_seq, cfg);
                }
            }
        }

        if !seen_target_ref {
            return Ok(StreamOutcome::OutOfOrder(format!(
                "BAI index range for ref {} contained no records for that reference",
                ref_id
            )));
        }

        let (pseq, st) = acc.finish(draft_seq, cfg);
        polished[d_idx].seq = pseq;
        contig_stats[d_idx] = st;
    }

    Ok(StreamOutcome::Completed)
}

#[allow(clippy::too_many_arguments)]
fn run_sorted_stream<F>(
    mut next_fn: F,
    target_mask: &[bool],
    ref_to_draft: &[Option<usize>],
    drafts: &[Contig],
    cfg: &PolishConfig,
    polished: &mut [Contig],
    contig_stats: &mut [ContigStats],
    reads_accepted: &mut u64,
    reads_filtered: &mut u64,
) -> io::Result<StreamOutcome>
where
    F: FnMut(u8, &[bool], &mut AlignRecord) -> io::Result<ReadRecordStatus>,
{
    const FLUSH_BATCH: usize = 64;
    let mut rec = AlignRecord::default();
    let mut norm_ops = Vec::with_capacity(512);
    let mut cur_acc: Option<(usize, ContigAccumulator)> = None;
    let mut last_coord: Option<(usize, usize)> = None;
    let mut seen_unmapped_no_coord = false;

    loop {
        match next_fn(cfg.min_mapq, target_mask, &mut rec)? {
            ReadRecordStatus::Eof => break,
            ReadRecordStatus::Filtered { ref_id, pos } => {
                if ref_id >= 0 {
                    let r = ref_id as usize;
                    if r < target_mask.len() && target_mask[r] {
                        *reads_filtered += 1;
                    }
                    if seen_unmapped_no_coord {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "mapped ref {} after unmapped record",
                            r
                        )));
                    }
                    if let Some((prev_r, prev_p)) = last_coord {
                        if r < prev_r {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "ref {} after ref {}",
                                r, prev_r
                            )));
                        }
                        if r == prev_r && pos >= 0 && (pos as usize) < prev_p {
                            return Ok(StreamOutcome::OutOfOrder(format!(
                                "ref {} pos {} < {}",
                                r, pos, prev_p
                            )));
                        }
                    }
                    let next_p = if pos >= 0 {
                        pos as usize
                    } else {
                        last_coord
                            .filter(|&(prev_r, _)| prev_r == r)
                            .map_or(0, |(_, prev_p)| prev_p)
                    };
                    last_coord = Some((r, next_p));
                } else {
                    seen_unmapped_no_coord = true;
                }
            }
            ReadRecordStatus::Record => {
                let ref_id = rec.ref_id;
                if seen_unmapped_no_coord {
                    return Ok(StreamOutcome::OutOfOrder(format!(
                        "mapped ref {} after unmapped record",
                        ref_id
                    )));
                }
                if let Some((prev_r, prev_p)) = last_coord {
                    if ref_id < prev_r || (ref_id == prev_r && rec.pos < prev_p) {
                        return Ok(StreamOutcome::OutOfOrder(format!(
                            "ref {} pos {} after ref {} pos {}",
                            ref_id, rec.pos, prev_r, prev_p
                        )));
                    }
                }
                last_coord = Some((ref_id, rec.pos));
                *reads_accepted += 1;

                let switch = match &cur_acc {
                    Some((cur_ref, _)) => *cur_ref != ref_id,
                    None => true,
                };
                if switch {
                    if let Some((_, old_acc)) = cur_acc.take() {
                        let d_idx = old_acc.draft_idx;
                        let (pseq, st) = old_acc.finish(&drafts[d_idx].seq, cfg);
                        polished[d_idx].seq = pseq;
                        contig_stats[d_idx] = st;
                    }
                    if let Some(d_idx) = ref_to_draft[ref_id] {
                        cur_acc = Some((
                            ref_id,
                            ContigAccumulator::new(
                                d_idx,
                                drafts[d_idx].name.clone(),
                                drafts[d_idx].seq.len(),
                                cfg.window,
                            ),
                        ));
                    }
                }

                if let Some((_, ref mut acc)) = cur_acc {
                    let draft_seq = &drafts[acc.draft_idx].seq;
                    let ready_end = rec.pos.saturating_sub(cfg.overlap) / cfg.window;
                    if ready_end >= acc.next_flush_win + FLUSH_BATCH {
                        acc.flush_until(ready_end, draft_seq, cfg);
                    }
                    normalize_cigar(&rec, draft_seq, &mut norm_ops);
                    acc.add_read(&rec, &norm_ops, draft_seq, cfg);
                }
            }
        }
    }

    if let Some((_, old_acc)) = cur_acc.take() {
        let d_idx = old_acc.draft_idx;
        let (pseq, st) = old_acc.finish(&drafts[d_idx].seq, cfg);
        polished[d_idx].seq = pseq;
        contig_stats[d_idx] = st;
    }

    Ok(StreamOutcome::Completed)
}

#[allow(clippy::too_many_arguments)]
fn run_unsorted_stream<F>(
    mut next_fn: F,
    target_mask: &[bool],
    ref_to_draft: &[Option<usize>],
    drafts: &[Contig],
    cfg: &PolishConfig,
    warn_order_label: Option<&str>,
    polished: &mut [Contig],
    contig_stats: &mut [ContigStats],
    reads_accepted: &mut u64,
    reads_filtered: &mut u64,
) -> io::Result<()>
where
    F: FnMut(u8, &[bool], &mut AlignRecord) -> io::Result<ReadRecordStatus>,
{
    let mut rec = AlignRecord::default();
    let mut norm_ops = Vec::with_capacity(512);
    let mut accs: HashMap<usize, ContigAccumulator> = HashMap::new();
    let mut last_coord: Option<(usize, usize)> = None;
    let mut seen_unmapped_no_coord = false;
    let mut warned_order = false;

    loop {
        match next_fn(cfg.min_mapq, target_mask, &mut rec)? {
            ReadRecordStatus::Eof => break,
            ReadRecordStatus::Filtered { ref_id, pos } => {
                if ref_id >= 0 {
                    let r = ref_id as usize;
                    if r < target_mask.len() && target_mask[r] {
                        *reads_filtered += 1;
                    }
                    if let Some(label) = warn_order_label {
                        if !warned_order {
                            let detail = if seen_unmapped_no_coord {
                                Some(format!("mapped ref {} after unmapped record", r))
                            } else if let Some((prev_r, prev_p)) = last_coord {
                                if r < prev_r {
                                    Some(format!("ref {} after ref {}", r, prev_r))
                                } else if r == prev_r && pos >= 0 && (pos as usize) < prev_p {
                                    Some(format!("ref {} pos {} < {}", r, pos, prev_p))
                                } else {
                                    None
                                }
                            } else {
                                None
                            };
                            if let Some(d) = detail {
                                eprintln!(
                                    "[lr-polish-rs] warning: {} header declares SO:coordinate on non-seekable stream but records are out of order ({}); continuing single-pass unsorted accumulation",
                                    label, d
                                );
                                warned_order = true;
                            }
                        }
                        let next_p = if pos >= 0 {
                            pos as usize
                        } else {
                            last_coord
                                .filter(|&(prev_r, _)| prev_r == r)
                                .map_or(0, |(_, prev_p)| prev_p)
                        };
                        last_coord = Some((r, next_p));
                    }
                } else {
                    seen_unmapped_no_coord = true;
                }
            }
            ReadRecordStatus::Record => {
                if let Some(label) = warn_order_label {
                    if !warned_order {
                        let detail = if seen_unmapped_no_coord {
                            Some(format!("mapped ref {} after unmapped record", rec.ref_id))
                        } else if let Some((prev_r, prev_p)) = last_coord {
                            if rec.ref_id < prev_r || (rec.ref_id == prev_r && rec.pos < prev_p) {
                                Some(format!(
                                    "ref {} pos {} after ref {} pos {}",
                                    rec.ref_id, rec.pos, prev_r, prev_p
                                ))
                            } else {
                                None
                            }
                        } else {
                            None
                        };
                        if let Some(d) = detail {
                            eprintln!(
                                "[lr-polish-rs] warning: {} header declares SO:coordinate on non-seekable stream but records are out of order ({}); continuing single-pass unsorted accumulation",
                                label, d
                            );
                            warned_order = true;
                        }
                    }
                    last_coord = Some((rec.ref_id, rec.pos));
                }
                *reads_accepted += 1;
                let Some(d_idx) = ref_to_draft[rec.ref_id] else {
                    continue;
                };
                let draft_seq = &drafts[d_idx].seq;
                let acc = accs.entry(d_idx).or_insert_with(|| {
                    ContigAccumulator::new(
                        d_idx,
                        drafts[d_idx].name.clone(),
                        draft_seq.len(),
                        cfg.window,
                    )
                });
                normalize_cigar(&rec, draft_seq, &mut norm_ops);
                acc.add_read(&rec, &norm_ops, draft_seq, cfg);
            }
        }
    }

    let mut d_indices: Vec<usize> = accs.keys().copied().collect();
    d_indices.sort_unstable();
    for d_idx in d_indices {
        if let Some(acc) = accs.remove(&d_idx) {
            let (pseq, st) = acc.finish(&drafts[d_idx].seq, cfg);
            polished[d_idx].seq = pseq;
            contig_stats[d_idx] = st;
        }
    }

    Ok(())
}
