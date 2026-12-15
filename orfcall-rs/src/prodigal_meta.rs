//! Bit-faithful, multi-threaded pure-Rust implementation of Prodigal 2.6.3 `-p meta`.
//!
//! Derived from PRODIGAL (PROkaryotic DynamIc Programming Genefinding ALgorithm) v2.6.3
//! Copyright (C) 2007-2016 University of Tennessee / UT-Battelle
//! Code Author: Doug Hyatt
//! License: GPL-3.0-only

use std::borrow::Cow;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::dp::{CallConfig, ContigResult, PredictedGene};
use crate::fasta::{Contig, BASE_A, BASE_C, BASE_G, BASE_N, BASE_T};
use crate::genetic_code::{GeneticCode, StartType};
use crate::prodigal_models::{prodigal_meta_models, ProdigalModel};

const MAX_SAM_OVLP: i32 = 60;
const MAX_OPP_OVLP: i32 = 200;
const MAX_NODE_DIST: usize = 500;
const OPER_DIST: i32 = 60;
const EDGE_BONUS: f64 = 0.74;
const EDGE_UPS: f64 = -1.00;
const META_PEN: f64 = 7.5;
const MASK_SIZE: usize = 50;
const MAX_GENES: usize = 30000;

// Prodigal 2-bit base codes: A=0, G=1, C=2, T=3 (unknown bases map to C=2).
const PA: u8 = 0;
const PG: u8 = 1;
const PC: u8 = 2;
const PT: u8 = 3;

// Prodigal 6-bit codon indices (b0 | (b1 << 2) | (b2 << 4) in A=0, G=1, C=2, T=3).
const PCODON_TAA: u16 = (PT as u16) | ((PA as u16) << 2) | ((PA as u16) << 4); // 3
const PCODON_TAG: u16 = (PT as u16) | ((PA as u16) << 2) | ((PG as u16) << 4); // 19
const PCODON_TGA: u16 = (PT as u16) | ((PG as u16) << 2) | ((PA as u16) << 4); // 7
const PCODON_ATG: u16 = (PA as u16) | ((PT as u16) << 2) | ((PG as u16) << 4); // 28
const PCODON_GTG: u16 = (PG as u16) | ((PT as u16) << 2) | ((PG as u16) << 4); // 29
const PCODON_TTG: u16 = (PT as u16) | ((PT as u16) << 2) | ((PG as u16) << 4); // 31

const NODE_ATG: u8 = 0;
const NODE_GTG: u8 = 1;
const NODE_TTG: u8 = 2;
const NODE_STOP: u8 = 3;

const SD_MOTIFS: [&str; 28] = [
    "None",
    "GGA/GAG/AGG",
    "3Base/5BMM",
    "4Base/6BMM",
    "AGxAG",
    "AGxAG",
    "GGA/GAG/AGG",
    "GGxGG",
    "GGxGG",
    "AGxAG",
    "AGGAG(G)/GGAGG",
    "AGGA/GGAG/GAGG",
    "AGGA/GGAG/GAGG",
    "GGA/GAG/AGG",
    "GGxGG",
    "AGGA",
    "GGAG/GAGG",
    "AGxAGG/AGGxGG",
    "AGxAGG/AGGxGG",
    "AGxAGG/AGGxGG",
    "AGGAG/GGAGG",
    "AGGAG",
    "AGGAG",
    "GGAGG",
    "GGAGG",
    "AGGAGG",
    "AGGAGG",
    "AGGAGG",
];

const SD_SPACERS: [&str; 28] = [
    "None", "3-4bp", "13-15bp", "13-15bp", "11-12bp", "3-4bp", "11-12bp", "11-12bp", "3-4bp",
    "5-10bp", "13-15bp", "3-4bp", "11-12bp", "5-10bp", "5-10bp", "5-10bp", "5-10bp", "11-12bp",
    "3-4bp", "5-10bp", "11-12bp", "3-4bp", "5-10bp", "3-4bp", "5-10bp", "11-12bp", "3-4bp",
    "5-10bp",
];

#[derive(Debug, Clone, Copy, Default)]
struct MaskRegion {
    begin: i32,
    end: i32,
}

#[derive(Debug, Clone, Copy, Default)]
struct MotifHit {
    ndx: u16,
    len: u8,
    spacer: u8,
    score: f64,
}

#[derive(Debug, Clone, Copy)]
struct Node {
    ntype: u8,
    edge: bool,
    strand: i8,
    elim: bool,
    rbs: [u8; 2],
    ov_mark: i8,
    ndx: i32,
    stop_val: i32,
    star_ptr: [i32; 3],
    traceb: i32,
    tracef: i32,
    cscore: f64,
    gc_cont: f64,
    uscore: f64,
    tscore: f64,
    rscore: f64,
    sscore: f64,
    score: f64,
    mot: MotifHit,
}

impl Default for Node {
    fn default() -> Self {
        Self {
            ntype: 0,
            edge: false,
            strand: 0,
            elim: false,
            rbs: [0, 0],
            ov_mark: -1,
            ndx: 0,
            stop_val: 0,
            star_ptr: [0, 0, 0],
            traceb: -1,
            tracef: -1,
            cscore: 0.0,
            gc_cont: 0.0,
            uscore: 0.0,
            tscore: 0.0,
            rscore: 0.0,
            sscore: 0.0,
            score: 0.0,
            mot: MotifHit::default(),
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct RawGene {
    begin: i32,
    end: i32,
    start_ndx: usize,
    stop_ndx: usize,
}

/// Per-worker reusable scratch buffers to avoid per-contig and per-model heap allocations.
struct ContigScratch {
    pseq: Vec<u8>,
    prseq: Vec<u8>,
    fwd_dc: Vec<u16>,
    rev_dc: Vec<u16>,
    masks: Vec<MaskRegion>,
    nodes: Vec<Node>,
    raw_genes: Vec<RawGene>,
}

impl ContigScratch {
    fn new() -> Self {
        Self {
            pseq: Vec::new(),
            prseq: Vec::new(),
            fwd_dc: Vec::new(),
            rev_dc: Vec::new(),
            masks: Vec::new(),
            nodes: Vec::new(),
            raw_genes: Vec::new(),
        }
    }
}

#[inline(always)]
fn is_stop_codon(codon: u16, trans_table: i32) -> bool {
    if trans_table == 4 {
        codon == PCODON_TAA || codon == PCODON_TAG
    } else {
        codon == PCODON_TAA || codon == PCODON_TAG || codon == PCODON_TGA
    }
}

#[inline(always)]
fn is_gc_pbase(b: u8) -> u8 {
    u8::from(b == PG || b == PC)
}

#[inline(always)]
fn cross_mask(x: i32, y: i32, masks: &[MaskRegion]) -> bool {
    for m in masks {
        if y < m.begin || x > m.end {
            continue;
        }
        return true;
    }
    false
}

/// Populate `pseq`, `prseq`, `fwd_dc`, `rev_dc`, and optional N-run masks for a contig.
fn prepare_sequence(contig: &Contig, do_mask: bool, sc: &mut ContigScratch) {
    let slen = contig.seq.len();
    sc.pseq.clear();
    sc.pseq.resize(slen + 6, PA);
    sc.prseq.clear();
    sc.prseq.resize(slen + 6, PA);
    sc.masks.clear();

    let mut mask_beg: i32 = -1;
    for (i, &b) in contig.seq.iter().enumerate() {
        if do_mask {
            if mask_beg != -1 && b != BASE_N {
                if (i as i32 - mask_beg) as usize >= MASK_SIZE {
                    sc.masks.push(MaskRegion {
                        begin: mask_beg,
                        end: i as i32 - 1,
                    });
                }
                mask_beg = -1;
            }
            if mask_beg == -1 && b == BASE_N {
                mask_beg = i as i32;
            }
        }
        let pb = match b {
            BASE_A => PA,
            BASE_G => PG,
            BASE_C => PC,
            BASE_T => PT,
            _ => PC,
        };
        sc.pseq[i] = pb;
        let rb = if b == BASE_N { PC } else { 3 - pb };
        sc.prseq[slen - 1 - i] = rb;
    }

    sc.fwd_dc.clear();
    sc.fwd_dc.resize(slen, 0);
    sc.rev_dc.clear();
    sc.rev_dc.resize(slen, 0);

    if slen > 0 {
        let mut fw: u16 = (sc.pseq[0] as u16)
            | ((sc.pseq[1] as u16) << 2)
            | ((sc.pseq[2] as u16) << 4)
            | ((sc.pseq[3] as u16) << 6)
            | ((sc.pseq[4] as u16) << 8)
            | ((sc.pseq[5] as u16) << 10);
        let mut rw: u16 = (sc.prseq[0] as u16)
            | ((sc.prseq[1] as u16) << 2)
            | ((sc.prseq[2] as u16) << 4)
            | ((sc.prseq[3] as u16) << 6)
            | ((sc.prseq[4] as u16) << 8)
            | ((sc.prseq[5] as u16) << 10);
        sc.fwd_dc[0] = fw;
        sc.rev_dc[0] = rw;
        for i in 1..slen {
            fw = (fw >> 2) | ((sc.pseq[i + 5] as u16) << 10);
            rw = (rw >> 2) | ((sc.prseq[i + 5] as u16) << 10);
            sc.fwd_dc[i] = fw;
            sc.rev_dc[i] = rw;
        }
    }
}

/// Enumerate all candidate start/stop nodes on both strands for a translation table,
/// sort in Prodigal's `(ndx ASC, strand DESC)` order, and precompute per-ORF GC content.
fn build_nodes(
    slen: usize,
    closed: bool,
    trans_table: i32,
    min_gene_bp: usize,
    min_edge_gene_bp: usize,
    sc: &mut ContigScratch,
) {
    sc.nodes.clear();
    if slen < 3 {
        return;
    }
    let min_gene = min_gene_bp.min(i32::MAX as usize) as i32;
    let min_edge_gene = min_edge_gene_bp.min(i32::MAX as usize) as i32;
    let slen_i = slen as i32;
    let slmod = slen_i % 3;

    // Forward strand nodes.
    let mut last = [0i32; 3];
    let mut saw_start = [false; 3];
    let mut min_dist = [min_edge_gene; 3];
    for i in 0..3i32 {
        let idx = ((i + slmod) % 3) as usize;
        last[idx] = slen_i + i;
        if !closed {
            while last[idx] + 2 > slen_i - 1 {
                last[idx] -= 3;
            }
        }
    }

    for i in (0..=(slen_i - 3)).rev() {
        let fr = (i % 3) as usize;
        let codon = sc.fwd_dc[i as usize] & 0x3F;
        if is_stop_codon(codon, trans_table) {
            if saw_start[fr] {
                let lpos = last[fr];
                let edge = !is_stop_codon(sc.fwd_dc[lpos as usize] & 0x3F, trans_table);
                sc.nodes.push(Node {
                    ndx: lpos,
                    ntype: NODE_STOP,
                    strand: 1,
                    stop_val: i,
                    edge,
                    ..Node::default()
                });
            }
            min_dist[fr] = min_gene;
            last[fr] = i;
            saw_start[fr] = false;
            continue;
        }
        if last[fr] >= slen_i {
            continue;
        }
        let lpos = last[fr];
        if (codon == PCODON_ATG || codon == PCODON_GTG || codon == PCODON_TTG)
            && (lpos - i + 3) >= min_dist[fr]
            && !cross_mask(i, lpos, &sc.masks)
        {
            let ntype = if codon == PCODON_ATG {
                NODE_ATG
            } else if codon == PCODON_GTG {
                NODE_GTG
            } else {
                NODE_TTG
            };
            saw_start[fr] = true;
            sc.nodes.push(Node {
                ndx: i,
                ntype,
                strand: 1,
                stop_val: lpos,
                edge: false,
                ..Node::default()
            });
        } else if i <= 2
            && !closed
            && (lpos - i) > min_edge_gene
            && !cross_mask(i, lpos, &sc.masks)
        {
            saw_start[fr] = true;
            sc.nodes.push(Node {
                ndx: i,
                ntype: NODE_ATG,
                strand: 1,
                stop_val: lpos,
                edge: true,
                ..Node::default()
            });
        }
    }

    for i in 0..3usize {
        if saw_start[i] {
            let lpos = last[i];
            let edge = !is_stop_codon(sc.fwd_dc[lpos as usize] & 0x3F, trans_table);
            sc.nodes.push(Node {
                ndx: lpos,
                ntype: NODE_STOP,
                strand: 1,
                stop_val: i as i32 - 6,
                edge,
                ..Node::default()
            });
        }
    }

    // Reverse strand nodes.
    for i in 0..3i32 {
        let idx = ((i + slmod) % 3) as usize;
        last[idx] = slen_i + i;
        saw_start[i as usize] = false;
        min_dist[i as usize] = min_edge_gene;
        if !closed {
            while last[idx] + 2 > slen_i - 1 {
                last[idx] -= 3;
            }
        }
    }

    for i in (0..=(slen_i - 3)).rev() {
        let fr = (i % 3) as usize;
        let codon = sc.rev_dc[i as usize] & 0x3F;
        if is_stop_codon(codon, trans_table) {
            if saw_start[fr] {
                let lpos = last[fr];
                let edge = !is_stop_codon(sc.rev_dc[lpos as usize] & 0x3F, trans_table);
                sc.nodes.push(Node {
                    ndx: slen_i - lpos - 1,
                    ntype: NODE_STOP,
                    strand: -1,
                    stop_val: slen_i - i - 1,
                    edge,
                    ..Node::default()
                });
            }
            min_dist[fr] = min_gene;
            last[fr] = i;
            saw_start[fr] = false;
            continue;
        }
        if last[fr] >= slen_i {
            continue;
        }
        let lpos = last[fr];
        if (codon == PCODON_ATG || codon == PCODON_GTG || codon == PCODON_TTG)
            && (lpos - i + 3) >= min_dist[fr]
            && !cross_mask(slen_i - lpos - 1, slen_i - i - 1, &sc.masks)
        {
            let ntype = if codon == PCODON_ATG {
                NODE_ATG
            } else if codon == PCODON_GTG {
                NODE_GTG
            } else {
                NODE_TTG
            };
            saw_start[fr] = true;
            sc.nodes.push(Node {
                ndx: slen_i - i - 1,
                ntype,
                strand: -1,
                stop_val: slen_i - lpos - 1,
                edge: false,
                ..Node::default()
            });
        } else if i <= 2
            && !closed
            && (lpos - i) > min_edge_gene
            && !cross_mask(slen_i - lpos - 1, slen_i - i - 1, &sc.masks)
        {
            saw_start[fr] = true;
            sc.nodes.push(Node {
                ndx: slen_i - i - 1,
                ntype: NODE_ATG,
                strand: -1,
                stop_val: slen_i - lpos - 1,
                edge: true,
                ..Node::default()
            });
        }
    }

    for i in 0..3usize {
        if saw_start[i] {
            let lpos = last[i];
            let edge = !is_stop_codon(sc.rev_dc[lpos as usize] & 0x3F, trans_table);
            sc.nodes.push(Node {
                ndx: slen_i - lpos - 1,
                ntype: NODE_STOP,
                strand: -1,
                stop_val: slen_i - i as i32 + 5,
                edge,
                ..Node::default()
            });
        }
    }

    sc.nodes
        .sort_unstable_by(|a, b| a.ndx.cmp(&b.ndx).then_with(|| b.strand.cmp(&a.strand)));

    calc_orf_gc(&sc.pseq, &mut sc.nodes);
}

fn calc_orf_gc(pseq: &[u8], nodes: &mut [Node]) {
    let nn = nodes.len();
    let mut gc = [0.0f64; 3];
    let mut last = [0i32; 3];

    for i in (0..nn).rev() {
        let fr = (nodes[i].ndx % 3) as usize;
        if nodes[i].strand == 1 && nodes[i].ntype == NODE_STOP {
            let p = nodes[i].ndx as usize;
            last[fr] = nodes[i].ndx;
            gc[fr] = (is_gc_pbase(pseq[p]) + is_gc_pbase(pseq[p + 1]) + is_gc_pbase(pseq[p + 2]))
                as f64;
        } else if nodes[i].strand == 1 {
            let mut j = last[fr] - 3;
            let target = nodes[i].ndx;
            while j >= target {
                let p = j as usize;
                gc[fr] += (is_gc_pbase(pseq[p])
                    + is_gc_pbase(pseq[p + 1])
                    + is_gc_pbase(pseq[p + 2])) as f64;
                j -= 3;
            }
            let gsize = (((nodes[i].stop_val - nodes[i].ndx).abs() as f64 + 3.0) as f32) as f64;
            nodes[i].gc_cont = gc[fr] / gsize;
            last[fr] = target;
        }
    }

    gc = [0.0; 3];
    for i in 0..nn {
        let fr = (nodes[i].ndx % 3) as usize;
        if nodes[i].strand == -1 && nodes[i].ntype == NODE_STOP {
            let p = nodes[i].ndx as usize;
            last[fr] = nodes[i].ndx;
            gc[fr] = (is_gc_pbase(pseq[p]) + is_gc_pbase(pseq[p - 1]) + is_gc_pbase(pseq[p - 2]))
                as f64;
        } else if nodes[i].strand == -1 {
            let mut j = last[fr] + 3;
            let target = nodes[i].ndx;
            while j <= target {
                let p = j as usize;
                gc[fr] += (is_gc_pbase(pseq[p])
                    + is_gc_pbase(pseq[p + 1])
                    + is_gc_pbase(pseq[p + 2])) as f64;
                j += 3;
            }
            let gsize = (((nodes[i].stop_val - nodes[i].ndx).abs() as f64 + 3.0) as f32) as f64;
            nodes[i].gc_cont = gc[fr] / gsize;
            last[fr] = target;
        }
    }
}

fn reset_node_scores(nodes: &mut [Node]) {
    for n in nodes.iter_mut() {
        n.star_ptr = [0, 0, 0];
        n.rbs = [0, 0];
        n.score = 0.0;
        n.cscore = 0.0;
        n.sscore = 0.0;
        n.rscore = 0.0;
        n.tscore = 0.0;
        n.uscore = 0.0;
        n.traceb = -1;
        n.tracef = -1;
        n.ov_mark = -1;
        n.elim = false;
        n.mot = MotifHit::default();
    }
}

fn raw_coding_score(
    fwd_dc: &[u16],
    rev_dc: &[u16],
    slen: usize,
    nodes: &mut [Node],
    model: &ProdigalModel,
) {
    let nn = nodes.len();
    let gene_dc = &model.gene_dc;
    let lfac_lut = &model.lfac_lut;
    let lfac_1000 = model.lfac_1000;
    let slen_i = slen as i32;

    // Pass 1: raw dicodon coding score accumulation from stop to start.
    let mut score = [0.0f64; 3];
    let mut last = [0i32; 3];
    for i in (0..nn).rev() {
        let fr = (nodes[i].ndx % 3) as usize;
        if nodes[i].strand == 1 && nodes[i].ntype == NODE_STOP {
            last[fr] = nodes[i].ndx;
            score[fr] = 0.0;
        } else if nodes[i].strand == 1 {
            let mut j = last[fr] - 3;
            let target = nodes[i].ndx;
            let mut acc = score[fr];
            while j >= target {
                acc += gene_dc[fwd_dc[j as usize] as usize];
                j -= 3;
            }
            score[fr] = acc;
            nodes[i].cscore = acc;
            last[fr] = target;
        }
    }

    score = [0.0; 3];
    for i in 0..nn {
        let fr = (nodes[i].ndx % 3) as usize;
        if nodes[i].strand == -1 && nodes[i].ntype == NODE_STOP {
            last[fr] = nodes[i].ndx;
            score[fr] = 0.0;
        } else if nodes[i].strand == -1 {
            let mut j = last[fr] + 3;
            let target = nodes[i].ndx;
            let mut acc = score[fr];
            while j <= target {
                acc += gene_dc[rev_dc[(slen_i - j - 1) as usize] as usize];
                j += 3;
            }
            score[fr] = acc;
            nodes[i].cscore = acc;
            last[fr] = target;
        }
    }

    // Pass 2: penalize interior starts with ascending coding upstream.
    score = [-10000.0; 3];
    for n in nodes.iter_mut() {
        let fr = (n.ndx % 3) as usize;
        if n.strand == 1 && n.ntype == NODE_STOP {
            score[fr] = -10000.0;
        } else if n.strand == 1 {
            if n.cscore > score[fr] {
                score[fr] = n.cscore;
            } else {
                n.cscore -= score[fr] - n.cscore;
            }
        }
    }

    score = [-10000.0; 3];
    for n in nodes.iter_mut().rev() {
        let fr = (n.ndx % 3) as usize;
        if n.strand == -1 && n.ntype == NODE_STOP {
            score[fr] = -10000.0;
        } else if n.strand == -1 {
            if n.cscore > score[fr] {
                score[fr] = n.cscore;
            } else {
                n.cscore -= score[fr] - n.cscore;
            }
        }
    }

    // Pass 3: add length-based factor and penalize shorter interior starts.
    // Note: `score` is intentionally NOT reset before Pass 3 (already ends at -10000 after stops,
    // and every forward frame has no starts before its first stop or inherits -10000).
    for n in nodes.iter_mut() {
        let fr = (n.ndx % 3) as usize;
        if n.strand == 1 && n.ntype == NODE_STOP {
            score[fr] = -10000.0;
        } else if n.strand == 1 {
            let codons = ((n.stop_val - n.ndx).abs() + 3) / 3;
            let mut lfac = if codons > 1000 {
                let gsize = (((n.stop_val - n.ndx).abs() as f64 + 3.0) as f32 as f64) / 3.0;
                lfac_1000 * ((gsize - 80.0) / 920.0)
            } else {
                lfac_lut[codons as usize]
            };
            if lfac > score[fr] {
                score[fr] = lfac;
            } else {
                let pen = (score[fr] - lfac).min(lfac).max(0.0);
                lfac -= pen;
            }
            if lfac > 3.0 && n.cscore < 0.5 * lfac {
                n.cscore = 0.5 * lfac;
            }
            n.cscore += lfac;
        }
    }

    for n in nodes.iter_mut().rev() {
        let fr = (n.ndx % 3) as usize;
        if n.strand == -1 && n.ntype == NODE_STOP {
            score[fr] = -10000.0;
        } else if n.strand == -1 {
            let codons = ((n.stop_val - n.ndx).abs() + 3) / 3;
            let mut lfac = if codons > 1000 {
                let gsize = (((n.stop_val - n.ndx).abs() as f64 + 3.0) as f32 as f64) / 3.0;
                lfac_1000 * ((gsize - 80.0) / 920.0)
            } else {
                lfac_lut[codons as usize]
            };
            if lfac > score[fr] {
                score[fr] = lfac;
            } else {
                let pen = (score[fr] - lfac).min(lfac).max(0.0);
                lfac -= pen;
            }
            if lfac > 3.0 && n.cscore < 0.5 * lfac {
                n.cscore = 0.5 * lfac;
            }
            n.cscore += lfac;
        }
    }
}

#[inline(always)]
fn sd_match_mask(seq: &[u8], pos: usize) -> usize {
    let b0 = usize::from(seq[pos] == PA);
    let b1 = usize::from(seq[pos + 1] == PG) << 1;
    let b2 = usize::from(seq[pos + 2] == PG) << 2;
    let b3 = usize::from(seq[pos + 3] == PA) << 3;
    let b4 = usize::from(seq[pos + 4] == PG) << 4;
    let b5 = usize::from(seq[pos + 5] == PG) << 5;
    b0 | b1 | b2 | b3 | b4 | b5
}

#[inline]
fn sd_match_mask_signed(seq: &[u8], pos: i32) -> usize {
    let mut mask = 0usize;
    for k in 0..6i32 {
        let idx = pos + k;
        if idx >= 0 {
            let expected = if k % 3 == 0 { PA } else { PG };
            if seq[idx as usize] == expected {
                mask |= 1 << (k as usize);
            }
        }
    }
    mask
}

fn rbs_score(
    pseq: &[u8],
    prseq: &[u8],
    slen: usize,
    nodes: &mut [Node],
    model: &ProdigalModel,
) {
    let slen_i = slen as i32;
    let exact_lut = &model.sd_exact_lut;
    let mm_lut = &model.sd_mm_lut;

    for n in nodes.iter_mut() {
        if n.ntype == NODE_STOP || n.edge {
            continue;
        }
        let mut r0 = 0u8;
        let mut r1 = 0u8;
        if n.strand == 1 {
            let start = n.ndx;
            let j_min = (start - 20).max(0);
            let j_max = start - 6;
            for j in j_min..=j_max {
                let d_idx = (start - j - 6) as usize;
                let mask = sd_match_mask(pseq, j as usize);
                let lut_idx = (d_idx << 6) | mask;
                let v0 = exact_lut[lut_idx];
                let v1 = mm_lut[lut_idx];
                if v0 > r0 {
                    r0 = v0;
                }
                if v1 > r1 {
                    r1 = v1;
                }
            }
        } else {
            let start = slen_i - 1 - n.ndx;
            let j_min = start - 20;
            let j_max = (start - 6).min(slen_i - 1);
            if j_min >= 0 {
                for j in j_min..=j_max {
                    let d_idx = (start - j - 6) as usize;
                    let mask = sd_match_mask(prseq, j as usize);
                    let lut_idx = (d_idx << 6) | mask;
                    let v0 = exact_lut[lut_idx];
                    let v1 = mm_lut[lut_idx];
                    if v0 > r0 {
                        r0 = v0;
                    }
                    if v1 > r1 {
                        r1 = v1;
                    }
                }
            } else {
                // Reverse-strand starts within 20 bp of the contig edge can still match
                // suffixes of AGGAGG (e.g. GGAG/GGAGG/GAG) starting at index 0 of `prseq`.
                for j in j_min..=j_max {
                    let d_idx = (start - j - 6) as usize;
                    let mask = sd_match_mask_signed(prseq, j);
                    let lut_idx = (d_idx << 6) | mask;
                    let v0 = exact_lut[lut_idx];
                    let v1 = mm_lut[lut_idx];
                    if v0 > r0 {
                        r0 = v0;
                    }
                    if v1 > r1 {
                        r1 = v1;
                    }
                }
            }
        }
        n.rbs[0] = r0;
        n.rbs[1] = r1;
    }
}

fn find_best_upstream_motif(
    model: &ProdigalModel,
    fwd_dc: &[u16],
    rev_dc: &[u16],
    slen: usize,
    n: &mut Node,
) {
    if n.ntype == NODE_STOP || n.edge {
        return;
    }
    let mw = match model.mot_wt.as_ref() {
        Some(m) => m,
        None => return,
    };
    let (dc, start) = if n.strand == 1 {
        (fwd_dc, n.ndx)
    } else {
        (rev_dc, slen as i32 - 1 - n.ndx)
    };

    let mut max_sc = -100.0f64;
    let mut max_spacer = 0u8;
    let mut max_len = 0u8;
    let mut max_ndx = 0u16;

    // Order matches Prodigal's `for (i = 3; i >= 0; i--)` (lengths 6, 5, 4, 3).
    let tables: [(&[f64], usize, u16, i32); 4] = [
        (&mw.len6, 4096, 0x0FFF, 3),
        (&mw.len5, 1024, 0x03FF, 2),
        (&mw.len4, 256, 0x00FF, 1),
        (&mw.len3, 64, 0x003F, 0),
    ];

    for &(tbl, width, mask, i) in &tables {
        let j_beg = start - 18 - i;
        let j_end = start - 6 - i;
        for j in j_beg..=j_end {
            if j < 0 {
                continue;
            }
            let spacer = (start - j - i - 3) as u8;
            let spacendx = if j <= start - 16 - i {
                3usize
            } else if j <= start - 14 - i {
                2usize
            } else if j >= start - 7 - i {
                1usize
            } else {
                0usize
            };
            let index = (dc[j as usize] & mask) as usize;
            let score = tbl[spacendx * width + index];
            if score > max_sc {
                max_sc = score;
                max_spacer = spacer;
                max_ndx = index as u16;
                max_len = (i + 3) as u8;
            }
        }
    }

    if max_sc == -4.0 || max_sc < model.no_mot + 0.69 {
        n.mot = MotifHit {
            ndx: 0,
            len: 0,
            spacer: 0,
            score: model.no_mot,
        };
    } else {
        n.mot = MotifHit {
            ndx: max_ndx,
            len: max_len,
            spacer: max_spacer,
            score: max_sc,
        };
    }
}

#[inline]
fn score_upstream_composition(wseq: &[u8], slen: usize, n: &mut Node, model: &ProdigalModel) {
    let start = if n.strand == 1 {
        n.ndx
    } else {
        slen as i32 - 1 - n.ndx
    };
    let mut uscore = 0.0f64;
    let mut count = 0usize;
    let factor = 0.4 * model.st_wt;
    for offset in 1..45i32 {
        if offset > 2 && offset < 15 {
            continue;
        }
        if start - offset < 0 {
            continue;
        }
        uscore += factor * model.ups_comp[count][wseq[(start - offset) as usize] as usize];
        count += 1;
    }
    n.uscore = uscore;
}

fn score_nodes(slen: usize, closed: bool, sc: &mut ContigScratch, model: &ProdigalModel) {
    let nn = sc.nodes.len();
    let slen_i = slen as i32;

    raw_coding_score(&sc.fwd_dc, &sc.rev_dc, slen, &mut sc.nodes, model);

    if model.uses_sd {
        rbs_score(&sc.pseq, &sc.prseq, slen, &mut sc.nodes, model);
    } else {
        for n in sc.nodes.iter_mut() {
            if n.ntype == NODE_STOP || n.edge {
                continue;
            }
            find_best_upstream_motif(model, &sc.fwd_dc, &sc.rev_dc, slen, n);
        }
    }

    let tt = model.trans_table;
    let st_wt = model.st_wt;
    let meta_pen_val = if slen < 3000 {
        META_PEN * (((3000 - slen_i) as f64) / 2700.0).max(0.0)
    } else {
        0.0
    };
    let min_meta_len = if slen < 3000 {
        (slen as f64).sqrt() * 5.0
    } else {
        0.0
    };

    for i in 0..nn {
        if sc.nodes[i].ntype == NODE_STOP {
            continue;
        }

        let mut edge_gene = 0.0f64;
        if sc.nodes[i].edge {
            edge_gene += 1.0;
        }
        let stop_is_missing = if sc.nodes[i].strand == 1 {
            !is_stop_codon(sc.fwd_dc[sc.nodes[i].stop_val as usize] & 0x3F, tt)
        } else {
            !is_stop_codon(
                sc.rev_dc[(slen_i - 1 - sc.nodes[i].stop_val) as usize] & 0x3F,
                tt,
            )
        };
        if stop_is_missing {
            edge_gene += 1.0;
        }

        if sc.nodes[i].edge {
            sc.nodes[i].tscore = EDGE_BONUS * st_wt / edge_gene;
            sc.nodes[i].uscore = 0.0;
            sc.nodes[i].rscore = 0.0;
        } else {
            sc.nodes[i].tscore = model.type_wt[sc.nodes[i].ntype as usize] * st_wt;

            let rbs1 = model.rbs_wt[sc.nodes[i].rbs[0] as usize];
            let rbs2 = model.rbs_wt[sc.nodes[i].rbs[1] as usize];
            let sd_score = rbs1.max(rbs2) * st_wt;
            if model.uses_sd {
                sc.nodes[i].rscore = sd_score;
            } else {
                let mut rs = st_wt * sc.nodes[i].mot.score;
                if rs < sd_score && model.no_mot > -0.5 {
                    rs = sd_score;
                }
                sc.nodes[i].rscore = rs;
            }

            if sc.nodes[i].strand == 1 {
                score_upstream_composition(&sc.pseq, slen, &mut sc.nodes[i], model);
            } else {
                score_upstream_composition(&sc.prseq, slen, &mut sc.nodes[i], model);
            }

            let ndx_i = sc.nodes[i].ndx;
            let stop_i = sc.nodes[i].stop_val;
            let strand_i = sc.nodes[i].strand;
            if !closed && ndx_i <= 2 && strand_i == 1 {
                sc.nodes[i].uscore += EDGE_UPS * st_wt;
            } else if !closed && ndx_i >= slen_i - 3 && strand_i == -1 {
                sc.nodes[i].uscore += EDGE_UPS * st_wt;
            } else if i < 500 && strand_i == 1 {
                for j in (0..i).rev() {
                    if sc.nodes[j].edge && sc.nodes[j].stop_val == stop_i {
                        sc.nodes[i].uscore += EDGE_UPS * st_wt;
                        break;
                    }
                }
            } else if i + 500 >= nn && strand_i == -1 {
                for j in (i + 1)..nn {
                    if sc.nodes[j].edge && sc.nodes[j].stop_val == stop_i {
                        sc.nodes[i].uscore += EDGE_UPS * st_wt;
                        break;
                    }
                }
            }
        }

        let n = &mut sc.nodes[i];
        if ((n.ndx <= 2 && n.strand == 1) || (n.ndx >= slen_i - 3 && n.strand == -1))
            && !n.edge
            && !closed
        {
            edge_gene += 1.0;
            n.edge = true;
            n.tscore = 0.0;
            n.uscore = EDGE_BONUS * st_wt / edge_gene;
            n.rscore = 0.0;
        }

        if !n.edge && edge_gene == 1.0 {
            n.uscore -= 0.5 * EDGE_BONUS * st_wt;
        }

        let dist = (n.ndx - n.stop_val).abs();
        if edge_gene == 0.0 && dist < 250 {
            let df = (dist as f32) as f64;
            let negf = 250.0 / df;
            let posf = df / 250.0;
            if n.rscore < 0.0 {
                n.rscore *= negf;
            }
            if n.uscore < 0.0 {
                n.uscore *= negf;
            }
            if n.tscore < 0.0 {
                n.tscore *= negf;
            }
            if n.rscore > 0.0 {
                n.rscore *= posf;
            }
            if n.uscore > 0.0 {
                n.uscore *= posf;
            }
            if n.tscore > 0.0 {
                n.tscore *= posf;
            }
        }

        // Matches Prodigal 2.6.3 `abs(nod[i].ndx - nod[i].stop_val < 120)`.
        let short_meta_cond = (n.ndx - n.stop_val) < 120;
        if slen < 3000 && edge_gene == 0.0 && (n.cscore < 5.0 || short_meta_cond) {
            n.cscore -= meta_pen_val;
        }

        n.sscore = n.tscore + n.rscore + n.uscore;

        if n.cscore < 0.0 {
            if edge_gene > 0.0 && !n.edge {
                if slen > 1500 {
                    n.sscore -= st_wt;
                } else {
                    n.sscore -= 10.31 - 0.004 * (slen_i as f64);
                }
            } else if slen < 3000 && n.edge {
                if (dist as f64) >= min_meta_len {
                    n.sscore = 0.0;
                    n.uscore = 0.0;
                }
            } else {
                n.sscore -= 0.5;
            }
        } else if n.cscore < 5.0 && short_meta_cond && n.sscore < 0.0 {
            n.sscore -= st_wt;
        }
    }
}

#[inline(always)]
fn intergenic_mod(n1: &Node, n2: &Node, st_wt: f64) -> f64 {
    let mut rval = 0.0f64;
    if (n1.strand == 1 && n2.strand == 1 && (n1.ndx + 2 == n2.ndx || n1.ndx - 1 == n2.ndx))
        || (n1.strand == -1 && n2.strand == -1 && (n1.ndx + 2 == n2.ndx || n1.ndx - 1 == n2.ndx))
    {
        if n1.strand == 1 && n2.rscore < 0.0 {
            rval -= n2.rscore;
        }
        if n1.strand == -1 && n1.rscore < 0.0 {
            rval -= n1.rscore;
        }
        if n1.strand == 1 && n2.uscore < 0.0 {
            rval -= n2.uscore;
        }
        if n1.strand == -1 && n1.uscore < 0.0 {
            rval -= n1.uscore;
        }
    }
    let dist = (n1.ndx - n2.ndx).abs();
    let ovlp = (n1.strand == 1 && n2.strand == 1 && n1.ndx + 2 >= n2.ndx)
        || (n1.strand == -1 && n2.strand == -1 && n1.ndx >= n2.ndx + 2);
    if dist > 3 * OPER_DIST || n1.strand != n2.strand {
        rval -= 0.15 * st_wt;
    } else if (dist <= OPER_DIST && !ovlp) || (dist as f64) < 0.25 * (OPER_DIST as f64) {
        rval += (2.0 - (dist as f64) / (OPER_DIST as f64)) * 0.15 * st_wt;
    }
    rval
}

fn record_overlapping_starts(nodes: &mut [Node], st_wt: f64) {
    let nn = nodes.len();
    for i in 0..nn {
        nodes[i].star_ptr = [-1, -1, -1];
        if nodes[i].ntype != NODE_STOP || nodes[i].edge {
            continue;
        }
        let ni = nodes[i];
        let mut star_ptr = [-1i32; 3];
        if ni.strand == 1 {
            let mut max_sc = -100.0f64;
            let mut j = (i as i32) + 3;
            while j >= 0 {
                let ju = j as usize;
                if ju < nn {
                    let nj = &nodes[ju];
                    if nj.ndx <= ni.ndx + 2 {
                        if nj.ndx + MAX_SAM_OVLP < ni.ndx {
                            break;
                        }
                        if nj.strand == 1 && nj.ntype != NODE_STOP && nj.stop_val > ni.ndx {
                            let val = nj.cscore + nj.sscore + intergenic_mod(&ni, nj, st_wt);
                            if val > max_sc {
                                star_ptr[(nj.ndx % 3) as usize] = j;
                                max_sc = val;
                            }
                        }
                    }
                }
                j -= 1;
            }
        } else {
            let mut max_sc = -100.0f64;
            let mut j = (i as i32) - 3;
            while j < nn as i32 {
                if j >= 0 {
                    let ju = j as usize;
                    let nj = &nodes[ju];
                    if nj.ndx >= ni.ndx - 2 {
                        if nj.ndx - MAX_SAM_OVLP > ni.ndx {
                            break;
                        }
                        if nj.strand == -1 && nj.ntype != NODE_STOP && nj.stop_val < ni.ndx {
                            let val = nj.cscore + nj.sscore + intergenic_mod(nj, &ni, st_wt);
                            if val > max_sc {
                                star_ptr[(nj.ndx % 3) as usize] = j;
                                max_sc = val;
                            }
                        }
                    }
                }
                j += 1;
            }
        }
        nodes[i].star_ptr = star_ptr;
    }
}

fn dprog(nodes: &mut [Node], st_wt: f64) -> i32 {
    let nn = nodes.len();
    if nn == 0 {
        return -1;
    }
    for n in nodes.iter_mut() {
        n.score = 0.0;
        n.traceb = -1;
        n.tracef = -1;
    }

    for i in 0..nn {
        let mut min = if i < MAX_NODE_DIST {
            0
        } else {
            i - MAX_NODE_DIST
        };
        let n2 = nodes[i];
        if ((n2.strand == -1 && n2.ntype != NODE_STOP && nodes[min].ndx >= n2.stop_val)
            || (n2.strand == 1 && n2.ntype == NODE_STOP && nodes[min].ndx >= n2.stop_val))
            && n2.ndx != n2.stop_val
        {
            min = 0;
        } else if min < MAX_NODE_DIST {
            min = 0;
        } else {
            min -= MAX_NODE_DIST;
        }

        let mut best_score = n2.score;
        let mut best_traceb = n2.traceb;
        let mut best_ov_mark = n2.ov_mark;

        // Hoist the 4-way dispatch on n2 outside the inner j loop.
        if n2.strand == 1 && n2.ntype != NODE_STOP {
            // 5'fwd: accepts 3'fwd->5'fwd and 5'rev->5'fwd.
            let right = n2.ndx;
            for j in min..i {
                let n1 = &nodes[j];
                if n1.strand == 1 {
                    if n1.ntype != NODE_STOP || n1.traceb == -1 {
                        continue;
                    }
                    if n1.ndx + 2 >= right {
                        continue;
                    }
                } else {
                    if n1.ntype == NODE_STOP || n1.traceb == -1 {
                        continue;
                    }
                    if n1.ndx >= right {
                        continue;
                    }
                }
                let cand = n1.score + intergenic_mod(n1, &n2, st_wt);
                if cand >= best_score {
                    best_score = cand;
                    best_traceb = j as i32;
                    best_ov_mark = -1;
                }
            }
        } else if n2.strand == 1 && n2.ntype == NODE_STOP {
            // 3'fwd: accepts 5'fwd->3'fwd and 3'fwd->3'fwd (operon overlap).
            let n2_mod = (n2.ndx % 3) as usize;
            let n2_stop = n2.stop_val;
            for j in min..i {
                let n1 = &nodes[j];
                if n1.strand != 1 {
                    continue;
                }
                if n1.ntype != NODE_STOP {
                    if n2_stop >= n1.ndx || (n1.ndx % 3) as usize != n2_mod {
                        continue;
                    }
                    let cand = n1.score + (n1.cscore + n1.sscore);
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = -1;
                    }
                } else {
                    if n1.traceb == -1 || n2_stop >= n1.ndx {
                        continue;
                    }
                    let sp = n1.star_ptr[n2_mod];
                    if sp == -1 {
                        continue;
                    }
                    let n3 = &nodes[sp as usize];
                    let cand = n1.score + (n3.cscore + n3.sscore + intergenic_mod(n1, n3, st_wt));
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = -1;
                    }
                }
            }
        } else if n2.strand == -1 && n2.ntype == NODE_STOP {
            // 3'rev: accepts 3'fwd->3'rev, 5'rev->3'rev, and 3'rev->3'rev.
            let right = n2.ndx - 2;
            for j in min..i {
                let n1 = &nodes[j];
                if n1.strand == 1 {
                    if n1.ntype != NODE_STOP || n1.traceb == -1 {
                        continue;
                    }
                    let left = n1.ndx + 2;
                    if left >= right {
                        continue;
                    }
                    let mut maxfr: i8 = -1;
                    let mut maxval = 0.0f64;
                    let n1_tb_ndx = nodes[n1.traceb as usize].ndx;
                    for fr in 0..3usize {
                        let sp = n2.star_ptr[fr];
                        if sp == -1 {
                            continue;
                        }
                        let n3 = &nodes[sp as usize];
                        let ovlp = left - n3.stop_val + 3;
                        if ovlp <= 0 || ovlp >= MAX_OPP_OVLP {
                            continue;
                        }
                        if ovlp >= n3.ndx - left {
                            continue;
                        }
                        if ovlp >= n3.stop_val - n1_tb_ndx - 2 {
                            continue;
                        }
                        let v = n3.cscore + n3.sscore + intergenic_mod(n3, &n2, st_wt);
                        if v > maxval {
                            maxfr = fr as i8;
                            maxval = v;
                        }
                    }
                    let score = if maxfr != -1 {
                        let n3 = &nodes[n2.star_ptr[maxfr as usize] as usize];
                        n3.cscore + n3.sscore + intergenic_mod(n3, &n2, st_wt)
                    } else {
                        intergenic_mod(n1, &n2, st_wt)
                    };
                    let cand = n1.score + score;
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = maxfr;
                    }
                } else if n1.ntype != NODE_STOP {
                    if n1.traceb == -1 || n1.ndx >= right {
                        continue;
                    }
                    let cand = n1.score + intergenic_mod(n1, &n2, st_wt);
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = -1;
                    }
                } else {
                    // 3'rev->3'rev
                    if n1.stop_val <= n2.ndx {
                        continue;
                    }
                    let sp = n2.star_ptr[(n1.ndx % 3) as usize];
                    if sp == -1 {
                        continue;
                    }
                    let n3 = &nodes[sp as usize];
                    let cand = n1.score + (n3.cscore + n3.sscore + intergenic_mod(n3, &n2, st_wt));
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = -1;
                    }
                }
            }
        } else {
            // 5'rev: accepts 3'rev->5'rev and 3'fwd->5'rev.
            let n2_mod = n2.ndx % 3;
            let n2_base = n2.cscore + n2.sscore;
            let opp_score = n2_base - 0.15 * st_wt;
            for j in min..i {
                let n1 = &nodes[j];
                if n1.ntype != NODE_STOP {
                    continue;
                }
                if n1.strand == -1 {
                    if n1.stop_val <= n2.ndx || n1.ndx % 3 != n2_mod {
                        continue;
                    }
                    let cand = n1.score + n2_base;
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = -1;
                    }
                } else {
                    // 3'fwd->5'rev opposite-strand 3' overlap.
                    if n1.traceb == -1 {
                        continue;
                    }
                    if n2.stop_val - 2 >= n1.ndx + 2 {
                        continue;
                    }
                    let ovlp = (n1.ndx + 2) - (n2.stop_val - 2) + 1;
                    if ovlp >= MAX_OPP_OVLP {
                        continue;
                    }
                    // Matches Prodigal 2.6.3 `dprog.c` lines 279 and 282 operator precedence.
                    if (n1.ndx + 2 - n2.stop_val - 2 + 1) >= (n2.ndx - n1.ndx + 3 + 1) {
                        continue;
                    }
                    let bnd = nodes[n1.traceb as usize].ndx;
                    if (n1.ndx + 2 - n2.stop_val - 2 + 1) >= (n2.stop_val - 3 - bnd + 1) {
                        continue;
                    }
                    let cand = n1.score + opp_score;
                    if cand >= best_score {
                        best_score = cand;
                        best_traceb = j as i32;
                        best_ov_mark = -1;
                    }
                }
            }
        }

        nodes[i].score = best_score;
        nodes[i].traceb = best_traceb;
        nodes[i].ov_mark = best_ov_mark;
    }

    let mut max_sc = -1.0f64;
    let mut max_ndx: i32 = -1;
    for i in (0..nn).rev() {
        if nodes[i].strand == 1 && nodes[i].ntype != NODE_STOP {
            continue;
        }
        if nodes[i].strand == -1 && nodes[i].ntype == NODE_STOP {
            continue;
        }
        if nodes[i].score > max_sc {
            max_sc = nodes[i].score;
            max_ndx = i as i32;
        }
    }
    if max_ndx == -1 {
        return -1;
    }

    // Pass 1: untangle triple overlaps (f-r-r).
    let mut path = max_ndx as usize;
    while nodes[path].traceb != -1 {
        let nxt = nodes[path].traceb as usize;
        if nodes[path].strand == -1
            && nodes[path].ntype == NODE_STOP
            && nodes[nxt].strand == 1
            && nodes[nxt].ntype == NODE_STOP
            && nodes[path].ov_mark != -1
            && nodes[path].ndx > nodes[nxt].ndx
        {
            let tmp = nodes[path].star_ptr[nodes[path].ov_mark as usize] as usize;
            let target_stop = nodes[tmp].stop_val;
            let mut k = tmp;
            while nodes[k].ndx != target_stop {
                k -= 1;
            }
            nodes[path].traceb = tmp as i32;
            nodes[tmp].traceb = k as i32;
            nodes[k].ov_mark = -1;
            nodes[k].traceb = nxt as i32;
        }
        path = nodes[path].traceb as usize;
    }

    // Pass 2: untangle simple overlaps.
    path = max_ndx as usize;
    while nodes[path].traceb != -1 {
        let nxt = nodes[path].traceb as usize;
        if nodes[path].strand == -1
            && nodes[path].ntype != NODE_STOP
            && nodes[nxt].strand == 1
            && nodes[nxt].ntype == NODE_STOP
        {
            let target_stop = nodes[path].stop_val;
            let mut k = path;
            while nodes[k].ndx != target_stop {
                k -= 1;
            }
            nodes[path].traceb = k as i32;
            nodes[k].traceb = nxt as i32;
        }
        if nodes[path].strand == 1
            && nodes[path].ntype == NODE_STOP
            && nodes[nxt].strand == 1
            && nodes[nxt].ntype == NODE_STOP
        {
            let sp = nodes[nxt].star_ptr[(nodes[path].ndx % 3) as usize];
            nodes[path].traceb = sp;
            nodes[sp as usize].traceb = nxt as i32;
        }
        if nodes[path].strand == -1
            && nodes[path].ntype == NODE_STOP
            && nodes[nxt].strand == -1
            && nodes[nxt].ntype == NODE_STOP
        {
            let sp = nodes[path].star_ptr[(nodes[nxt].ndx % 3) as usize];
            nodes[path].traceb = sp;
            nodes[sp as usize].traceb = nxt as i32;
        }
        path = nodes[path].traceb as usize;
    }

    // Record forward pointers.
    path = max_ndx as usize;
    while nodes[path].traceb != -1 {
        let prev = nodes[path].traceb as usize;
        nodes[prev].tracef = path as i32;
        path = prev;
    }

    if nodes[max_ndx as usize].traceb == -1 {
        -1
    } else {
        max_ndx
    }
}

fn eliminate_bad_genes(nodes: &mut [Node], dbeg: i32, st_wt: f64) {
    if dbeg == -1 {
        return;
    }
    let mut path = dbeg as usize;
    while nodes[path].traceb != -1 {
        path = nodes[path].traceb as usize;
    }
    while nodes[path].tracef != -1 {
        let next = nodes[path].tracef as usize;
        if nodes[path].strand == 1 && nodes[path].ntype == NODE_STOP {
            let igm = intergenic_mod(&nodes[path], &nodes[next], st_wt);
            nodes[next].sscore += igm;
        }
        if nodes[path].strand == -1 && nodes[path].ntype != NODE_STOP {
            let igm = intergenic_mod(&nodes[path], &nodes[next], st_wt);
            nodes[path].sscore += igm;
        }
        path = next;
    }

    path = dbeg as usize;
    while nodes[path].traceb != -1 {
        path = nodes[path].traceb as usize;
    }
    while nodes[path].tracef != -1 {
        let next = nodes[path].tracef as usize;
        if nodes[path].strand == 1
            && nodes[path].ntype != NODE_STOP
            && nodes[path].cscore + nodes[path].sscore < 0.0
        {
            nodes[path].elim = true;
            nodes[next].elim = true;
        }
        if nodes[path].strand == -1
            && nodes[path].ntype == NODE_STOP
            && nodes[next].cscore + nodes[next].sscore < 0.0
        {
            nodes[path].elim = true;
            nodes[next].elim = true;
        }
        path = next;
    }
}

fn add_genes(genes: &mut Vec<RawGene>, nodes: &[Node], dbeg: i32) {
    genes.clear();
    if dbeg == -1 {
        return;
    }
    let mut path = dbeg as usize;
    while nodes[path].traceb != -1 {
        path = nodes[path].traceb as usize;
    }

    let mut cur = RawGene::default();
    loop {
        if !nodes[path].elim {
            let n = &nodes[path];
            if n.strand == 1 && n.ntype != NODE_STOP {
                cur.begin = n.ndx + 1;
                cur.start_ndx = path;
            }
            if n.strand == -1 && n.ntype == NODE_STOP {
                cur.begin = n.ndx - 1;
                cur.stop_ndx = path;
            }
            if n.strand == 1 && n.ntype == NODE_STOP {
                cur.end = n.ndx + 3;
                cur.stop_ndx = path;
                genes.push(cur);
                cur = RawGene::default();
            }
            if n.strand == -1 && n.ntype != NODE_STOP {
                cur.end = n.ndx + 1;
                cur.start_ndx = path;
                genes.push(cur);
                cur = RawGene::default();
            }
            if genes.len() == MAX_GENES {
                return;
            }
        }
        if nodes[path].tracef == -1 {
            break;
        }
        path = nodes[path].tracef as usize;
    }
}

fn tweak_final_starts(genes: &mut [RawGene], nodes: &[Node], st_wt: f64) {
    let ng = genes.len();
    let nn = nodes.len();

    for i in 0..ng {
        let ndx = genes[i].start_ndx;
        let sc = nodes[ndx].sscore + nodes[ndx].cscore;
        let mut igm = 0.0f64;

        if i > 0 && nodes[ndx].strand == 1 && nodes[genes[i - 1].start_ndx].strand == 1 {
            igm = intergenic_mod(&nodes[genes[i - 1].stop_ndx], &nodes[ndx], st_wt);
        }
        if i > 0 && nodes[ndx].strand == 1 && nodes[genes[i - 1].start_ndx].strand == -1 {
            igm = intergenic_mod(&nodes[genes[i - 1].start_ndx], &nodes[ndx], st_wt);
        }
        if i + 1 < ng && nodes[ndx].strand == -1 && nodes[genes[i + 1].start_ndx].strand == 1 {
            igm = intergenic_mod(&nodes[ndx], &nodes[genes[i + 1].start_ndx], st_wt);
        }
        if i + 1 < ng && nodes[ndx].strand == -1 && nodes[genes[i + 1].start_ndx].strand == -1 {
            igm = intergenic_mod(&nodes[ndx], &nodes[genes[i + 1].stop_ndx], st_wt);
        }

        let mut maxndx: [i32; 2] = [-1, -1];
        let mut maxsc: [f64; 2] = [0.0, 0.0];
        let mut maxigm: [f64; 2] = [0.0, 0.0];

        let j_beg = ndx.saturating_sub(100);
        let j_end = (ndx + 100).min(nn);
        for j in j_beg..j_end {
            if j == ndx {
                continue;
            }
            if nodes[j].ntype == NODE_STOP || nodes[j].stop_val != nodes[ndx].stop_val {
                continue;
            }
            let mut tigm = 0.0f64;
            if i > 0 && nodes[j].strand == 1 && nodes[genes[i - 1].start_ndx].strand == 1 {
                if nodes[genes[i - 1].stop_ndx].ndx - nodes[j].ndx > MAX_SAM_OVLP {
                    continue;
                }
                tigm = intergenic_mod(&nodes[genes[i - 1].stop_ndx], &nodes[j], st_wt);
            }
            if i > 0 && nodes[j].strand == 1 && nodes[genes[i - 1].start_ndx].strand == -1 {
                if nodes[genes[i - 1].start_ndx].ndx - nodes[j].ndx >= 0 {
                    continue;
                }
                tigm = intergenic_mod(&nodes[genes[i - 1].start_ndx], &nodes[j], st_wt);
            }
            if i + 1 < ng && nodes[j].strand == -1 && nodes[genes[i + 1].start_ndx].strand == 1 {
                if nodes[j].ndx - nodes[genes[i + 1].start_ndx].ndx >= 0 {
                    continue;
                }
                tigm = intergenic_mod(&nodes[j], &nodes[genes[i + 1].start_ndx], st_wt);
            }
            if i + 1 < ng && nodes[j].strand == -1 && nodes[genes[i + 1].start_ndx].strand == -1 {
                if nodes[j].ndx - nodes[genes[i + 1].stop_ndx].ndx > MAX_SAM_OVLP {
                    continue;
                }
                tigm = intergenic_mod(&nodes[j], &nodes[genes[i + 1].stop_ndx], st_wt);
            }

            let cand = nodes[j].cscore + nodes[j].sscore;
            if maxndx[0] == -1 {
                maxndx[0] = j as i32;
                maxsc[0] = cand;
                maxigm[0] = tigm;
            } else if cand + tigm > maxsc[0] {
                maxndx[1] = maxndx[0];
                maxsc[1] = maxsc[0];
                maxigm[1] = maxigm[0];
                maxndx[0] = j as i32;
                maxsc[0] = cand;
                maxigm[0] = tigm;
            } else if maxndx[1] == -1 || cand + tigm > maxsc[1] {
                maxndx[1] = j as i32;
                maxsc[1] = cand;
                maxigm[1] = tigm;
            }
        }

        for j in 0..2 {
            if maxndx[j] == -1 {
                continue;
            }
            let mndx = maxndx[j] as usize;
            let dist = (nodes[mndx].ndx - nodes[ndx].ndx).abs();
            if nodes[mndx].tscore < nodes[ndx].tscore
                && maxsc[j] - nodes[mndx].tscore >= sc - nodes[ndx].tscore + st_wt
                && nodes[mndx].rscore > nodes[ndx].rscore
                && nodes[mndx].uscore > nodes[ndx].uscore
                && nodes[mndx].cscore > nodes[ndx].cscore
                && dist > 15
            {
                maxsc[j] += nodes[ndx].tscore - nodes[mndx].tscore;
            } else if dist <= 15
                && nodes[mndx].rscore + nodes[mndx].tscore > nodes[ndx].rscore + nodes[ndx].tscore
                && !nodes[ndx].edge
                && !nodes[mndx].edge
            {
                if nodes[ndx].cscore > nodes[mndx].cscore {
                    maxsc[j] += nodes[ndx].cscore - nodes[mndx].cscore;
                }
                if nodes[ndx].uscore > nodes[mndx].uscore {
                    maxsc[j] += nodes[ndx].uscore - nodes[mndx].uscore;
                }
                if igm > maxigm[j] {
                    maxsc[j] += igm - maxigm[j];
                }
            } else {
                maxsc[j] = -1000.0;
            }
        }

        let mut best_slot: i32 = -1;
        for j in 0..2 {
            if maxndx[j] == -1 {
                continue;
            }
            if best_slot == -1 && maxsc[j] + maxigm[j] > sc + igm {
                best_slot = j as i32;
            } else if best_slot >= 0
                && maxsc[j] + maxigm[j] > maxsc[best_slot as usize] + maxigm[best_slot as usize]
            {
                best_slot = j as i32;
            }
        }

        if best_slot != -1 {
            let new_start = maxndx[best_slot as usize] as usize;
            genes[i].start_ndx = new_start;
            if nodes[new_start].strand == 1 {
                genes[i].begin = nodes[new_start].ndx + 1;
            } else {
                genes[i].end = nodes[new_start].ndx + 1;
            }
        }
    }
}

fn mer_text(len: u8, ndx: u16) -> String {
    const LETTERS: [u8; 4] = [b'A', b'G', b'C', b'T'];
    if len == 0 {
        return "None".to_string();
    }
    let mut s = String::with_capacity(len as usize);
    for i in 0..(len as usize) {
        let val = ((ndx >> (2 * i)) & 3) as usize;
        s.push(LETTERS[val] as char);
    }
    s
}

fn calculate_confidence(score: f64, st_wt: f64) -> f64 {
    let mut conf = if score / st_wt < 41.0 {
        let e = (score / st_wt).exp();
        (e / (e + 1.0)) * 100.0
    } else {
        99.99
    };
    if conf <= 50.0 {
        conf = 50.0;
    }
    conf
}

fn materialize_genes(
    contig_index: usize,
    raw_genes: &[RawGene],
    nodes: &[Node],
    model: &ProdigalModel,
) -> Vec<PredictedGene> {
    let code = if model.trans_table == 4 {
        GeneticCode::Code4
    } else {
        GeneticCode::Code11
    };
    let mut out = Vec::with_capacity(raw_genes.len());

    for (idx, rg) in raw_genes.iter().enumerate() {
        let sn = &nodes[rg.start_ndx];
        let en = &nodes[rg.stop_ndx];

        let partial_left = (sn.edge && sn.strand == 1) || (en.edge && sn.strand == -1);
        let partial_right = (en.edge && sn.strand == 1) || (sn.edge && sn.strand == -1);

        let start_type = if sn.edge {
            StartType::Edge
        } else {
            match sn.ntype {
                NODE_ATG => StartType::Atg,
                NODE_GTG => StartType::Gtg,
                _ => StartType::Ttg,
            }
        };

        let rbs1 = model.rbs_wt[sn.rbs[0] as usize] * model.st_wt;
        let rbs2 = model.rbs_wt[sn.rbs[1] as usize] * model.st_wt;
        let (rbs_motif, rbs_spacer): (Cow<'static, str>, Cow<'static, str>) = if model.uses_sd {
            let bin = if rbs1 > rbs2 { sn.rbs[0] } else { sn.rbs[1] } as usize;
            (Cow::Borrowed(SD_MOTIFS[bin]), Cow::Borrowed(SD_SPACERS[bin]))
        } else if model.no_mot > -0.5 && rbs1 > rbs2 && rbs1 > sn.mot.score * model.st_wt {
            let bin = sn.rbs[0] as usize;
            (Cow::Borrowed(SD_MOTIFS[bin]), Cow::Borrowed(SD_SPACERS[bin]))
        } else if model.no_mot > -0.5 && rbs2 >= rbs1 && rbs2 > sn.mot.score * model.st_wt {
            let bin = sn.rbs[1] as usize;
            (Cow::Borrowed(SD_MOTIFS[bin]), Cow::Borrowed(SD_SPACERS[bin]))
        } else if sn.mot.len == 0 {
            (Cow::Borrowed("None"), Cow::Borrowed("None"))
        } else {
            (
                Cow::Owned(mer_text(sn.mot.len, sn.mot.ndx)),
                Cow::Owned(format!("{}bp", sn.mot.spacer)),
            )
        };

        let total_score = sn.cscore + sn.sscore;
        let confidence = calculate_confidence(total_score, model.st_wt);

        out.push(PredictedGene {
            contig_index,
            gene_index: idx + 1,
            start: (rg.begin - 1) as usize,
            end: rg.end as usize,
            strand: sn.strand,
            partial_left,
            partial_right,
            start_type,
            rbs_motif,
            rbs_spacer,
            gc_content: sn.gc_cont,
            coding_score: sn.cscore,
            start_score: sn.sscore,
            rbs_score: sn.rscore,
            uscore: sn.uscore,
            type_score: sn.tscore,
            total_score,
            confidence,
            code,
        });
    }

    out
}

/// Call genes on a single contig using Prodigal 2.6.3 `-p meta` models.
/// When `trans_table_filter` is `None`, evaluates all 50 models matching the Prodigal GC window.
/// When `trans_table_filter` is `Some(tt)`, evaluates only models for translation table `tt`,
/// falling back to all models of table `tt` if none lie within the default GC window.
fn call_contig_prodigal_meta_filtered(
    contig: &Contig,
    models: &[ProdigalModel],
    trans_table_filter: Option<i32>,
    cfg: &CallConfig,
    sc: &mut ContigScratch,
) -> ContigResult {
    let fallback_model = match trans_table_filter {
        Some(tt) => models
            .iter()
            .find(|m| m.trans_table == tt)
            .unwrap_or(&models[0]),
        None => &models[0],
    };
    let fallback_code = if fallback_model.trans_table == 4 {
        GeneticCode::Code4
    } else {
        GeneticCode::Code11
    };
    let slen = contig.seq.len();
    if slen < 3 {
        return ContigResult {
            contig_index: contig.index,
            code: fallback_code,
            uses_sd: fallback_model.uses_sd,
            model_gc: Some(fallback_model.gc),
            dp_score: 0.0,
            genes: Vec::new(),
        };
    }

    prepare_sequence(contig, cfg.mask_n, sc);

    let gc = (contig.gc_count as f64) / (slen as f64);
    let low = (0.88495 * gc - 0.0102337).min(0.65);
    let high = (0.86596 * gc + 0.1131991).max(0.35);

    let enforce_gc_window = match trans_table_filter {
        None => true,
        Some(tt) => models
            .iter()
            .any(|m| m.trans_table == tt && m.gc >= low && m.gc <= high),
    };

    let mut max_score = -100.0f64;
    let mut best_model_idx: Option<usize> = None;
    let mut best_genes: Vec<PredictedGene> = Vec::new();
    let mut built_tt: i32 = -1;

    for (i, model) in models.iter().enumerate() {
        if let Some(tt) = trans_table_filter {
            if model.trans_table != tt {
                continue;
            }
        }
        if enforce_gc_window && (model.gc < low || model.gc > high) {
            continue;
        }
        if model.trans_table != built_tt {
            build_nodes(
                slen,
                cfg.closed_ends,
                model.trans_table,
                cfg.min_gene_bp,
                cfg.min_edge_gene_bp,
                sc,
            );
            built_tt = model.trans_table;
        }
        if sc.nodes.is_empty() {
            continue;
        }

        reset_node_scores(&mut sc.nodes);
        score_nodes(slen, cfg.closed_ends, sc, model);
        record_overlapping_starts(&mut sc.nodes, model.st_wt);
        let ipath = dprog(&mut sc.nodes, model.st_wt);
        if ipath >= 0 {
            let path_score = sc.nodes[ipath as usize].score;
            if path_score > max_score {
                max_score = path_score;
                best_model_idx = Some(i);
                eliminate_bad_genes(&mut sc.nodes, ipath, model.st_wt);
                add_genes(&mut sc.raw_genes, &sc.nodes, ipath);
                tweak_final_starts(&mut sc.raw_genes, &sc.nodes, model.st_wt);
                best_genes = materialize_genes(contig.index, &sc.raw_genes, &sc.nodes, model);
            }
        }
    }

    let selected_model = best_model_idx
        .map(|idx| &models[idx])
        .unwrap_or(fallback_model);
    let code = if selected_model.trans_table == 4 {
        GeneticCode::Code4
    } else {
        GeneticCode::Code11
    };
    let uses_sd = selected_model.uses_sd;
    let model_gc = Some(selected_model.gc);

    ContigResult {
        contig_index: contig.index,
        code,
        uses_sd,
        model_gc,
        dp_score: if best_model_idx.is_some() {
            max_score
        } else {
            0.0
        },
        genes: best_genes,
    }
}

fn call_all_prodigal_meta_inner(
    contigs: &[Contig],
    trans_table_filter: Option<i32>,
    cfg: &CallConfig,
) -> Vec<ContigResult> {
    let models = prodigal_meta_models();
    let n = contigs.len();
    if n == 0 {
        return Vec::new();
    }

    let n_threads = cfg.threads.max(1).min(n);
    if n_threads == 1 {
        let mut sc = ContigScratch::new();
        return contigs
            .iter()
            .map(|c| call_contig_prodigal_meta_filtered(c, models, trans_table_filter, cfg, &mut sc))
            .collect();
    }

    let next_idx = AtomicUsize::new(0);
    let mut per_thread: Vec<Vec<(usize, ContigResult)>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            handles.push(scope.spawn(move || {
                let mut sc = ContigScratch::new();
                let mut local = Vec::new();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n {
                        break;
                    }
                    let res = call_contig_prodigal_meta_filtered(
                        &contigs[idx],
                        models,
                        trans_table_filter,
                        cfg,
                        &mut sc,
                    );
                    local.push((idx, res));
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut slots: Vec<Option<ContigResult>> = (0..n).map(|_| None).collect();
    for local in per_thread.drain(..) {
        for (idx, res) in local {
            slots[idx] = Some(res);
        }
    }
    slots.into_iter().map(|o| o.unwrap()).collect()
}

/// Call genes across all contigs in parallel using Prodigal 2.6.3 `-p meta`,
/// preserving exact input contig order.
pub fn call_all_prodigal_meta(contigs: &[Contig], cfg: &CallConfig) -> Vec<ContigResult> {
    call_all_prodigal_meta_inner(contigs, None, cfg)
}

/// Call genes across all contigs in parallel using Prodigal 2.6.3 `-p meta` models
/// restricted to a specific translation table (`4` or `11`), preserving exact input contig order.
pub fn call_all_prodigal_meta_table(
    contigs: &[Contig],
    trans_table: i32,
    cfg: &CallConfig,
) -> Vec<ContigResult> {
    call_all_prodigal_meta_inner(contigs, Some(trans_table), cfg)
}
