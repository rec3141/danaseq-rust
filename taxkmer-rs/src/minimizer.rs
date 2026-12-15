//! Canonical DNA spaced-seed minimizer extraction (monotonic deque, O(1) amortized/base)
//! and 6-frame protein translation + amino-acid minimizer extraction.

use crate::hashtable::{mix64, CompactHashTable};
use crate::taxonomy::Taxonomy;

/// Default Kraken2-style XOR toggle mask preventing poly-A / low-complexity minimizer bias.
pub const DEFAULT_TOGGLE_MASK: u64 = 0xe37e_28c4_271b_5a2d;

#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DbMode {
    Dna = 0,
    Protein = 1,
}

impl DbMode {
    pub fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(DbMode::Dna),
            1 => Some(DbMode::Protein),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MinimizerConfig {
    pub mode: DbMode,
    pub k: u8,
    pub l: u8,
    pub spaces: u8,
    pub gcode: u8,
    pub spaced_mask: u64,
    pub toggle_mask: u64,
}

impl MinimizerConfig {
    pub fn dna(k: u8, l: u8, spaces: u8) -> Result<Self, String> {
        if l < 9 || l > 31 {
            return Err(format!("DNA minimizer length l={l} must be in 9..=31"));
        }
        if k < l || k > 63 {
            return Err(format!("DNA k-mer length k={k} must be in {l}..=63"));
        }
        if (spaces as usize) + 2 >= (l as usize) {
            return Err(format!("spaces={spaces} too large for l={l}"));
        }
        let spaced_mask = build_palindromic_spaced_mask(l, spaces);
        let toggle_mask = DEFAULT_TOGGLE_MASK & spaced_mask;
        Ok(Self {
            mode: DbMode::Dna,
            k,
            l,
            spaces,
            gcode: 11,
            spaced_mask,
            toggle_mask,
        })
    }

    pub fn protein(k: u8, l: u8, gcode: u8) -> Result<Self, String> {
        if l < 5 || l > 12 {
            return Err(format!("Protein minimizer length l={l} must be in 5..=12"));
        }
        if k < l || k > 31 {
            return Err(format!("Protein k-mer length k={k} must be in {l}..=31"));
        }
        if codon_table(gcode).is_none() {
            return Err(format!(
                "unsupported genetic code --gcode {gcode} (supported: 1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15, 16, 21, 25, 26, 29, 30)"
            ));
        }
        let bits = (l as u32) * 5;
        let spaced_mask = if bits == 64 { u64::MAX } else { (1u64 << bits) - 1 };
        let toggle_mask = DEFAULT_TOGGLE_MASK & spaced_mask;
        Ok(Self {
            mode: DbMode::Protein,
            k,
            l,
            spaces: 0,
            gcode,
            spaced_mask,
            toggle_mask,
        })
    }
}

/// Build a strand-palindromic 2-bit spaced-seed mask for `l` bases with `spaces`
/// masked interior positions.
///
/// Palindromic symmetry (`mask[i] == mask[l - 1 - i]`) guarantees exact reverse-complement
/// invariance: `rc(seq & mask) == rc(seq) & mask` even when SNPs fall at masked positions.
pub fn build_palindromic_spaced_mask(l: u8, spaces: u8) -> u64 {
    let l_usize = l as usize;
    let mut mask: u64 = (1u64 << (2 * l_usize)) - 1;
    let mut rem = spaces as usize;
    if rem == 0 {
        return mask;
    }

    // Never mask outer positions 0 or l - 1 so the seed span remains exactly l.
    let clear_pos = |pos: usize, m: &mut u64| {
        let bit_shift = 2 * (l_usize - 1 - pos);
        *m &= !(0b11u64 << bit_shift);
    };

    if l_usize % 2 == 1 && rem % 2 == 1 {
        clear_pos(l_usize / 2, &mut mask);
        rem -= 1;
    }
    let pairs = rem / 2;
    if pairs == 0 {
        return mask;
    }

    let half_max = (l_usize / 2) - 1; // strictly inside [1..=half_max]
    if half_max >= 1 {
        let start = if half_max >= pairs + 1 { 2 } else { 1 };
        let span = half_max.saturating_sub(start) + 1;
        for i in 0..pairs {
            let pos = if pairs == 1 {
                start + span / 2
            } else {
                start + (i * (span.saturating_sub(1))) / (pairs - 1)
            };
            let pos = pos.clamp(1, half_max);
            clear_pos(pos, &mut mask);
            clear_pos(l_usize - 1 - pos, &mut mask);
        }
    }
    mask
}

/// Lookup table mapping ASCII DNA bytes to 2-bit codes (A=0, C=1, G=2, T=3, other=4).
const DNA_ENC: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Lookup table mapping ASCII amino-acid bytes to 5-bit codes (0..20), invalid/stop -> 255.
const AA_ENC: [u8; 256] = {
    let mut t = [255u8; 256];
    let letters = b"ACDEFGHIKLMNPQRSTVWY";
    let mut i = 0;
    while i < 20 {
        let up = letters[i];
        let lo = up + 32;
        t[up as usize] = i as u8;
        t[lo as usize] = i as u8;
        i += 1;
    }
    t
};

/// Base genetic code translation table (64 codons indexed by `(b0<<4)|(b1<<2)|b2` with A=0,C=1,G=2,T=3).
/// Standard (table 1) and Bacterial/Archaeal (table 11) share identical amino-acid assignments.
const CODON_TO_AA: [u8; 64] = {
    // Codon order: AAA, AAC, AAG, AAT, ACA, ..., TTT
    const MAP: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    let mut t = [255u8; 64];
    let mut i = 0;
    while i < 64 {
        t[i] = AA_ENC[MAP[i] as usize];
        i += 1;
    }
    t
};

/// Build the 64-codon amino-acid translation table for an NCBI genetic code number.
/// Returns `None` for unsupported translation tables.
pub fn codon_table(gcode: u8) -> Option<[u8; 64]> {
    let mut t = CODON_TO_AA;
    // Codon index = (b0 << 4) | (b1 << 2) | b2 with A=0, C=1, G=2, T=3.
    const AAA: usize = 0;
    const AGA: usize = 8;
    const AGG: usize = 10;
    const ATA: usize = 12;
    const CTA: usize = 28;
    const CTC: usize = 29;
    const CTG: usize = 30;
    const CTT: usize = 31;
    const TAA: usize = 48;
    const TAG: usize = 50;
    const TGA: usize = 56;

    let aa = |c: u8| AA_ENC[c as usize];
    match gcode {
        1 | 11 => {}
        2 => {
            t[AGA] = 255;
            t[AGG] = 255;
            t[ATA] = aa(b'M');
            t[TGA] = aa(b'W');
        }
        3 => {
            t[ATA] = aa(b'M');
            t[CTA] = aa(b'T');
            t[CTC] = aa(b'T');
            t[CTG] = aa(b'T');
            t[CTT] = aa(b'T');
            t[TGA] = aa(b'W');
        }
        4 => {
            t[TGA] = aa(b'W');
        }
        5 => {
            t[AGA] = aa(b'S');
            t[AGG] = aa(b'S');
            t[ATA] = aa(b'M');
            t[TGA] = aa(b'W');
        }
        6 => {
            t[TAA] = aa(b'Q');
            t[TAG] = aa(b'Q');
        }
        9 => {
            t[AAA] = aa(b'N');
            t[AGA] = aa(b'S');
            t[AGG] = aa(b'S');
            t[TGA] = aa(b'W');
        }
        10 => {
            t[TGA] = aa(b'C');
        }
        12 => {
            t[CTG] = aa(b'S');
        }
        13 => {
            t[AGA] = aa(b'G');
            t[AGG] = aa(b'G');
            t[ATA] = aa(b'M');
            t[TGA] = aa(b'W');
        }
        14 => {
            t[AAA] = aa(b'N');
            t[AGA] = aa(b'S');
            t[AGG] = aa(b'S');
            t[TAA] = aa(b'Y');
            t[TGA] = aa(b'W');
        }
        15 => {
            t[TAG] = aa(b'Q');
        }
        16 => {
            t[TAG] = aa(b'L');
        }
        21 => {
            t[AAA] = aa(b'N');
            t[AGA] = aa(b'S');
            t[AGG] = aa(b'S');
            t[ATA] = aa(b'M');
            t[TGA] = aa(b'W');
        }
        25 => {
            t[TGA] = aa(b'G');
        }
        26 => {
            t[CTG] = aa(b'A');
        }
        29 => {
            t[TAA] = aa(b'Y');
            t[TAG] = aa(b'Y');
        }
        30 => {
            t[TAA] = aa(b'E');
            t[TAG] = aa(b'E');
        }
        _ => return None,
    }
    Some(t)
}

#[derive(Clone, Copy, Default)]
struct DequeEntry {
    idx: usize,
    order: u64,
    canon: u64,
}

/// Reusable ring-buffer monotonic deque and scratch buffers (zero heap allocation per read).
pub struct MinimizerScratch {
    ring: Vec<DequeEntry>,
    ring_mask: usize,
    head: usize,
    tail: usize,
    aa_buf: Vec<u8>,
}

impl MinimizerScratch {
    pub fn new(window_size: usize) -> Self {
        let cap = (window_size + 2).max(16).next_power_of_two();
        Self {
            ring: vec![DequeEntry::default(); cap],
            ring_mask: cap - 1,
            head: 0,
            tail: 0,
            aa_buf: Vec::with_capacity(1024),
        }
    }

    #[inline(always)]
    fn clear(&mut self) {
        self.head = 0;
        self.tail = 0;
    }

    #[inline(always)]
    fn ensure_window(&mut self, window_size: usize) {
        if self.ring.len() < window_size + 2 {
            let cap = (window_size + 2).next_power_of_two();
            self.ring.resize(cap, DequeEntry::default());
            self.ring_mask = cap - 1;
        }
        self.clear();
    }

    #[inline(always)]
    fn push_and_min(&mut self, idx: usize, order: u64, canon: u64, window: usize) -> u64 {
        let mask = self.ring_mask;
        while self.head != self.tail {
            let back_pos = self.tail.wrapping_sub(1) & mask;
            if self.ring[back_pos].order > order {
                self.tail = back_pos;
            } else {
                break;
            }
        }
        self.ring[self.tail] = DequeEntry { idx, order, canon };
        self.tail = (self.tail + 1) & mask;
        while self.head != self.tail && self.ring[self.head].idx + window <= idx {
            self.head = (self.head + 1) & mask;
        }
        self.ring[self.head].canon
    }
}

/// Extract distinct consecutive canonical spaced DNA minimizer hashes during `build`.
/// Adjacent k-mers that share the same minimizer emit only once.
pub fn for_each_dna_minimizer_hash<F: FnMut(u64)>(
    seq: &[u8],
    cfg: &MinimizerConfig,
    scratch: &mut MinimizerScratch,
    mut emit: F,
) {
    let k = cfg.k as usize;
    let l = cfg.l as usize;
    if seq.len() < k {
        return;
    }
    let window = k - l + 1;
    let l_mask: u64 = (1u64 << (2 * l)) - 1;
    let rev_shift = 2 * (l - 1);
    let spaced_mask = cfg.spaced_mask;
    let toggle_mask = cfg.toggle_mask;

    scratch.ensure_window(window);
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;
    let mut has_prev = false;
    let mut prev_min: u64 = 0;

    for (pos, &ch) in seq.iter().enumerate() {
        let b = DNA_ENC[ch as usize];
        if b > 3 {
            valid_run = 0;
            fwd = 0;
            rev = 0;
            scratch.clear();
            has_prev = false;
            continue;
        }
        let b64 = b as u64;
        fwd = ((fwd << 2) | b64) & l_mask;
        rev = (rev >> 2) | ((b64 ^ 3) << rev_shift);
        valid_run += 1;

        if valid_run >= l {
            let fm = fwd & spaced_mask;
            let rm = rev & spaced_mask;
            let canon = if fm < rm { fm } else { rm };
            let order = canon ^ toggle_mask;
            let win_min = scratch.push_and_min(pos, order, canon, window);
            if valid_run >= k && (!has_prev || win_min != prev_min) {
                has_prev = true;
                prev_min = win_min;
                emit(mix64(win_min));
            }
        }
    }
}

/// Extract distinct consecutive amino-acid minimizer hashes from a protein sequence during `build`.
pub fn for_each_aa_minimizer_hash<F: FnMut(u64)>(
    aa_seq: &[u8],
    cfg: &MinimizerConfig,
    scratch: &mut MinimizerScratch,
    mut emit: F,
) {
    let k = cfg.k as usize;
    let l = cfg.l as usize;
    if aa_seq.len() < k {
        return;
    }
    let window = k - l + 1;
    let l_mask: u64 = cfg.spaced_mask;
    let toggle_mask = cfg.toggle_mask;

    scratch.ensure_window(window);
    let mut kmer: u64 = 0;
    let mut valid_run: usize = 0;
    let mut has_prev = false;
    let mut prev_min: u64 = 0;

    for (pos, &ch) in aa_seq.iter().enumerate() {
        let aa = AA_ENC[ch as usize];
        if aa >= 20 {
            valid_run = 0;
            kmer = 0;
            scratch.clear();
            has_prev = false;
            continue;
        }
        kmer = ((kmer << 5) | (aa as u64)) & l_mask;
        valid_run += 1;

        if valid_run >= l {
            let order = kmer ^ toggle_mask;
            let win_min = scratch.push_and_min(pos, order, kmer, window);
            if valid_run >= k && (!has_prev || win_min != prev_min) {
                has_prev = true;
                prev_min = win_min;
                emit(mix64(win_min));
            }
        }
    }
}

/// Translate a DNA sequence in all 6 reading frames (3 forward, 3 reverse-complement)
/// and emit amino-acid minimizer hashes for each frame.
pub fn for_each_dna6_protein_hash<F: FnMut(u64)>(
    dna: &[u8],
    cfg: &MinimizerConfig,
    scratch: &mut MinimizerScratch,
    mut emit: F,
) {
    let min_nt = (cfg.k as usize) * 3;
    if dna.len() < min_nt {
        return;
    }
    let ctable = codon_table(cfg.gcode).unwrap_or(CODON_TO_AA);
    let mut aa_buf = Vec::with_capacity(dna.len() / 3 + 1);
    for strand in 0..2 {
        for frame in 0..3 {
            translate_frame_into(dna, strand == 1, frame, &ctable, &mut aa_buf);
            for_each_aa_minimizer_hash_codes(&aa_buf, cfg, scratch, &mut emit);
        }
    }
}

fn translate_frame_into(
    dna: &[u8],
    reverse: bool,
    frame: usize,
    ctable: &[u8; 64],
    out: &mut Vec<u8>,
) {
    out.clear();
    let n = dna.len();
    if n < frame + 3 {
        return;
    }
    let codons = (n - frame) / 3;
    out.reserve(codons);
    if !reverse {
        let mut i = frame;
        while i + 2 < n {
            let b0 = DNA_ENC[dna[i] as usize];
            let b1 = DNA_ENC[dna[i + 1] as usize];
            let b2 = DNA_ENC[dna[i + 2] as usize];
            if b0 < 4 && b1 < 4 && b2 < 4 {
                out.push(ctable[((b0 as usize) << 4) | ((b1 as usize) << 2) | (b2 as usize)]);
            } else {
                out.push(255);
            }
            i += 3;
        }
    } else {
        let mut i = n - frame;
        while i >= 3 {
            let b0 = DNA_ENC[dna[i - 1] as usize];
            let b1 = DNA_ENC[dna[i - 2] as usize];
            let b2 = DNA_ENC[dna[i - 3] as usize];
            if b0 < 4 && b1 < 4 && b2 < 4 {
                let c0 = (b0 ^ 3) as usize;
                let c1 = (b1 ^ 3) as usize;
                let c2 = (b2 ^ 3) as usize;
                out.push(ctable[(c0 << 4) | (c1 << 2) | c2]);
            } else {
                out.push(255);
            }
            i -= 3;
        }
    }
}

fn for_each_aa_minimizer_hash_codes<F: FnMut(u64)>(
    aa_codes: &[u8],
    cfg: &MinimizerConfig,
    scratch: &mut MinimizerScratch,
    emit: &mut F,
) {
    let k = cfg.k as usize;
    let l = cfg.l as usize;
    if aa_codes.len() < k {
        return;
    }
    let window = k - l + 1;
    let l_mask: u64 = cfg.spaced_mask;
    let toggle_mask = cfg.toggle_mask;

    scratch.ensure_window(window);
    let mut kmer: u64 = 0;
    let mut valid_run: usize = 0;
    let mut has_prev = false;
    let mut prev_min: u64 = 0;

    for (pos, &aa) in aa_codes.iter().enumerate() {
        if aa >= 20 {
            valid_run = 0;
            kmer = 0;
            scratch.clear();
            has_prev = false;
            continue;
        }
        kmer = ((kmer << 5) | (aa as u64)) & l_mask;
        valid_run += 1;

        if valid_run >= l {
            let order = kmer ^ toggle_mask;
            let win_min = scratch.push_and_min(pos, order, kmer, window);
            if valid_run >= k && (!has_prev || win_min != prev_min) {
                has_prev = true;
                prev_min = win_min;
                emit(mix64(win_min));
            }
        }
    }
}

/// RLE token for Kraken2 k-mer hit string (`A` for ambiguous, or external taxid).
#[derive(Clone, Copy, PartialEq, Eq)]
enum RleToken {
    Ambig,
    Taxid(u32),
}

struct RleEncoder<'a> {
    out: &'a mut String,
    cur: Option<(RleToken, u32)>,
    first: bool,
}

impl<'a> RleEncoder<'a> {
    fn new(out: &'a mut String) -> Self {
        Self {
            out,
            cur: None,
            first: true,
        }
    }

    #[inline(always)]
    fn push(&mut self, tok: RleToken) {
        match self.cur {
            Some((prev, count)) if prev == tok => {
                self.cur = Some((prev, count + 1));
            }
            Some((prev, count)) => {
                self.flush_pair(prev, count);
                self.cur = Some((tok, 1));
            }
            None => {
                self.cur = Some((tok, 1));
            }
        }
    }

    #[inline(always)]
    fn flush_pair(&mut self, tok: RleToken, count: u32) {
        use std::fmt::Write;
        if !self.first {
            self.out.push(' ');
        }
        self.first = false;
        match tok {
            RleToken::Ambig => {
                let _ = write!(self.out, "A:{count}");
            }
            RleToken::Taxid(tid) => {
                let _ = write!(self.out, "{tid}:{count}");
            }
        }
    }

    fn finish(mut self) {
        if let Some((tok, count)) = self.cur.take() {
            self.flush_pair(tok, count);
        } else if self.first {
            self.out.push_str("0:0");
        }
    }
}

#[derive(Clone, Copy, Default)]
pub struct SeqScanStats {
    pub total_kmers: u32,
    pub hit_groups: u32,
}

/// Scan a DNA sequence against `table`, accumulating dense `node_id -> count` hits
/// into `hit_map` and writing the Kraken2 RLE k-mer hit string to `rle_out` when `emit_rle` is true.
pub fn scan_dna_sequence(
    seq: &[u8],
    cfg: &MinimizerConfig,
    table: &CompactHashTable,
    tax: &Taxonomy,
    scratch: &mut MinimizerScratch,
    hit_map: &mut std::collections::HashMap<u32, u32>,
    rle_out: &mut String,
    emit_rle: bool,
) -> SeqScanStats {
    let k = cfg.k as usize;
    let l = cfg.l as usize;
    if seq.len() < k {
        if emit_rle {
            rle_out.push_str("0:0");
        }
        return SeqScanStats::default();
    }

    let window = k - l + 1;
    let l_mask: u64 = (1u64 << (2 * l)) - 1;
    let rev_shift = 2 * (l - 1);
    let spaced_mask = cfg.spaced_mask;
    let toggle_mask = cfg.toggle_mask;

    scratch.ensure_window(window);
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;

    let mut has_prev_min = false;
    let mut prev_min: u64 = 0;
    let mut prev_dense: u32 = 0;
    let mut prev_ext: u32 = 0;
    let mut run_dense: u32 = 0;
    let mut run_count: u32 = 0;

    let mut total_kmers: u32 = 0;
    let mut hit_groups: u32 = 0;
    let mut rle = RleEncoder::new(rle_out);

    for (pos, &ch) in seq.iter().enumerate() {
        let b = DNA_ENC[ch as usize];
        if b > 3 {
            valid_run = 0;
            fwd = 0;
            rev = 0;
            scratch.clear();
            has_prev_min = false;
            if pos >= k - 1 {
                total_kmers += 1;
                if emit_rle {
                    rle.push(RleToken::Ambig);
                }
            }
            continue;
        }

        let b64 = b as u64;
        fwd = ((fwd << 2) | b64) & l_mask;
        rev = (rev >> 2) | ((b64 ^ 3) << rev_shift);
        valid_run += 1;

        if valid_run >= l {
            let fm = fwd & spaced_mask;
            let rm = rev & spaced_mask;
            let canon = if fm < rm { fm } else { rm };
            let order = canon ^ toggle_mask;
            let win_min = scratch.push_and_min(pos, order, canon, window);

            if pos >= k - 1 {
                total_kmers += 1;
                if valid_run >= k {
                    if !has_prev_min || win_min != prev_min {
                        has_prev_min = true;
                        prev_min = win_min;
                        prev_dense = table.lookup(mix64(win_min));
                        prev_ext = if prev_dense != 0 {
                            hit_groups += 1;
                            tax.ext_of(prev_dense)
                        } else {
                            0
                        };
                    }
                    if prev_dense != 0 {
                        if prev_dense == run_dense {
                            run_count += 1;
                        } else {
                            if run_count > 0 {
                                *hit_map.entry(run_dense).or_insert(0) += run_count;
                            }
                            run_dense = prev_dense;
                            run_count = 1;
                        }
                    }
                    if emit_rle {
                        rle.push(RleToken::Taxid(prev_ext));
                    }
                } else if emit_rle {
                    rle.push(RleToken::Ambig);
                }
            }
        } else if pos >= k - 1 {
            total_kmers += 1;
            if emit_rle {
                rle.push(RleToken::Ambig);
            }
        }
    }

    if run_count > 0 {
        *hit_map.entry(run_dense).or_insert(0) += run_count;
    }

    if emit_rle {
        rle.finish();
    }
    SeqScanStats {
        total_kmers,
        hit_groups,
    }
}

/// Scan a DNA sequence in all 6 translated reading frames against a Protein-mode `.tkdb`.
pub fn scan_dna6_protein_sequence(
    dna: &[u8],
    cfg: &MinimizerConfig,
    table: &CompactHashTable,
    tax: &Taxonomy,
    scratch: &mut MinimizerScratch,
    hit_map: &mut std::collections::HashMap<u32, u32>,
    rle_out: &mut String,
    emit_rle: bool,
) -> SeqScanStats {
    let k = cfg.k as usize;
    let l = cfg.l as usize;
    let min_nt = k * 3;
    if dna.len() < min_nt {
        if emit_rle {
            rle_out.push_str("0:0");
        }
        return SeqScanStats::default();
    }

    let window = k - l + 1;
    let l_mask = cfg.spaced_mask;
    let toggle_mask = cfg.toggle_mask;
    let mut total_kmers: u32 = 0;
    let mut hit_groups: u32 = 0;
    let mut rle = RleEncoder::new(rle_out);

    let ctable = codon_table(cfg.gcode).unwrap_or(CODON_TO_AA);
    let mut aa_buf = std::mem::take(&mut scratch.aa_buf);
    for strand in 0..2 {
        for frame in 0..3 {
            translate_frame_into(dna, strand == 1, frame, &ctable, &mut aa_buf);
            if aa_buf.len() < k {
                continue;
            }
            scratch.ensure_window(window);
            let mut kmer: u64 = 0;
            let mut valid_run: usize = 0;
            let mut has_prev_min = false;
            let mut prev_min: u64 = 0;
            let mut prev_dense: u32 = 0;
            let mut prev_ext: u32 = 0;

            for (pos, &aa) in aa_buf.iter().enumerate() {
                if aa >= 20 {
                    valid_run = 0;
                    kmer = 0;
                    scratch.clear();
                    has_prev_min = false;
                    continue;
                }
                kmer = ((kmer << 5) | (aa as u64)) & l_mask;
                valid_run += 1;
                if valid_run >= l {
                    let order = kmer ^ toggle_mask;
                    let win_min = scratch.push_and_min(pos, order, kmer, window);
                    if valid_run >= k {
                        total_kmers += 1;
                        if !has_prev_min || win_min != prev_min {
                            has_prev_min = true;
                            prev_min = win_min;
                            prev_dense = table.lookup(mix64(win_min));
                            prev_ext = if prev_dense != 0 {
                                hit_groups += 1;
                                tax.ext_of(prev_dense)
                            } else {
                                0
                            };
                        }
                        if prev_dense != 0 {
                            *hit_map.entry(prev_dense).or_insert(0) += 1;
                        }
                        if emit_rle {
                            rle.push(RleToken::Taxid(prev_ext));
                        }
                    }
                }
            }
        }
    }
    scratch.aa_buf = aa_buf;

    if emit_rle {
        rle.finish();
    }
    SeqScanStats {
        total_kmers,
        hit_groups,
    }
}

/// Scan an amino-acid sequence directly against a Protein-mode `.tkdb`.
pub fn scan_aa_sequence(
    aa_seq: &[u8],
    cfg: &MinimizerConfig,
    table: &CompactHashTable,
    tax: &Taxonomy,
    scratch: &mut MinimizerScratch,
    hit_map: &mut std::collections::HashMap<u32, u32>,
    rle_out: &mut String,
    emit_rle: bool,
) -> SeqScanStats {
    let k = cfg.k as usize;
    let l = cfg.l as usize;
    if aa_seq.len() < k {
        if emit_rle {
            rle_out.push_str("0:0");
        }
        return SeqScanStats::default();
    }

    let window = k - l + 1;
    let l_mask = cfg.spaced_mask;
    let toggle_mask = cfg.toggle_mask;
    scratch.ensure_window(window);

    let mut kmer: u64 = 0;
    let mut valid_run: usize = 0;
    let mut has_prev_min = false;
    let mut prev_min: u64 = 0;
    let mut prev_dense: u32 = 0;
    let mut prev_ext: u32 = 0;
    let mut total_kmers: u32 = 0;
    let mut hit_groups: u32 = 0;
    let mut rle = RleEncoder::new(rle_out);

    for (pos, &ch) in aa_seq.iter().enumerate() {
        let aa = AA_ENC[ch as usize];
        if aa >= 20 {
            valid_run = 0;
            kmer = 0;
            scratch.clear();
            has_prev_min = false;
            if pos >= k - 1 {
                total_kmers += 1;
                if emit_rle {
                    rle.push(RleToken::Ambig);
                }
            }
            continue;
        }
        kmer = ((kmer << 5) | (aa as u64)) & l_mask;
        valid_run += 1;
        if valid_run >= l {
            let order = kmer ^ toggle_mask;
            let win_min = scratch.push_and_min(pos, order, kmer, window);
            if pos >= k - 1 {
                total_kmers += 1;
                if valid_run >= k {
                    if !has_prev_min || win_min != prev_min {
                        has_prev_min = true;
                        prev_min = win_min;
                        prev_dense = table.lookup(mix64(win_min));
                        prev_ext = if prev_dense != 0 {
                            hit_groups += 1;
                            tax.ext_of(prev_dense)
                        } else {
                            0
                        };
                    }
                    if prev_dense != 0 {
                        *hit_map.entry(prev_dense).or_insert(0) += 1;
                    }
                    if emit_rle {
                        rle.push(RleToken::Taxid(prev_ext));
                    }
                } else if emit_rle {
                    rle.push(RleToken::Ambig);
                }
            }
        } else if pos >= k - 1 {
            total_kmers += 1;
            if emit_rle {
                rle.push(RleToken::Ambig);
            }
        }
    }

    if emit_rle {
        rle.finish();
    }
    SeqScanStats {
        total_kmers,
        hit_groups,
    }
}
