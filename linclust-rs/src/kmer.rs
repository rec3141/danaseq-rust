//! Parallel lowest-hash k-mer extraction for Steinegger & Söding (2018) Linclust.
//! Supports Murphy-13 reduced k-mers / exact amino-acid 6-mers for proteins and
//! RC-invariant canonical odd 2-bit k-mers (13/15/21-mers) for nucleotides.

use crate::blosum::AA_TO_MURPHY13;
use crate::fasta::{SeqDb, SeqType};
use std::collections::HashSet;
use std::thread;

/// Compact 16-byte k-mer tuple emitted by Stage 1.
#[derive(Debug, Clone, Copy)]
#[repr(C)]
pub struct KmerEntry {
    pub hash: u64,
    pub seq_id: u32,
    /// Packed `(pos << 1) | strand` where `strand = 1` indicates canonical RC orientation.
    pub pos_strand: u32,
}

impl KmerEntry {
    #[inline(always)]
    pub fn pos(self) -> u32 {
        self.pos_strand >> 1
    }

    #[inline(always)]
    pub fn is_rev(self) -> bool {
        (self.pos_strand & 1) != 0
    }
}

/// K-mer alphabet and length scheme selected for a clustering pass.
#[derive(Debug, Clone, Copy)]
pub struct KmerScheme {
    pub seq_type: SeqType,
    pub k: usize,
    pub use_murphy13: bool,
    pub seed: u64,
    pub kmer_per_seq: usize,
    pub kmer_per_seq_scale: f64,
}

impl KmerScheme {
    /// Selects a k-mer scheme tuned to sequence type, identity threshold, and pass number.
    pub fn choose(
        seq_type: SeqType,
        min_seq_id: f64,
        kmer_per_seq: usize,
        kmer_per_seq_scale: f64,
        pass: usize,
    ) -> Self {
        let seed = if pass == 0 {
            0x9e37_79b9_7f4a_7c15
        } else {
            0x517c_c1b7_2722_0a95u64.wrapping_mul((pass as u64).wrapping_add(1))
        };
        let eff_m = if pass == 0 {
            kmer_per_seq.max(1)
        } else if min_seq_id < 0.65 && seq_type == SeqType::Protein {
            // Pass 2 drops from Murphy-13 7-mer to 6-mer, so keep m compact.
            kmer_per_seq.max(1)
        } else {
            ((kmer_per_seq * 5) / 4).max(kmer_per_seq + 4)
        };
        match seq_type {
            SeqType::Protein => {
                let (use_murphy13, k) = if min_seq_id >= 0.85 {
                    (true, 8)
                } else if min_seq_id >= 0.65 {
                    if pass == 0 { (true, 7) } else { (true, 6) }
                } else {
                    // Pass 1 uses Murphy-13 7-mer to collapse high/medium-id clusters cheaply;
                    // Pass 2 drops to Murphy-13 6-mer on surviving reps for 50%-id sensitivity.
                    if pass == 0 { (true, 7) } else { (true, 6) }
                };
                KmerScheme {
                    seq_type,
                    k,
                    use_murphy13,
                    seed,
                    kmer_per_seq: eff_m,
                    kmer_per_seq_scale,
                }
            }
            SeqType::Nucleotide => {
                // Odd k guarantees forward and reverse-complement k-mers are never equal.
                let k = if min_seq_id >= 0.90 {
                    21
                } else if min_seq_id >= 0.80 {
                    if pass == 0 { 15 } else { 13 }
                } else {
                    13
                };
                KmerScheme {
                    seq_type,
                    k,
                    use_murphy13: false,
                    seed,
                    kmer_per_seq: eff_m,
                    kmer_per_seq_scale,
                }
            }
        }
    }
}

/// Bijective SplitMix64 mixer: distinct 64-bit k-mer codes map to distinct hashes.
#[inline(always)]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    x
}

/// Fixed-capacity binary max-heap retaining the `cap` lowest-hash unique k-mers.
struct LowestKmerHeap {
    heap: Vec<(u64, u32)>,
    seen: HashSet<u64>,
    cap: usize,
}

impl LowestKmerHeap {
    fn new() -> Self {
        Self {
            heap: Vec::with_capacity(64),
            seen: HashSet::new(),
            cap: 0,
        }
    }

    #[inline]
    fn reset(&mut self, cap: usize) {
        self.heap.clear();
        if self.cap > 48 || cap > 48 {
            self.seen.clear();
        }
        self.cap = cap;
    }

    #[inline(always)]
    fn push(&mut self, h: u64, pos_strand: u32) {
        if self.cap == 0 {
            return;
        }
        if self.heap.len() == self.cap {
            if h >= self.heap[0].0 {
                return;
            }
            if self.cap <= 48 {
                for &(eh, _) in &self.heap {
                    if eh == h {
                        return;
                    }
                }
            } else if !self.seen.insert(h) {
                return;
            } else {
                self.seen.remove(&self.heap[0].0);
            }
            self.heap[0] = (h, pos_strand);
            self.sift_down(0);
        } else {
            if self.cap <= 48 {
                for &(eh, _) in &self.heap {
                    if eh == h {
                        return;
                    }
                }
            } else if !self.seen.insert(h) {
                return;
            }
            let idx = self.heap.len();
            self.heap.push((h, pos_strand));
            self.sift_up(idx);
        }
    }

    #[inline(always)]
    fn sift_up(&mut self, mut idx: usize) {
        while idx > 0 {
            let parent = (idx - 1) >> 1;
            if self.heap[idx].0 > self.heap[parent].0 {
                self.heap.swap(idx, parent);
                idx = parent;
            } else {
                break;
            }
        }
    }

    #[inline(always)]
    fn sift_down(&mut self, mut idx: usize) {
        let len = self.heap.len();
        loop {
            let left = (idx << 1) + 1;
            if left >= len {
                break;
            }
            let right = left + 1;
            let mut largest = left;
            if right < len && self.heap[right].0 > self.heap[left].0 {
                largest = right;
            }
            if self.heap[largest].0 > self.heap[idx].0 {
                self.heap.swap(idx, largest);
                idx = largest;
            } else {
                break;
            }
        }
    }

    #[inline]
    fn drain_into(&self, seq_id: u32, out: &mut Vec<KmerEntry>) {
        for &(hash, pos_strand) in &self.heap {
            out.push(KmerEntry {
                hash,
                seq_id,
                pos_strand,
            });
        }
    }
}

/// Extracts lowest-hash k-mer tuples for the requested `seq_ids` across `threads`.
pub fn extract_kmers(
    db: &SeqDb,
    seq_ids: &[u32],
    scheme: KmerScheme,
    threads: usize,
) -> Vec<KmerEntry> {
    if seq_ids.is_empty() {
        return Vec::new();
    }
    let n_threads = threads.max(1).min(seq_ids.len());
    let chunk_size = (seq_ids.len() + n_threads - 1) / n_threads;

    let chunks: Vec<Vec<KmerEntry>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for chunk in seq_ids.chunks(chunk_size) {
            handles.push(s.spawn(move || extract_chunk(db, chunk, scheme)));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let total: usize = chunks.iter().map(|c| c.len()).sum();
    let mut all = Vec::with_capacity(total);
    for mut c in chunks {
        all.append(&mut c);
    }
    all
}

fn extract_chunk(db: &SeqDb, seq_ids: &[u32], scheme: KmerScheme) -> Vec<KmerEntry> {
    let mut out = Vec::with_capacity(seq_ids.len() * scheme.kmer_per_seq.min(32));
    let mut heap = LowestKmerHeap::new();

    match scheme.seq_type {
        SeqType::Protein => {
            if scheme.use_murphy13 {
                extract_protein_murphy13(db, seq_ids, scheme, &mut heap, &mut out);
            } else {
                extract_protein_exact(db, seq_ids, scheme, &mut heap, &mut out);
            }
        }
        SeqType::Nucleotide => {
            extract_nucleotide_canonical(db, seq_ids, scheme, &mut heap, &mut out);
        }
    }
    out
}

#[inline]
fn target_m(seq_len: usize, scheme: KmerScheme) -> usize {
    let scaled = (seq_len as f64 * scheme.kmer_per_seq_scale) as usize;
    (scheme.kmer_per_seq + scaled).min(4096)
}

fn extract_protein_murphy13(
    db: &SeqDb,
    seq_ids: &[u32],
    scheme: KmerScheme,
    heap: &mut LowestKmerHeap,
    out: &mut Vec<KmerEntry>,
) {
    let k = scheme.k;
    let seed = scheme.seed;
    let base: u64 = 13;
    let mut high_pow: u64 = 1;
    for _ in 1..k {
        high_pow *= base;
    }
    // Precompute homopolymer codes (all k residues identical in Murphy-13).
    let mut homopol = [0u64; 13];
    for sym in 0..13u64 {
        let mut code = 0u64;
        for _ in 0..k {
            code = code * base + sym;
        }
        homopol[sym as usize] = code;
    }

    for &sid in seq_ids {
        let seq = db.enc_seq(sid as usize);
        if seq.len() < k {
            // Emit whole-sequence hash for ultra-short peptides so they remain clusterable.
            let mut code = 0xdead_beef_u64;
            for &b in seq {
                code = code.wrapping_mul(31).wrapping_add(b as u64 + 1);
            }
            out.push(KmerEntry {
                hash: mix64(code ^ seed),
                seq_id: sid,
                pos_strand: 0,
            });
            continue;
        }
        let m = target_m(seq.len(), scheme);
        heap.reset(m);

        let mut code: u64 = 0;
        let mut valid: usize = 0;
        for (i, &aa) in seq.iter().enumerate() {
            let r = AA_TO_MURPHY13[aa as usize];
            if r >= 13 {
                code = 0;
                valid = 0;
                continue;
            }
            if valid < k {
                code = code * base + r as u64;
                valid += 1;
                if valid == k {
                    if code != homopol[r as usize] {
                        let pos = (i + 1 - k) as u32;
                        heap.push(mix64(code ^ seed), pos << 1);
                    }
                }
            } else {
                let oldest = AA_TO_MURPHY13[seq[i - k] as usize] as u64;
                code = (code - oldest * high_pow) * base + r as u64;
                if code != homopol[r as usize] {
                    let pos = (i + 1 - k) as u32;
                    heap.push(mix64(code ^ seed), pos << 1);
                }
            }
        }
        heap.drain_into(sid, out);
    }
}

fn extract_protein_exact(
    db: &SeqDb,
    seq_ids: &[u32],
    scheme: KmerScheme,
    heap: &mut LowestKmerHeap,
    out: &mut Vec<KmerEntry>,
) {
    let k = scheme.k;
    let seed = scheme.seed;
    let base: u64 = 20;
    let mut high_pow: u64 = 1;
    for _ in 1..k {
        high_pow *= base;
    }
    let mut homopol = [0u64; 20];
    for sym in 0..20u64 {
        let mut code = 0u64;
        for _ in 0..k {
            code = code * base + sym;
        }
        homopol[sym as usize] = code;
    }

    for &sid in seq_ids {
        let seq = db.enc_seq(sid as usize);
        if seq.len() < k {
            continue;
        }
        let m = target_m(seq.len(), scheme);
        heap.reset(m);

        let mut code: u64 = 0;
        let mut valid: usize = 0;
        for (i, &aa) in seq.iter().enumerate() {
            if aa >= 20 {
                code = 0;
                valid = 0;
                continue;
            }
            if valid < k {
                code = code * base + aa as u64;
                valid += 1;
                if valid == k && code != homopol[aa as usize] {
                    let pos = (i + 1 - k) as u32;
                    heap.push(mix64(code ^ seed), pos << 1);
                }
            } else {
                let oldest = seq[i - k] as u64;
                code = (code - oldest * high_pow) * base + aa as u64;
                if code != homopol[aa as usize] {
                    let pos = (i + 1 - k) as u32;
                    heap.push(mix64(code ^ seed), pos << 1);
                }
            }
        }
        heap.drain_into(sid, out);
    }
}

fn extract_nucleotide_canonical(
    db: &SeqDb,
    seq_ids: &[u32],
    scheme: KmerScheme,
    heap: &mut LowestKmerHeap,
    out: &mut Vec<KmerEntry>,
) {
    let k = scheme.k;
    let seed = scheme.seed;
    let bits = 2 * k;
    let mask: u64 = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let rc_shift = 2 * (k - 1);

    // Homopolymer canonical codes (A^k = 0, C^k, G^k, T^k).
    let mut homopol = [0u64; 4];
    for sym in 0..4u64 {
        let mut c = 0u64;
        for _ in 0..k {
            c = (c << 2) | sym;
        }
        homopol[sym as usize] = c;
    }

    for &sid in seq_ids {
        let seq = db.enc_seq(sid as usize);
        if seq.len() < k {
            continue;
        }
        let m = target_m(seq.len(), scheme);
        heap.reset(m);

        let mut fwd: u64 = 0;
        let mut rev: u64 = 0;
        let mut valid: usize = 0;
        for (i, &b) in seq.iter().enumerate() {
            if b >= 4 {
                fwd = 0;
                rev = 0;
                valid = 0;
                continue;
            }
            let bu = b as u64;
            let cb = (3 - b) as u64;
            fwd = ((fwd << 2) | bu) & mask;
            rev = (rev >> 2) | (cb << rc_shift);
            valid += 1;
            if valid >= k {
                if fwd == homopol[b as usize] {
                    continue;
                }
                let is_rev = rev < fwd;
                let canon = if is_rev { rev } else { fwd };
                let pos = (i + 1 - k) as u32;
                heap.push(mix64(canon ^ seed), (pos << 1) | (is_rev as u32));
            }
        }
        heap.drain_into(sid, out);
    }
}
