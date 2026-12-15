//! Stage 3: Functional product annotation via optional protein reference DB
//! (exact hash + Murphy-11 spaced-seed + banded BLOSUM62 alignment) and optional
//! HMMER `--hmm-tblout` transfer (PFAM / TIGRFAM / COG / EC), plus standardized
//! Prokka/Bakta locus-tag assignment.

use std::collections::{BTreeSet, HashMap};
use std::io::{self, BufRead, BufReader, Read};

use crate::blosum::{
    bitscore, blosum62_score, encode_aa, evalue, ALPHABET_SIZE, GAP_EXTEND, GAP_OPEN,
};
use crate::cds::PredictedGene;
use crate::crispr::CrisprArray;
use crate::fasta::Contig;
use crate::rrna::RrnaCall;
use crate::trna::{TmrnaCall, TrnaCall};

/// Murphy-11 equivalence classes (`0..10`; `10` = invalid/masked) over the 24-letter BLOSUM62 alphabet.
const REDUCED_AA: [u8; ALPHABET_SIZE] = [
    3,  // A
    0,  // R -> {K,R}
    1,  // N -> {E,D,N,Q}
    1,  // D
    6,  // C
    1,  // Q
    1,  // E
    4,  // G
    9,  // H
    7,  // I -> {I,L,V,M}
    7,  // L
    0,  // K
    7,  // M
    8,  // F -> {F,Y,W}
    5,  // P
    2,  // S -> {S,T}
    2,  // T
    8,  // W
    8,  // Y
    7,  // V
    1,  // B
    1,  // Z
    10, // X
    10, // *
];

/// Complementary weight-8 Murphy-11 spaced seed shapes (span 11-12) for fast sensitive homology lookup.
const SEED_WEIGHT: usize = 8;
const SEED_SHAPES: [&[usize]; 3] = [
    &[0, 1, 2, 4, 6, 7, 9, 10],   // 11101011011 (span 11)
    &[0, 1, 3, 4, 7, 8, 9, 10],   // 11011001111 (span 11)
    &[0, 1, 2, 5, 6, 8, 9, 11],   // 111001101101 (span 12)
];
const SEED_SPANS: [usize; 3] = [11, 11, 12];

/// Parsed reference protein entry loaded from `--proteins <ref.faa>`.
#[derive(Clone, Debug)]
pub struct RefProtein {
    pub id: String,
    pub product: String,
    pub gene: Option<String>,
    pub ec: Option<String>,
    pub dbxref: Option<String>,
    pub seq_enc: Vec<u8>,
}

/// Search parameters for functional protein transfer.
#[derive(Clone, Copy, Debug)]
pub struct ProteinSearchConfig {
    pub min_identity_pct: f64,
    pub min_query_cov_pct: f64,
    pub min_bitscore: f64,
    pub max_evalue: f64,
    pub max_candidates: usize,
}

impl Default for ProteinSearchConfig {
    fn default() -> Self {
        Self {
            min_identity_pct: 30.0,
            min_query_cov_pct: 50.0,
            min_bitscore: 40.0,
            max_evalue: 1e-6,
            max_candidates: 24,
        }
    }
}

/// Functional transfer hit from `--proteins`.
#[derive(Clone, Debug)]
pub struct ProteinHit {
    pub ref_index: usize,
    pub identity_pct: f64,
    pub query_cov_pct: f64,
    pub subject_cov_pct: f64,
    pub bitscore: f64,
    pub evalue: f64,
    pub exact: bool,
}

/// Compact flat sorted spaced-seed posting `(seed_key, ref_idx, pos)` for one seed shape.
/// Eliminates millions of per-key heap `Vec` allocations.
#[derive(Clone, Copy)]
struct SeedPosting {
    key: u64,
    ref_idx: u32,
    pos: u16,
}

/// In-memory exact-hash + Murphy-11 spaced-seed protein reference index.
pub struct ProteinDb {
    pub entries: Vec<RefProtein>,
    pub total_residues: u64,
    /// FNV-1a 64-bit exact sequence hash -> candidate reference indices (instant exact transfer).
    exact_map: HashMap<u64, Vec<u32>>,
    /// Per-shape sorted flat posting table (`key` sorted ascending) + 16-bit prefix directory.
    seed_tables: [Vec<SeedPosting>; 3],
    seed_prefix: [Vec<u32>; 3],
}

const PREFIX_BITS: usize = 16;
const PREFIX_BUCKETS: usize = 1 << PREFIX_BITS;

#[inline(always)]
fn mix_seed_key(k: u64) -> u64 {
    let mut x = k.wrapping_mul(0x9e3779b97f4a7c15);
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x
}

impl ProteinDb {
    /// Load and index a protein FASTA file (`--proteins <ref.faa[.gz]>`).
    pub fn from_reader<R: Read>(reader: R) -> io::Result<Self> {
        let mut br = BufReader::with_capacity(256 * 1024, reader);
        let mut line = String::with_capacity(4096);
        let mut entries: Vec<RefProtein> = Vec::new();

        let mut cur_header: Option<String> = None;
        let mut cur_seq = Vec::new();

        loop {
            line.clear();
            let n = br.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(rest) = trimmed.strip_prefix('>') {
                if let Some(hdr) = cur_header.take() {
                    if !cur_seq.is_empty() {
                        entries.push(parse_ref_header(&hdr, std::mem::take(&mut cur_seq)));
                    }
                }
                cur_header = Some(rest.to_string());
                cur_seq.clear();
            } else if cur_header.is_some() {
                for &b in trimmed.as_bytes() {
                    if b == b'*' || b.is_ascii_whitespace() {
                        continue;
                    }
                    cur_seq.push(encode_aa(b));
                }
            }
        }
        if let Some(hdr) = cur_header {
            if !cur_seq.is_empty() {
                entries.push(parse_ref_header(&hdr, cur_seq));
            }
        }

        Ok(Self::build_index(entries))
    }

    fn build_index(entries: Vec<RefProtein>) -> Self {
        let total_residues: u64 = entries.iter().map(|e| e.seq_enc.len() as u64).sum();
        let mut exact_map: HashMap<u64, Vec<u32>> = HashMap::with_capacity(entries.len());
        let est_postings = total_residues as usize;
        let mut seed_tables: [Vec<SeedPosting>; 3] = [
            Vec::with_capacity(est_postings),
            Vec::with_capacity(est_postings),
            Vec::with_capacity(est_postings),
        ];

        let mut reduced = Vec::new();
        for (idx, entry) in entries.iter().enumerate() {
            let r_idx = idx as u32;
            let h = hash_seq(&entry.seq_enc);
            exact_map.entry(h).or_default().push(r_idx);

            reduced.clear();
            reduced.extend(entry.seq_enc.iter().map(|&aa| REDUCED_AA[aa as usize]));
            let rlen = reduced.len();
            let max_pos = rlen.min(u16::MAX as usize);

            for s in 0..3 {
                let span = SEED_SPANS[s];
                if max_pos < span {
                    continue;
                }
                let offsets = SEED_SHAPES[s];
                let table = &mut seed_tables[s];
                for pos in 0..=(max_pos - span) {
                    if let Some(raw_key) = extract_seed(&reduced, pos, offsets) {
                        table.push(SeedPosting {
                            key: mix_seed_key(raw_key),
                            ref_idx: r_idx,
                            pos: pos as u16,
                        });
                    }
                }
            }
        }

        // Sort each posting table by mixed key, cap over-abundant low-complexity seeds,
        // and build a 16-bit prefix offset directory for O(1) narrow-slice lookup.
        const MAX_POSTINGS_PER_SEED: usize = 64;
        let mut seed_prefix: [Vec<u32>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for s in 0..3 {
            let tbl = &mut seed_tables[s];
            tbl.sort_unstable_by_key(|p| p.key);
            // Compact in place capping runs of identical keys to `MAX_POSTINGS_PER_SEED`.
            let mut write = 0usize;
            let mut run_key = u64::MAX;
            let mut run_len = 0usize;
            for read in 0..tbl.len() {
                let p = tbl[read];
                if p.key != run_key {
                    run_key = p.key;
                    run_len = 1;
                    tbl[write] = p;
                    write += 1;
                } else if run_len < MAX_POSTINGS_PER_SEED {
                    run_len += 1;
                    tbl[write] = p;
                    write += 1;
                }
            }
            tbl.truncate(write);
            tbl.shrink_to_fit();

            let mut pfx = vec![0u32; PREFIX_BUCKETS + 1];
            for p in tbl.iter() {
                let b = (p.key >> (64 - PREFIX_BITS)) as usize;
                pfx[b + 1] += 1;
            }
            for b in 0..PREFIX_BUCKETS {
                pfx[b + 1] += pfx[b];
            }
            seed_prefix[s] = pfx;
        }

        Self {
            entries,
            total_residues,
            exact_map,
            seed_tables,
            seed_prefix,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    #[inline]
    fn lookup_seed(&self, shape: usize, raw_key: u64) -> &[SeedPosting] {
        let key = mix_seed_key(raw_key);
        let b = (key >> (64 - PREFIX_BITS)) as usize;
        let lo = self.seed_prefix[shape][b] as usize;
        let hi = self.seed_prefix[shape][b + 1] as usize;
        if lo == hi {
            return &[];
        }
        let slice = &self.seed_tables[shape][lo..hi];
        let start = slice.partition_point(|p| p.key < key);
        if start >= slice.len() || slice[start].key != key {
            return &[];
        }
        let mut end = start + 1;
        while end < slice.len() && slice[end].key == key {
            end += 1;
        }
        &slice[start..end]
    }

    /// Search a single encoded query protein (`0..24` BLOSUM62 indices) against the reference DB.
    pub fn search(&self, query_enc: &[u8], cfg: &ProteinSearchConfig) -> Option<ProteinHit> {
        let qlen = query_enc.len();
        if qlen < 15 || self.entries.is_empty() {
            return None;
        }

        // 1. Instant exact-sequence hash match.
        let qh = hash_seq(query_enc);
        if let Some(cands) = self.exact_map.get(&qh) {
            for &r_idx in cands {
                let target = &self.entries[r_idx as usize];
                if target.seq_enc == query_enc {
                    let raw: i32 = query_enc
                        .iter()
                        .map(|&a| blosum62_score(a, a))
                        .sum();
                    let bs = bitscore(raw);
                    let ev = evalue(raw, qlen, self.total_residues, self.entries.len() as u64);
                    return Some(ProteinHit {
                        ref_index: r_idx as usize,
                        identity_pct: 100.0,
                        query_cov_pct: 100.0,
                        subject_cov_pct: 100.0,
                        bitscore: bs,
                        evalue: ev,
                        exact: true,
                    });
                }
            }
        }

        // 2. Murphy-11 spaced-seed lookup with diagonal voting.
        let reduced: Vec<u8> = query_enc.iter().map(|&aa| REDUCED_AA[aa as usize]).collect();
        let mut counts: HashMap<u32, (u16, i32, u16, u16)> = HashMap::new();

        for s in 0..3 {
            let span = SEED_SPANS[s];
            if qlen < span {
                continue;
            }
            let offsets = SEED_SHAPES[s];
            for qpos in 0..=(qlen - span) {
                if let Some(key) = extract_seed(&reduced, qpos, offsets) {
                    let postings = self.lookup_seed(s, key);
                    for p in postings {
                        let diag = qpos as i32 - p.pos as i32;
                        counts
                            .entry(p.ref_idx)
                            .and_modify(|e| {
                                e.0 = e.0.saturating_add(1);
                            })
                            .or_insert((1, diag, qpos as u16, p.pos));
                    }
                }
            }
        }

        if counts.is_empty() {
            return None;
        }

        let min_seeds: u16 = if qlen < 45 { 1 } else { 2 };
        let mut cands: Vec<(u32, u16, i32, u16, u16)> = counts
            .into_iter()
            .filter(|&(_, (c, _, _, _))| c >= min_seeds)
            .map(|(r, (c, d, qp, tp))| (r, c, d, qp, tp))
            .collect();
        if cands.is_empty() {
            return None;
        }

        cands.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        cands.truncate(cfg.max_candidates);

        // 3. Banded BLOSUM62 Smith-Waterman alignment around seed diagonal for top candidates.
        let mut best: Option<ProteinHit> = None;
        for (r_idx, _nseeds, diag, _qp, _tp) in cands {
            let target = &self.entries[r_idx as usize];
            let tlen = target.seq_enc.len();
            // Quick length compatibility check when high query coverage is required.
            if (tlen as f64) * 100.0 < (qlen as f64) * cfg.min_query_cov_pct * 0.7 {
                continue;
            }
            let aln = banded_sw_align(query_enc, &target.seq_enc, diag, 24);
            if aln.raw_score <= 0 || aln.aligned_len == 0 {
                continue;
            }
            let bs = bitscore(aln.raw_score);
            if bs < cfg.min_bitscore {
                continue;
            }
            let ev = evalue(aln.raw_score, qlen, self.total_residues, self.entries.len() as u64);
            if ev > cfg.max_evalue {
                continue;
            }
            let ident = 100.0 * (aln.identical as f64) / (aln.aligned_len as f64);
            let qcov = 100.0 * (aln.q_span as f64) / (qlen as f64);
            let scov = 100.0 * (aln.t_span as f64) / (tlen.max(1) as f64);
            if ident < cfg.min_identity_pct || qcov < cfg.min_query_cov_pct {
                continue;
            }
            let hit = ProteinHit {
                ref_index: r_idx as usize,
                identity_pct: ident,
                query_cov_pct: qcov,
                subject_cov_pct: scov,
                bitscore: bs,
                evalue: ev,
                exact: false,
            };
            if best.as_ref().map_or(true, |b| hit.bitscore > b.bitscore) {
                best = Some(hit);
            }
        }
        best
    }
}

#[inline(always)]
fn hash_seq(seq: &[u8]) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for &b in seq {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

#[inline(always)]
fn extract_seed(reduced: &[u8], pos: usize, offsets: &[usize]) -> Option<u64> {
    let mut key = 0u64;
    for i in 0..SEED_WEIGHT {
        let c = reduced[pos + offsets[i]];
        if c >= 10 {
            return None;
        }
        key = key * 10 + c as u64;
    }
    Some(key)
}

struct BandedAlign {
    raw_score: i32,
    identical: usize,
    aligned_len: usize,
    q_span: usize,
    t_span: usize,
}

/// Banded affine-gap Smith-Waterman alignment centered around `center_diag = qpos - tpos`
/// with half-bandwidth `band`. Returns score, exact identity count, and alignment spans.
fn banded_sw_align(q: &[u8], t: &[u8], center_diag: i32, band: i32) -> BandedAlign {
    let qlen = q.len();
    let tlen = t.len();
    let w = (2 * band + 1) as usize;
    let neg_inf = i32::MIN / 4;

    // Store DP rows and traceback directions inside the band.
    // Traceback encoding per cell: 0=stop, 1=diag(match/sub), 2=up(gap in t), 3=left(gap in q).
    let mut h_prev = vec![0i32; w];
    let mut h_curr = vec![0i32; w];
    let mut e_prev = vec![neg_inf; w]; // gap in t (vertical)
    let mut e_curr = vec![neg_inf; w];
    let mut tb = vec![0u8; (qlen + 1) * w];

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        h_curr.fill(0);
        e_curr.fill(neg_inf);
        let j_center = i as i32 - center_diag;
        let j_lo = (j_center - band).max(1) as usize;
        let j_hi = (j_center + band).min(tlen as i32);
        if j_hi < j_lo as i32 {
            std::mem::swap(&mut h_prev, &mut h_curr);
            std::mem::swap(&mut e_prev, &mut e_curr);
            continue;
        }
        let j_hi = j_hi as usize;
        let qa = q[i - 1];
        let mut f_val = neg_inf; // gap in q (horizontal)
        let row_off = i * w;

        for j in j_lo..=j_hi {
            let col = (j as i32 - j_center + band) as usize;
            // Previous row diagonal `(i-1, j-1)` has the same `col`.
            let diag_h = h_prev[col];
            let sub = diag_h + blosum62_score(qa, t[j - 1]);

            // Vertical `(i-1, j)` corresponds to `col + 1` in `prev` (since `j_center` increased by 1).
            let up_e = if col + 1 < w {
                (h_prev[col + 1] - GAP_OPEN - GAP_EXTEND).max(e_prev[col + 1] - GAP_EXTEND)
            } else {
                neg_inf
            };
            e_curr[col] = up_e;

            // Horizontal `(i, j-1)` corresponds to `col - 1` in `curr`.
            f_val = if col > 0 {
                (h_curr[col - 1] - GAP_OPEN - GAP_EXTEND).max(f_val - GAP_EXTEND)
            } else {
                neg_inf
            };

            let mut best = 0i32;
            let mut dir = 0u8;
            if sub > best {
                best = sub;
                dir = 1;
            }
            if up_e > best {
                best = up_e;
                dir = 2;
            }
            if f_val > best {
                best = f_val;
                dir = 3;
            }
            h_curr[col] = best;
            tb[row_off + col] = dir;
            if best > best_score {
                best_score = best;
                best_i = i;
                best_j = j;
            }
        }
        std::mem::swap(&mut h_prev, &mut h_curr);
        std::mem::swap(&mut e_prev, &mut e_curr);
    }

    if best_score == 0 {
        return BandedAlign {
            raw_score: 0,
            identical: 0,
            aligned_len: 0,
            q_span: 0,
            t_span: 0,
        };
    }

    // Traceback from `(best_i, best_j)` until `dir == 0`.
    let mut ci = best_i;
    let mut cj = best_j;
    let mut identical = 0usize;
    let mut aligned_len = 0usize;
    while ci > 0 && cj > 0 {
        let j_center = ci as i32 - center_diag;
        let col_i = cj as i32 - j_center + band;
        if col_i < 0 || col_i >= w as i32 {
            break;
        }
        let dir = tb[ci * w + col_i as usize];
        match dir {
            1 => {
                if q[ci - 1] == t[cj - 1] && q[ci - 1] < 20 {
                    identical += 1;
                }
                aligned_len += 1;
                ci -= 1;
                cj -= 1;
            }
            2 => {
                aligned_len += 1;
                ci -= 1;
            }
            3 => {
                aligned_len += 1;
                cj -= 1;
            }
            _ => break,
        }
    }

    BandedAlign {
        raw_score: best_score,
        identical,
        aligned_len,
        q_span: best_i - ci,
        t_span: best_j - cj,
    }
}

/// Parse SwissProt/UniProt, Prokka `~~~`, or Bakta/generic FASTA headers into metadata.
pub fn parse_ref_header(header: &str, seq_enc: Vec<u8>) -> RefProtein {
    let mut parts = header.trim().splitn(2, |c: char| c.is_ascii_whitespace());
    let raw_id = parts.next().unwrap_or("ref").to_string();
    let rest = parts.next().unwrap_or("").trim();

    let mut gene: Option<String> = None;
    let mut ec: Option<String> = None;
    let mut dbxref: Option<String> = None;

    // Extract canonical DbXref from `sp|ACC|ENTRY`, `tr|ACC|ENTRY`, or `UniRef50_...` / `UniRef90_...`.
    if raw_id.starts_with("sp|") || raw_id.starts_with("tr|") {
        let segs: Vec<&str> = raw_id.split('|').collect();
        if segs.len() >= 2 && !segs[1].is_empty() {
            dbxref = Some(format!("UniProtKB:{}", segs[1]));
        }
    } else if raw_id.starts_with("UniRef") {
        dbxref = Some(format!("UniRef:{}", raw_id));
    }

    // Prokka triple-tilde format: `ec~~~gene~~~product~~~cog`
    if rest.contains("~~~") {
        let fields: Vec<&str> = rest.split("~~~").collect();
        let f_ec = fields.first().copied().unwrap_or("").trim();
        let f_gene = fields.get(1).copied().unwrap_or("").trim();
        let f_prod = fields.get(2).copied().unwrap_or("").trim();
        let f_cog = fields.get(3).copied().unwrap_or("").trim();
        if !f_ec.is_empty() {
            ec = Some(f_ec.to_string());
        }
        if !f_gene.is_empty() {
            gene = Some(f_gene.to_string());
        }
        if !f_cog.is_empty() && dbxref.is_none() {
            dbxref = Some(format!("COG:{}", f_cog));
        }
        let product = if f_prod.is_empty() {
            "hypothetical protein".to_string()
        } else {
            f_prod.to_string()
        };
        return RefProtein {
            id: raw_id,
            product,
            gene,
            ec,
            dbxref,
            seq_enc,
        };
    }

    // SwissProt/UniProt key=value parsing (`OS=... GN=... PE=... SV=...`) and `[EC:x.x.x.x]` / `[gene=foo]`.
    let mut desc = rest.to_string();
    for tok in rest.split_whitespace() {
        if let Some(g) = tok.strip_prefix("GN=") {
            if !g.is_empty() {
                gene = Some(g.trim_end_matches(';').to_string());
            }
        } else if let Some(g) = tok.strip_prefix("[gene=").and_then(|s| s.strip_suffix(']')) {
            if !g.is_empty() {
                gene = Some(g.to_string());
            }
        } else if let Some(e) = tok.strip_prefix("EC=") {
            let cleaned = e.trim_matches(|c: char| c == ')' || c == ']' || c == ';');
            if is_ec_number(cleaned) {
                ec = Some(cleaned.to_string());
            }
        } else if let Some(e) = tok
            .strip_prefix("[EC:")
            .or_else(|| tok.strip_prefix("[EC="))
            .and_then(|s| s.strip_suffix(']'))
        {
            if is_ec_number(e) {
                ec = Some(e.to_string());
            }
        } else if let Some(e) = tok.strip_prefix("(EC:").or_else(|| tok.strip_prefix("(EC=")) {
            let cleaned = e.trim_end_matches(')');
            if is_ec_number(cleaned) {
                ec = Some(cleaned.to_string());
            }
        }
    }
    // Also detect `(EC 1.2.3.4)` pattern with space.
    if ec.is_none() {
        if let Some(idx) = rest.find("(EC ") {
            let after = &rest[idx + 4..];
            if let Some(end) = after.find(')') {
                let cand = after[..end].trim();
                if is_ec_number(cand) {
                    ec = Some(cand.to_string());
                }
            }
        }
    }

    // Strip UniProt and UniRef metadata tails (` OS=`, ` OX=`, ` GN=`, ` PE=`, ` SV=`, ` n=`, ` Tax=`, ` TaxID=`, ` RepID=`, `[gene=`, `[EC:`).
    for marker in [
        " OS=",
        " OX=",
        " GN=",
        " PE=",
        " SV=",
        " n=",
        " Tax=",
        " TaxID=",
        " RepID=",
        " [gene=",
        " [EC:",
        " [EC=",
    ] {
        if let Some(pos) = desc.find(marker) {
            desc.truncate(pos);
        }
    }
    let product = desc.trim();
    let product = if product.is_empty() {
        "hypothetical protein".to_string()
    } else {
        product.to_string()
    };

    RefProtein {
        id: raw_id,
        product,
        gene,
        ec,
        dbxref,
        seq_enc,
    }
}

fn is_ec_number(s: &str) -> bool {
    let segs: Vec<&str> = s.split('.').collect();
    segs.len() == 4
        && segs.iter().all(|p| {
            !p.is_empty() && (*p == "-" || p.chars().all(|c| c.is_ascii_digit() || c == 'n'))
        })
}

/// Parsed HMMER `--tblout` hit for a single target/query protein.
#[derive(Clone, Debug)]
pub struct HmmHit {
    pub query_id: String,
    pub target_name: String,
    pub accession: String,
    pub evalue: f64,
    pub score: f64,
    pub description: String,
    pub dbxref: Option<String>,
    pub ec: Option<String>,
    pub gene: Option<String>,
}

/// Parse HMMER `hmmsearch`/`hmmscan` `--tblout` file into a map keyed by protein query ID.
/// Keeps all significant hits per protein (sorted by bitscore descending).
pub fn parse_hmm_tblout<R: Read>(
    reader: R,
    max_evalue: f64,
) -> io::Result<HashMap<String, Vec<HmmHit>>> {
    let br = BufReader::new(reader);
    let mut map: HashMap<String, Vec<HmmHit>> = HashMap::new();

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        // Standard HMMER tblout has 18 fixed whitespace-delimited columns + free-text description.
        let mut cols = Vec::with_capacity(19);
        let mut rest_idx = 0usize;
        let bytes = trimmed.as_bytes();
        let mut i = 0usize;
        while i < bytes.len() && cols.len() < 18 {
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            let start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if start < i {
                cols.push(&trimmed[start..i]);
            }
            rest_idx = i;
        }
        if cols.len() < 6 {
            continue;
        }
        let col0 = cols[0]; // target name
        let col1 = cols[1]; // target accession
        let col2 = cols[2]; // query name
        let col3 = cols[3]; // query accession
        let ev = cols[4].parse::<f64>().unwrap_or(1.0);
        let sc = cols[5].parse::<f64>().unwrap_or(0.0);
        if ev > max_evalue {
            continue;
        }
        let desc = trimmed[rest_idx..].trim().to_string();

        // Determine orientation: in `hmmscan`, col0/col1 is the HMM (PF/TIGR/COG) and col2 is the protein;
        // in `hmmsearch`, col0 is the protein and col2/col3 is the HMM.
        let col0_is_hmm = looks_like_hmm_acc(col1) || looks_like_hmm_acc(col0);
        let (query_id, hmm_name, hmm_acc) = if col0_is_hmm {
            (col2.to_string(), col0.to_string(), col1.to_string())
        } else {
            (col0.to_string(), col2.to_string(), col3.to_string())
        };

        let dbxref = classify_hmm_dbxref(&hmm_acc, &hmm_name);
        let ec = extract_ec_from_text(&desc).or_else(|| extract_ec_from_text(&hmm_name));
        let gene = extract_gene_from_hmm(&hmm_name, &desc);

        map.entry(query_id.clone()).or_default().push(HmmHit {
            query_id,
            target_name: hmm_name,
            accession: hmm_acc,
            evalue: ev,
            score: sc,
            description: desc,
            dbxref,
            ec,
            gene,
        });
    }

    for hits in map.values_mut() {
        hits.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
    }
    Ok(map)
}

fn looks_like_hmm_acc(s: &str) -> bool {
    s.starts_with("PF")
        || s.starts_with("TIGR")
        || s.starts_with("COG")
        || s.starts_with("NF")
        || s.starts_with("K0")
        || s.starts_with("K1")
        || s.starts_with("K2")
}

fn classify_hmm_dbxref(acc: &str, name: &str) -> Option<String> {
    let tok = if acc != "-" && !acc.is_empty() { acc } else { name };
    if tok.starts_with("PF") {
        Some(format!("PFAM:{}", tok))
    } else if tok.starts_with("TIGR") {
        Some(format!("TIGRFAM:{}", tok))
    } else if tok.starts_with("COG") {
        Some(format!("COG:{}", tok))
    } else if tok.starts_with("NF") {
        Some(format!("NCBIFAM:{}", tok))
    } else if tok.starts_with('K') && tok.len() == 6 && tok[1..].chars().all(|c| c.is_ascii_digit()) {
        Some(format!("KEGG:{}", tok))
    } else if tok != "-" && !tok.is_empty() {
        Some(format!("HMM:{}", tok))
    } else {
        None
    }
}

fn extract_ec_from_text(text: &str) -> Option<String> {
    for tok in text.split_whitespace() {
        let cleaned = tok.trim_matches(|c: char| matches!(c, '(' | ')' | '[' | ']' | ',' | ';'));
        if let Some(e) = cleaned.strip_prefix("EC:").or_else(|| cleaned.strip_prefix("EC=")) {
            if is_ec_number(e) {
                return Some(e.to_string());
            }
        }
        if is_ec_number(cleaned) {
            return Some(cleaned.to_string());
        }
    }
    None
}

fn extract_gene_from_hmm(name: &str, desc: &str) -> Option<String> {
    if let Some(pos) = desc.find("gene=") {
        let g = desc[pos + 5..]
            .split(|c: char| c.is_ascii_whitespace() || c == ';' || c == ']')
            .next()
            .unwrap_or("");
        if !g.is_empty() {
            return Some(g.to_string());
        }
    }
    // Many TIGRFAM / NCBIFAM names begin with a 3-4 letter bacterial gene symbol (e.g. `rpoB_bact`).
    let prefix = name.split('_').next().unwrap_or("");
    if (3..=5).contains(&prefix.len())
        && prefix.as_bytes()[0].is_ascii_lowercase()
        && prefix.as_bytes()[1].is_ascii_lowercase()
        && prefix.as_bytes()[2].is_ascii_lowercase()
        && prefix.bytes().all(|b| b.is_ascii_alphanumeric())
    {
        return Some(prefix.to_string());
    }
    None
}

/// Feature category matching Bakta/Prokka conventions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum FeatureKind {
    Rrna,
    Trna,
    Tmrna,
    Crispr,
    Cds,
}

impl FeatureKind {
    pub fn gff_type(self) -> &'static str {
        match self {
            FeatureKind::Rrna => "rRNA",
            FeatureKind::Trna => "tRNA",
            FeatureKind::Tmrna => "tmRNA",
            FeatureKind::Crispr => "repeat_region",
            FeatureKind::Cds => "CDS",
        }
    }

    pub fn tsv_type(self) -> &'static str {
        match self {
            FeatureKind::Rrna => "rRNA",
            FeatureKind::Trna => "tRNA",
            FeatureKind::Tmrna => "tmRNA",
            FeatureKind::Crispr => "crispr",
            FeatureKind::Cds => "cds",
        }
    }

    pub fn gff_source(self) -> &'static str {
        match self {
            FeatureKind::Rrna => "bakta-annot-rs:rRNA",
            FeatureKind::Trna | FeatureKind::Tmrna => "bakta-annot-rs:tRNA",
            FeatureKind::Crispr => "bakta-annot-rs:CRISPR",
            FeatureKind::Cds => "bakta-annot-rs:CDS",
        }
    }
}

/// Unified annotated genomic feature ready for output formatting (GFF3 / GBFF / TSV / FAA / FFN).
#[derive(Clone, Debug)]
pub struct AnnotatedFeature {
    pub contig_index: usize,
    pub contig_id: String,
    pub kind: FeatureKind,
    /// 0-based inclusive start coordinate.
    pub start: usize,
    /// 0-based exclusive end coordinate.
    pub end: usize,
    /// `+1`, `-1`, or `0` (unstranded, e.g. CRISPR repeat_region).
    pub strand: i8,
    pub locus_tag: String,
    pub gene: Option<String>,
    pub product: String,
    pub ec_numbers: Vec<String>,
    pub dbxrefs: Vec<String>,
    pub inference: Option<String>,
    pub note: Option<String>,
    pub score: Option<f64>,
    /// CDS-specific fields.
    pub transl_table: Option<u16>,
    pub partial_left: bool,
    pub partial_right: bool,
    pub protein_seq: Option<String>,
    pub dna_seq: Option<String>,
    pub is_hypothetical: bool,
    /// CRISPR-specific fields.
    pub crispr_repeat_seq: Option<String>,
    pub crispr_num_repeats: Option<usize>,
    pub crispr_avg_spacer: Option<f64>,
}

impl AnnotatedFeature {
    #[inline]
    pub fn start_1based(&self) -> usize {
        self.start + 1
    }

    #[inline]
    pub fn end_1based(&self) -> usize {
        self.end
    }

    #[inline]
    pub fn strand_char(&self) -> char {
        if self.strand > 0 {
            '+'
        } else if self.strand < 0 {
            '-'
        } else {
            '?'
        }
    }

    #[inline]
    pub fn gff_strand(&self) -> char {
        if self.strand > 0 {
            '+'
        } else if self.strand < 0 {
            '-'
        } else {
            '.'
        }
    }
}

/// Locus-tag generator supporting `--locus-tag TAG` or `--locus-tag TAG_00001`.
#[derive(Clone, Debug)]
pub struct LocusTagSpec {
    pub prefix: String,
    pub start_num: usize,
    pub width: usize,
}

impl LocusTagSpec {
    pub fn parse(spec: &str, total_features: usize) -> Self {
        let trimmed = spec.trim();
        let default_width = if total_features >= 100_000 {
            7
        } else if total_features >= 10_000 {
            6
        } else {
            5
        };
        if let Some((pfx, num_s)) = trimmed.rsplit_once('_') {
            if !pfx.is_empty() && !num_s.is_empty() && num_s.chars().all(|c| c.is_ascii_digit()) {
                let start_num = num_s.parse::<usize>().unwrap_or(1).max(1);
                let width = num_s.len().max(default_width);
                return Self {
                    prefix: pfx.to_string(),
                    start_num,
                    width,
                };
            }
        }
        let prefix = if trimmed.is_empty() {
            "BAKTA".to_string()
        } else {
            trimmed.to_string()
        };
        Self {
            prefix,
            start_num: 1,
            width: default_width,
        }
    }

    pub fn format_tag(&self, ordinal_zero_based: usize) -> String {
        format!(
            "{}_{:0width$}",
            self.prefix,
            self.start_num + ordinal_zero_based,
            width = self.width
        )
    }
}

/// Combine Stage 1 (rRNA/tRNA/tmRNA/CRISPR) and Stage 2 (CDS) calls across all contigs,
/// assign standardized sequential locus tags, and run Stage 3 functional annotation
/// (`--proteins` and `--hmm-tblout`) in parallel across `threads`.
#[allow(clippy::too_many_arguments)]
pub fn build_annotated_features(
    contigs: &[Contig],
    rrnas_per_contig: &[Vec<RrnaCall>],
    trnas_per_contig: &[Vec<TrnaCall>],
    tmrnas_per_contig: &[Vec<TmrnaCall>],
    crisprs_per_contig: &[Vec<CrisprArray>],
    cds_per_contig: &[Vec<PredictedGene>],
    locus_tag_raw: &str,
    protein_db: Option<&ProteinDb>,
    prot_cfg: &ProteinSearchConfig,
    hmm_hits: Option<&HashMap<String, Vec<HmmHit>>>,
    threads: usize,
) -> Vec<AnnotatedFeature> {
    let mut features: Vec<AnnotatedFeature> = Vec::new();
    let mut crispr_counter = 0usize;

    // 1. Assemble all features per contig in deterministic genomic coordinate order.
    for (ci, contig) in contigs.iter().enumerate() {
        let mut local: Vec<AnnotatedFeature> = Vec::new();

        for r in &rrnas_per_contig[ci] {
            let mut dbxrefs = vec![
                r.rrna_type.rfam_xref(r.kingdom).to_string(),
                r.rrna_type.so_xref().to_string(),
            ];
            dbxrefs.sort();
            let note = if r.partial {
                Some(format!(
                    "partial ({:.1}% completeness); domain={}",
                    r.completeness * 100.0,
                    r.kingdom.as_str()
                ))
            } else {
                Some(format!("domain={}", r.kingdom.as_str()))
            };
            local.push(AnnotatedFeature {
                contig_index: contig.index,
                contig_id: contig.id.clone(),
                kind: FeatureKind::Rrna,
                start: r.start,
                end: r.end,
                strand: r.strand,
                locus_tag: String::new(),
                gene: Some(r.rrna_type.gene_symbol().to_string()),
                product: r.rrna_type.product().to_string(),
                ec_numbers: Vec::new(),
                dbxrefs,
                inference: Some("profile:bakta-annot-rs:Rfam-PWM".to_string()),
                note,
                score: Some(r.score),
                transl_table: None,
                partial_left: r.partial,
                partial_right: false,
                protein_seq: None,
                dna_seq: None,
                is_hypothetical: false,
                crispr_repeat_seq: None,
                crispr_num_repeats: None,
                crispr_avg_spacer: None,
            });
        }

        for t in &trnas_per_contig[ci] {
            local.push(AnnotatedFeature {
                contig_index: contig.index,
                contig_id: contig.id.clone(),
                kind: FeatureKind::Trna,
                start: t.start,
                end: t.end,
                strand: t.strand,
                locus_tag: String::new(),
                gene: Some(t.gene_symbol()),
                product: t.product(),
                ec_numbers: Vec::new(),
                dbxrefs: vec!["SO:0000253".to_string()],
                inference: Some("profile:bakta-annot-rs:cloverleaf".to_string()),
                note: Some(format!("anticodon:{};pos:{}", t.anticodon, t.anticodon_pos)),
                score: Some(t.score),
                transl_table: None,
                partial_left: false,
                partial_right: false,
                protein_seq: None,
                dna_seq: None,
                is_hypothetical: false,
                crispr_repeat_seq: None,
                crispr_num_repeats: None,
                crispr_avg_spacer: None,
            });
        }

        for m in &tmrnas_per_contig[ci] {
            local.push(AnnotatedFeature {
                contig_index: contig.index,
                contig_id: contig.id.clone(),
                kind: FeatureKind::Tmrna,
                start: m.start,
                end: m.end,
                strand: m.strand,
                locus_tag: String::new(),
                gene: Some("ssrA".to_string()),
                product: "transfer-messenger RNA, SsrA".to_string(),
                ec_numbers: Vec::new(),
                dbxrefs: vec!["RFAM:RF00023".to_string(), "SO:0000584".to_string()],
                inference: Some("profile:bakta-annot-rs:tmRNA".to_string()),
                note: Some(format!("tag_peptide:{}", m.tag_peptide)),
                score: Some(m.score),
                transl_table: None,
                partial_left: false,
                partial_right: false,
                protein_seq: None,
                dna_seq: None,
                is_hypothetical: false,
                crispr_repeat_seq: None,
                crispr_num_repeats: None,
                crispr_avg_spacer: None,
            });
        }

        for cr in &crisprs_per_contig[ci] {
            local.push(AnnotatedFeature {
                contig_index: contig.index,
                contig_id: contig.id.clone(),
                kind: FeatureKind::Crispr,
                start: cr.start,
                end: cr.end,
                strand: 0,
                locus_tag: String::new(),
                gene: None,
                product: format!(
                    "CRISPR array with {} repeats of length {} and {} spacers",
                    cr.num_repeats, cr.repeat_len, cr.num_spacers
                ),
                ec_numbers: Vec::new(),
                dbxrefs: vec!["SO:0001459".to_string()],
                inference: Some("COORDINATES:bakta-annot-rs:CRISPR".to_string()),
                note: Some(format!(
                    "CRISPR with {} repeats of length {} and {} spacers (avg spacer length {:.1})",
                    cr.num_repeats, cr.repeat_len, cr.num_spacers, cr.avg_spacer_len
                )),
                score: None,
                transl_table: None,
                partial_left: false,
                partial_right: false,
                protein_seq: None,
                dna_seq: None,
                is_hypothetical: false,
                crispr_repeat_seq: Some(cr.repeat_consensus.clone()),
                crispr_num_repeats: Some(cr.num_repeats),
                crispr_avg_spacer: Some(cr.avg_spacer_len),
            });
        }

        for g in &cds_per_contig[ci] {
            let (dna_str, prot_str) = extract_cds_sequences(contig, g);
            local.push(AnnotatedFeature {
                contig_index: contig.index,
                contig_id: contig.id.clone(),
                kind: FeatureKind::Cds,
                start: g.start,
                end: g.end,
                strand: g.strand,
                locus_tag: String::new(),
                gene: None,
                product: "hypothetical protein".to_string(),
                ec_numbers: Vec::new(),
                dbxrefs: Vec::new(),
                inference: Some("ab initio prediction:bakta-annot-rs".to_string()),
                note: None,
                score: Some(g.total_score),
                transl_table: Some(g.code.id()),
                partial_left: g.partial_left,
                partial_right: g.partial_right,
                protein_seq: Some(prot_str),
                dna_seq: Some(dna_str),
                is_hypothetical: true,
                crispr_repeat_seq: None,
                crispr_num_repeats: None,
                crispr_avg_spacer: None,
            });
        }

        local.sort_by_key(|f| (f.start, f.end, f.kind));
        features.extend(local);
    }

    // 2. Assign sequential locus tags to gene features (rRNA, tRNA, tmRNA, CDS);
    // CRISPR arrays receive `CRISPR_<n>` IDs matching Bakta conventions.
    let n_gene_features = features
        .iter()
        .filter(|f| f.kind != FeatureKind::Crispr)
        .count();
    let tag_spec = LocusTagSpec::parse(locus_tag_raw, n_gene_features);
    let mut gene_ord = 0usize;
    for f in &mut features {
        if f.kind == FeatureKind::Crispr {
            crispr_counter += 1;
            f.locus_tag = format!("CRISPR_{}", crispr_counter);
        } else {
            f.locus_tag = tag_spec.format_tag(gene_ord);
            gene_ord += 1;
        }
    }

    // 3. Stage 3a: Functional product annotation via `--proteins <ref.faa>` in parallel.
    if let Some(db) = protein_db {
        if !db.is_empty() {
            let cds_indices: Vec<usize> = features
                .iter()
                .enumerate()
                .filter_map(|(idx, f)| if f.kind == FeatureKind::Cds { Some(idx) } else { None })
                .collect();

            let n_cds = cds_indices.len();
            let n_threads = threads.max(1).min(n_cds.max(1));
            let hits: Vec<(usize, Option<ProteinHit>)> = if n_threads <= 1 {
                cds_indices
                    .iter()
                    .map(|&fi| {
                        let enc: Vec<u8> = features[fi]
                            .protein_seq
                            .as_deref()
                            .unwrap_or("")
                            .bytes()
                            .map(encode_aa)
                            .collect();
                        (fi, db.search(&enc, prot_cfg))
                    })
                    .collect()
            } else {
                let next_i = std::sync::atomic::AtomicUsize::new(0);
                let features_ref = &features;
                let cds_ref = &cds_indices;
                std::thread::scope(|scope| {
                    let mut handles = Vec::with_capacity(n_threads);
                    for _ in 0..n_threads {
                        let next_ref = &next_i;
                        handles.push(scope.spawn(move || {
                            let mut local = Vec::new();
                            loop {
                                let k = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                if k >= n_cds {
                                    break;
                                }
                                let fi = cds_ref[k];
                                let enc: Vec<u8> = features_ref[fi]
                                    .protein_seq
                                    .as_deref()
                                    .unwrap_or("")
                                    .bytes()
                                    .map(encode_aa)
                                    .collect();
                                local.push((fi, db.search(&enc, prot_cfg)));
                            }
                            local
                        }));
                    }
                    handles
                        .into_iter()
                        .flat_map(|h| h.join().unwrap())
                        .collect()
                })
            };

            for (fi, hit_opt) in hits {
                if let Some(hit) = hit_opt {
                    let rp = &db.entries[hit.ref_index];
                    let f = &mut features[fi];
                    f.product = rp.product.clone();
                    f.is_hypothetical = is_hypothetical_product(&f.product);
                    if let Some(ref g) = rp.gene {
                        f.gene = Some(g.clone());
                    }
                    if let Some(ref ec) = rp.ec {
                        if !f.ec_numbers.contains(ec) {
                            f.ec_numbers.push(ec.clone());
                        }
                    }
                    let mut xrefs: BTreeSet<String> = f.dbxrefs.iter().cloned().collect();
                    xrefs.insert("SO:0001217".to_string());
                    if let Some(ref xr) = rp.dbxref {
                        xrefs.insert(xr.clone());
                    }
                    if let Some(ref ec) = rp.ec {
                        xrefs.insert(format!("EC:{}", ec));
                    }
                    f.dbxrefs = xrefs.into_iter().collect();
                    f.inference = Some(format!(
                        "similar to AA sequence:{}:{:.1}%id/{:.1}%cov",
                        rp.id, hit.identity_pct, hit.query_cov_pct
                    ));
                }
            }
        }
    }

    // 4. Stage 3b: Optional HMMER `--hmm-tblout` EC/PFAM/TIGRFAM/COG transfer.
    if let Some(hmap) = hmm_hits {
        if !hmap.is_empty() {
            // Also index CDSs by `contig_id:start-end` and Prodigal-style `<contig>_<gene_num>`.
            let mut per_contig_cds_ord: HashMap<usize, usize> = HashMap::new();
            for f in &mut features {
                if f.kind != FeatureKind::Cds {
                    continue;
                }
                let ord = per_contig_cds_ord.entry(f.contig_index).or_insert(0);
                *ord += 1;
                let prodigal_id = format!("{}_{}", f.contig_id, *ord);
                let coord_id = format!("{}:{}-{}", f.contig_id, f.start_1based(), f.end_1based());

                let matched_hits = hmap
                    .get(&f.locus_tag)
                    .or_else(|| hmap.get(&prodigal_id))
                    .or_else(|| hmap.get(&coord_id));

                if let Some(hits) = matched_hits {
                    let mut xrefs: BTreeSet<String> = f.dbxrefs.iter().cloned().collect();
                    for h in hits {
                        if let Some(ref xr) = h.dbxref {
                            xrefs.insert(xr.clone());
                        }
                        if let Some(ref ec) = h.ec {
                            if !f.ec_numbers.contains(ec) {
                                f.ec_numbers.push(ec.clone());
                            }
                            xrefs.insert(format!("EC:{}", ec));
                        }
                    }
                    if let Some(top) = hits.first() {
                        if f.gene.is_none() {
                            if let Some(ref g) = top.gene {
                                f.gene = Some(g.clone());
                            }
                        }
                        if f.is_hypothetical && !top.description.is_empty() && top.description != "-" {
                            f.product = top.description.clone();
                            f.is_hypothetical = is_hypothetical_product(&f.product);
                            xrefs.insert("SO:0001217".to_string());
                            f.inference = Some(format!(
                                "protein motif:HMMER:{}",
                                if top.accession != "-" {
                                    &top.accession
                                } else {
                                    &top.target_name
                                }
                            ));
                        }
                    }
                    f.dbxrefs = xrefs.into_iter().collect();
                }
            }
        }
    }

    features
}

fn is_hypothetical_product(product: &str) -> bool {
    let low = product.trim().to_ascii_lowercase();
    low.is_empty() || low == "hypothetical protein" || low == "uncharacterized protein"
}

/// Extract coding-strand DNA (`.ffn`) and translated amino acid sequence (`.faa`, without trailing `*`).
fn extract_cds_sequences(contig: &Contig, gene: &PredictedGene) -> (String, String) {
    let dna_bytes = contig.extract_dna(gene.start, gene.end, gene.strand);
    let dna_str = String::from_utf8(dna_bytes).unwrap();

    // Build encoded coding-strand slice for exact genetic-code translation.
    let slice = &contig.seq[gene.start..gene.end];
    let coding_enc: Vec<u8> = if gene.strand >= 0 {
        slice.to_vec()
    } else {
        slice
            .iter()
            .rev()
            .map(|&b| crate::fasta::complement_base(b))
            .collect()
    };
    let mut aa = gene.code.translate_slice(&coding_enc, gene.is_5p_partial());
    // Strip trailing terminal stop codon `*` for `.faa` and GenBank `/translation=`.
    if matches!(aa.last(), Some(b'*')) {
        aa.pop();
    }
    // Replace any internal ambiguous/stop residue safely (only occurs in rare edge frames).
    let prot_str = String::from_utf8(aa).unwrap();
    (dna_str, prot_str)
}
