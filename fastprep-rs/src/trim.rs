//! Mott / Phred quality trimming and pair-synchronized minimum-length filtering.

use crate::fastq::FastqRecord;

/// Quality trimming end selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QTrimMode {
    None,
    Right,
    Left,
    Both,
}

impl QTrimMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "none" | "f" | "false" | "off" => Some(QTrimMode::None),
            "r" | "right" => Some(QTrimMode::Right),
            "l" | "left" => Some(QTrimMode::Left),
            "rl" | "lr" | "both" | "t" | "true" => Some(QTrimMode::Both),
            _ => None,
        }
    }
}

/// Apply Mott's maximum-scoring Phred trimming algorithm to a FASTQ record in place.
///
/// Returns the number of bases removed. Ambiguous (`N`) bases are scored as Q0 so
/// leading/trailing N runs are trimmed cleanly while isolated internal Ns surrounded
/// by high-quality bases are preserved.
pub fn quality_trim_record(rec: &mut FastqRecord, trimq: u8, mode: QTrimMode) -> usize {
    if mode == QTrimMode::None || trimq == 0 || rec.seq.is_empty() {
        return 0;
    }
    let len = rec.seq.len();
    let thresh = trimq as i32;

    let (start, end) = match mode {
        QTrimMode::None => (0, len),
        QTrimMode::Both => mott_both_ends(&rec.seq, &rec.qual, thresh),
        QTrimMode::Right => (0, mott_right_end(&rec.seq, &rec.qual, thresh)),
        QTrimMode::Left => (mott_left_end(&rec.seq, &rec.qual, thresh), len),
    };

    if start >= end {
        let removed = len;
        rec.seq.clear();
        rec.qual.clear();
        return removed;
    }

    let removed = len - (end - start);
    if start > 0 {
        rec.seq.copy_within(start..end, 0);
        rec.qual.copy_within(start..end, 0);
    }
    rec.seq.truncate(end - start);
    rec.qual.truncate(end - start);
    removed
}

#[inline]
fn base_score(base: u8, qual_ascii: u8, thresh: i32) -> i32 {
    if base == b'N' || base == b'n' {
        -thresh
    } else {
        (qual_ascii.saturating_sub(33) as i32) - thresh
    }
}

/// Exact Mott/Kadane maximum-sum subarray `[best_start, best_end)` over `(Q_i - trimq)`.
fn mott_both_ends(seq: &[u8], qual: &[u8], thresh: i32) -> (usize, usize) {
    let mut cur_sum: i32 = 0;
    let mut cur_start: usize = 0;
    let mut best_sum: i32 = 0;
    let mut best_start: usize = 0;
    let mut best_end: usize = 0;

    for i in 0..seq.len() {
        cur_sum += base_score(seq[i], qual[i], thresh);
        if cur_sum <= 0 {
            cur_sum = 0;
            cur_start = i + 1;
        } else if cur_sum >= best_sum {
            best_sum = cur_sum;
            best_start = cur_start;
            best_end = i + 1;
        }
    }
    (best_start, best_end)
}

/// Right-only Mott trim: find prefix `[0, best_end)` maximizing `sum(Q_i - trimq)`.
fn mott_right_end(seq: &[u8], qual: &[u8], thresh: i32) -> usize {
    let mut sum: i32 = 0;
    let mut best_sum: i32 = 0;
    let mut best_end: usize = 0;

    for i in 0..seq.len() {
        sum += base_score(seq[i], qual[i], thresh);
        if sum >= best_sum {
            best_sum = sum;
            best_end = i + 1;
        }
    }
    best_end
}

/// Left-only Mott trim: find suffix `[best_start, len)` maximizing `sum(Q_i - trimq)`.
fn mott_left_end(seq: &[u8], qual: &[u8], thresh: i32) -> usize {
    let len = seq.len();
    let mut sum: i32 = 0;
    let mut best_sum: i32 = 0;
    let mut best_start: usize = len;

    for i in (0..len).rev() {
        sum += base_score(seq[i], qual[i], thresh);
        if sum >= best_sum {
            best_sum = sum;
            best_start = i;
        }
    }
    best_start
}

/// Outcome of per-read quality and ambiguous-base (`N`) filtering.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QualFilterOutcome {
    Pass,
    LowQuality,
    TooManyN,
}

/// Evaluate fastp-style per-read quality (`-q`/`-u`) and N-base (`-n`) filters.
///
/// A read fails `LowQuality` when more than `unqualified_pct_limit`% of its bases have
/// Phred quality `< qualified_phred`, and fails `TooManyN` when its count of `N`/`n` bases
/// exceeds `n_base_limit`.
#[inline]
pub fn check_quality_filter(
    rec: &FastqRecord,
    qualified_phred: u8,
    unqualified_pct_limit: u8,
    n_base_limit: usize,
) -> QualFilterOutcome {
    let len = rec.seq.len();
    if len == 0 {
        return QualFilterOutcome::LowQuality;
    }
    let thresh_ascii = qualified_phred.saturating_add(33);
    let mut unqual = 0usize;
    let mut n_bases = 0usize;
    for (&b, &q) in rec.seq.iter().zip(rec.qual.iter()) {
        if q < thresh_ascii {
            unqual += 1;
        }
        if b == b'N' || b == b'n' {
            n_bases += 1;
        }
    }
    if unqualified_pct_limit < 100 && unqual * 100 > (unqualified_pct_limit as usize) * len {
        return QualFilterOutcome::LowQuality;
    }
    if n_bases > n_base_limit {
        return QualFilterOutcome::TooManyN;
    }
    QualFilterOutcome::Pass
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mott_trims_both_ends_and_preserves_internal_n() {
        // 5 low-Q bases + 60 high-Q bases with 1 internal N + 10 low-Q bases
        let mut seq = Vec::new();
        let mut qual = Vec::new();
        seq.extend_from_slice(b"NNNNN");
        qual.extend_from_slice(b"#####");
        seq.extend_from_slice(b"ACGTACGTACGTACGTACGTACGTACGTACNGTACGTACGTACGTACGTACGTACGTACG");
        qual.extend_from_slice(b"EEEEEEEEEEEEEEEEEEEEEEEEEEEEEE#EEEEEEEEEEEEEEEEEEEEEEEEEEEEE");
        seq.extend_from_slice(b"ACGTACGTAC");
        qual.extend_from_slice(b"##########");

        let mut rec = FastqRecord {
            header: b"r1".to_vec(),
            seq,
            qual,
        };
        let removed = quality_trim_record(&mut rec, 10, QTrimMode::Both);
        assert_eq!(removed, 15);
        assert_eq!(rec.seq.len(), 60);
        assert_eq!(rec.seq[0], b'A');
        assert_eq!(rec.seq[30], b'N');
        assert_eq!(*rec.seq.last().unwrap(), b'G');
    }

    #[test]
    fn test_mott_all_low_quality_becomes_empty() {
        let mut rec = FastqRecord {
            header: b"low".to_vec(),
            seq: vec![b'A'; 100],
            qual: vec![b'#'; 100], // Q2
        };
        let removed = quality_trim_record(&mut rec, 10, QTrimMode::Both);
        assert_eq!(removed, 100);
        assert!(rec.seq.is_empty());
    }
}
