//! Compact per-contig single-copy marker index supporting paralog-tolerant conflict checks,
//! incremental bin marker tracking, and CheckM-style completeness/contamination estimation.

use std::collections::HashMap;

pub struct MarkerIndex {
    /// Sorted, deduplicated marker IDs per contig (`len == n_contigs`).
    pub contig_markers: Vec<Vec<u16>>,
    /// Total distinct marker families observed across the dataset.
    pub n_unique_markers: usize,
    /// Estimated single-copy reference marker set size for completeness/contamination scaling.
    pub m_ref: f64,
    /// Number of contigs carrying at least one marker.
    pub n_marked_contigs: usize,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct BinMarkerStats {
    pub cross_contig_dups: usize,
    pub completeness: f64,
    pub contamination: f64,
}

impl MarkerIndex {
    pub fn empty(n_contigs: usize) -> Self {
        Self {
            contig_markers: vec![Vec::new(); n_contigs],
            n_unique_markers: 0,
            m_ref: 40.0,
            n_marked_contigs: 0,
        }
    }

    pub fn from_map(names: &[String], map: &HashMap<String, Vec<String>>) -> Self {
        let mut marker_to_id: HashMap<&str, u16> = HashMap::new();
        let mut contig_markers: Vec<Vec<u16>> = Vec::with_capacity(names.len());
        let mut n_marked_contigs = 0usize;

        for name in names {
            if let Some(ms) = map.get(name) {
                let mut ids = Vec::with_capacity(ms.len());
                for m in ms {
                    let next_id = marker_to_id.len() as u16;
                    let id = *marker_to_id.entry(m.as_str()).or_insert(next_id);
                    ids.push(id);
                }
                ids.sort_unstable();
                ids.dedup();
                if !ids.is_empty() {
                    n_marked_contigs += 1;
                }
                contig_markers.push(ids);
            } else {
                contig_markers.push(Vec::new());
            }
        }

        let n_unique_markers = marker_to_id.len();
        // Adaptive reference marker count:
        // - <= 55 markers: universal 40-SCG set
        // - 56..=120: single-domain bacterial SCG set (~104 markers)
        // - > 120: combined Bacteria+Archaea domain set (CheckM 207 -> ~104 per genome)
        let m_ref = if n_unique_markers == 0 {
            40.0
        } else if n_unique_markers <= 55 {
            n_unique_markers as f64
        } else if n_unique_markers <= 120 {
            (n_unique_markers as f64) * 0.90
        } else {
            104.0
        };

        Self {
            contig_markers,
            n_unique_markers,
            m_ref,
            n_marked_contigs,
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.n_marked_contigs == 0
    }

    #[inline]
    pub fn contig_completeness(&self, cid: usize) -> f64 {
        if self.n_unique_markers == 0 {
            return 0.0;
        }
        (self.contig_markers[cid].len() as f64 / self.m_ref).min(1.0)
    }

    /// Counts shared single-copy markers between contigs `i` and `j`.
    #[inline]
    pub fn shared_count(&self, i: usize, j: usize) -> usize {
        if i == j {
            return self.contig_markers[i].len();
        }
        let a = &self.contig_markers[i];
        let b = &self.contig_markers[j];
        if a.is_empty() || b.is_empty() {
            return 0;
        }
        let (mut ia, mut ib) = (0usize, 0usize);
        let mut shared = 0usize;
        while ia < a.len() && ib < b.len() {
            if a[ia] == b[ib] {
                shared += 1;
                ia += 1;
                ib += 1;
            } else if a[ia] < b[ib] {
                ia += 1;
            } else {
                ib += 1;
            }
        }
        shared
    }

    /// Paralog-tolerant pairwise conflict check:
    /// Blocks merging two contigs when they share `>= 2` SCGs or `>= 25%` of the smaller
    /// contig's markers, while tolerating an isolated 1-domain paralog hit on large contigs
    /// carrying many non-overlapping markers.
    #[inline]
    pub fn has_hard_conflict(&self, i: usize, j: usize) -> bool {
        if i == j {
            return false;
        }
        let a = &self.contig_markers[i];
        let b = &self.contig_markers[j];
        if a.is_empty() || b.is_empty() {
            return false;
        }
        let shared = self.shared_count(i, j);
        if shared == 0 {
            return false;
        }
        let min_len = a.len().min(b.len());
        shared >= 2 || shared * 4 >= min_len
    }

    /// Strict pairwise conflict check: true whenever two contigs share at least one SCG.
    #[inline]
    pub fn has_any_conflict(&self, i: usize, j: usize) -> bool {
        self.shared_count(i, j) > 0
    }

    /// Evaluates completeness and cross-contig duplicate contamination for a bin.
    pub fn eval_bin(&self, members: &[usize], scratch_counts: &mut [u16]) -> BinMarkerStats {
        if self.n_unique_markers == 0 {
            return BinMarkerStats::default();
        }
        let mut touched: Vec<usize> = Vec::new();
        for &cid in members {
            for &mid in &self.contig_markers[cid] {
                let idx = mid as usize;
                if scratch_counts[idx] == 0 {
                    touched.push(idx);
                }
                scratch_counts[idx] = scratch_counts[idx].saturating_add(1);
            }
        }

        let unique_markers = touched.len();
        let mut cross_contig_dups = 0usize;
        for &idx in &touched {
            let c = scratch_counts[idx] as usize;
            if c > 1 {
                cross_contig_dups += c - 1;
            }
            scratch_counts[idx] = 0;
        }

        let completeness = (unique_markers as f64 / self.m_ref).min(1.0);
        let contamination = cross_contig_dups as f64 / self.m_ref;
        BinMarkerStats {
            cross_contig_dups,
            completeness,
            contamination,
        }
    }

    /// CheckM-style composite bin quality score prioritizing HQ (>=90% C, <=5% X)
    /// and MQ (>=50% C, <=10% X) bins without rewarding fragmented <50% bins.
    #[inline]
    pub fn bin_quality_score(st: &BinMarkerStats) -> f64 {
        let base = st.completeness - 5.0 * st.contamination;
        if st.completeness >= 0.90 && st.contamination <= 0.05 {
            6.0 + base
        } else if st.completeness >= 0.50 && st.contamination <= 0.10 {
            2.0 + base
        } else if st.contamination <= 0.10 {
            0.0
        } else {
            (base.max(-2.0)) * 0.25
        }
    }

    /// Pre-split resolution selection score: strongly rewards HQ/MQ bins while keeping
    /// high-completeness chimeric bins non-negative so Leiden does not globally over-shatter
    /// clean genomes to avoid local merges that recursive marker splitting will separate.
    #[inline]
    pub fn pre_split_quality_score(st: &BinMarkerStats) -> f64 {
        let base = st.completeness - 5.0 * st.contamination;
        if st.completeness >= 0.90 && st.contamination <= 0.05 {
            6.0 + base
        } else if st.completeness >= 0.50 && st.contamination <= 0.10 {
            2.0 + base
        } else if st.completeness >= 0.80 && st.contamination > 0.10 {
            0.75
        } else {
            0.0
        }
    }
}

/// Incremental per-bin marker tracker for O(|markers[c]|) recruitment compatibility checks.
#[derive(Clone)]
pub struct BinMarkerTracker {
    counts: Vec<u16>,
    pub unique: usize,
    pub dups: usize,
    m_ref: f64,
}

impl BinMarkerTracker {
    pub fn new(markers: &MarkerIndex) -> Self {
        Self {
            counts: vec![0u16; markers.n_unique_markers],
            unique: 0,
            dups: 0,
            m_ref: markers.m_ref,
        }
    }

    pub fn from_members(markers: &MarkerIndex, members: &[usize]) -> Self {
        let mut t = Self::new(markers);
        for &cid in members {
            t.add_contig(markers, cid);
        }
        t
    }

    pub fn add_contig(&mut self, markers: &MarkerIndex, cid: usize) {
        if self.counts.is_empty() {
            return;
        }
        for &mid in &markers.contig_markers[cid] {
            let idx = mid as usize;
            if self.counts[idx] == 0 {
                self.unique += 1;
            } else {
                self.dups += 1;
            }
            self.counts[idx] = self.counts[idx].saturating_add(1);
        }
    }

    #[inline]
    pub fn completeness(&self) -> f64 {
        if self.counts.is_empty() {
            return 0.0;
        }
        (self.unique as f64 / self.m_ref).min(1.0)
    }

    /// Evaluates `(added_unique, added_dups)` if `cid` were added to this bin.
    #[inline]
    pub fn preview_add(&self, markers: &MarkerIndex, cid: usize) -> (usize, usize) {
        if self.counts.is_empty() {
            return (0, 0);
        }
        let mut added_unique = 0usize;
        let mut added_dups = 0usize;
        for &mid in &markers.contig_markers[cid] {
            if self.counts[mid as usize] == 0 {
                added_unique += 1;
            } else {
                added_dups += 1;
            }
        }
        (added_unique, added_dups)
    }

    /// Returns true if adding `cid` respects single-copy marker consistency:
    /// zero duplicate markers, or strictly net-positive unique marker gain within the 5%
    /// contamination ceiling (tolerating isolated 1-2 paralog hits on large companion contigs).
    pub fn can_recruit(&self, markers: &MarkerIndex, cid: usize, max_contam: f64) -> bool {
        if self.counts.is_empty() {
            return true;
        }
        let ms = &markers.contig_markers[cid];
        if ms.is_empty() {
            return true;
        }
        let (added_unique, added_dups) = self.preview_add(markers, cid);
        if added_dups == 0 {
            return true;
        }
        let eff_ref = self.m_ref.max((self.unique + added_unique) as f64);
        let new_contam = (self.dups + added_dups) as f64 / eff_ref;
        added_dups <= 3
            && added_unique >= added_dups * 3
            && new_contam <= max_contam
            && (added_dups * 4 <= ms.len())
    }
}
