use std::collections::HashMap;

/// Compact per-contig single-copy marker index supporting O(1)-memory conflict checks
/// and CheckM-style completeness/contamination estimation.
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
        // - <= 55 markers: classic universal 40-SCG set (e.g., COMEBin/CheckM40)
        // - 56..=120: single-domain bacterial SCG set (~104 markers)
        // - > 120: combined Bacteria+Archaea domain set (CheckM 207 -> ~104 per bacterium)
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

    /// Returns true if contigs `i` and `j` share at least one single-copy marker gene.
    #[inline]
    pub fn has_conflict(&self, i: usize, j: usize) -> bool {
        if i == j {
            return false;
        }
        let a = &self.contig_markers[i];
        let b = &self.contig_markers[j];
        if a.is_empty() || b.is_empty() {
            return false;
        }
        let (mut ia, mut ib) = (0usize, 0usize);
        while ia < a.len() && ib < b.len() {
            if a[ia] == b[ib] {
                return true;
            } else if a[ia] < b[ib] {
                ia += 1;
            } else {
                ib += 1;
            }
        }
        false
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
    /// and MQ (>=50% C, <=10% X) bins without rewarding low-completeness fragmentation.
    #[inline]
    pub fn bin_quality_score(st: &BinMarkerStats) -> f64 {
        let base = st.completeness - 5.0 * st.contamination;
        if st.completeness >= 0.90 && st.contamination <= 0.05 {
            6.0 + base
        } else if st.completeness >= 0.50 && st.contamination <= 0.10 {
            2.0 + base
        } else if st.contamination <= 0.10 {
            if st.completeness >= 0.35 {
                base.max(0.0) * 0.25
            } else {
                0.0
            }
        } else {
            -st.contamination.min(2.0)
        }
    }
}
