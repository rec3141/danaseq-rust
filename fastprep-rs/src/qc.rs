//! FastQC-style summary statistics and zero-dependency JSON serialization.

use crate::fastq::FastqRecord;

/// Aggregated nucleotide and quality metrics for a set of reads (pre-QC or post-QC).
#[derive(Clone, Debug)]
pub struct ReadMetrics {
    pub reads: u64,
    pub bases: u64,
    pub q20_bases: u64,
    pub q30_bases: u64,
    pub q_sum: u64,
    pub gc_bases: u64,
    pub n_bases: u64,
    pub min_len: u64,
    pub max_len: u64,
    /// Per-read rounded GC percentage histogram (`0..=100`).
    pub gc_hist: [u64; 101],
}

impl Default for ReadMetrics {
    fn default() -> Self {
        Self {
            reads: 0,
            bases: 0,
            q20_bases: 0,
            q30_bases: 0,
            q_sum: 0,
            gc_bases: 0,
            n_bases: 0,
            min_len: u64::MAX,
            max_len: 0,
            gc_hist: [0u64; 101],
        }
    }
}

impl ReadMetrics {
    #[inline]
    pub fn record(&mut self, rec: &FastqRecord) {
        let len = rec.seq.len() as u64;
        self.reads += 1;
        self.bases += len;
        if len < self.min_len {
            self.min_len = len;
        }
        if len > self.max_len {
            self.max_len = len;
        }

        let mut gc = 0u64;
        for &b in &rec.seq {
            match b {
                b'G' | b'C' | b'g' | b'c' => gc += 1,
                b'N' | b'n' => self.n_bases += 1,
                _ => {}
            }
        }
        self.gc_bases += gc;
        if len > 0 {
            let pct = ((gc * 100 + (len / 2)) / len).min(100) as usize;
            self.gc_hist[pct] += 1;
        }

        let mut q20 = 0u64;
        let mut q30 = 0u64;
        let mut qsum = 0u64;
        for &q_ascii in &rec.qual {
            let q = q_ascii.saturating_sub(33) as u64;
            qsum += q;
            if q >= 20 {
                q20 += 1;
                if q >= 30 {
                    q30 += 1;
                }
            }
        }
        self.q20_bases += q20;
        self.q30_bases += q30;
        self.q_sum += qsum;
    }

    pub fn merge(&mut self, other: &ReadMetrics) {
        self.reads += other.reads;
        self.bases += other.bases;
        self.q20_bases += other.q20_bases;
        self.q30_bases += other.q30_bases;
        self.q_sum += other.q_sum;
        self.gc_bases += other.gc_bases;
        self.n_bases += other.n_bases;
        if other.min_len < self.min_len {
            self.min_len = other.min_len;
        }
        if other.max_len > self.max_len {
            self.max_len = other.max_len;
        }
        for i in 0..101 {
            self.gc_hist[i] += other.gc_hist[i];
        }
    }

    pub fn mean_q(&self) -> f64 {
        if self.bases == 0 { 0.0 } else { self.q_sum as f64 / self.bases as f64 }
    }

    pub fn q20_pct(&self) -> f64 {
        if self.bases == 0 { 0.0 } else { 100.0 * self.q20_bases as f64 / self.bases as f64 }
    }

    pub fn q30_pct(&self) -> f64 {
        if self.bases == 0 { 0.0 } else { 100.0 * self.q30_bases as f64 / self.bases as f64 }
    }

    pub fn gc_pct(&self) -> f64 {
        if self.bases == 0 { 0.0 } else { 100.0 * self.gc_bases as f64 / self.bases as f64 }
    }

    pub fn mean_len(&self) -> f64 {
        if self.reads == 0 { 0.0 } else { self.bases as f64 / self.reads as f64 }
    }

    pub fn effective_min_len(&self) -> u64 {
        if self.reads == 0 { 0 } else { self.min_len }
    }
}

/// Insert size histogram up to 1024 bp (bin 1024 accumulates >= 1024 bp).
pub const MAX_INSERT_BIN: usize = 1024;

/// Complete end-to-end preprocessing QC summary across all fused stages.
#[derive(Clone, Debug)]
pub struct QcStats {
    pub raw_pairs: u64,
    pub pair_id_matches: u64,
    pub pair_id_mismatches: u64,
    pub native_illumina_headers: u64,
    pub sra_or_other_headers: u64,

    // Stage 1: Deduplication
    pub pcr_duplicates_removed: u64,
    pub optical_duplicates_removed: u64,
    pub pairs_after_dedupe: u64,

    // Stage 2: Adapter trimming
    pub r1_adapter_trimmed: u64,
    pub r2_adapter_trimmed: u64,
    pub tbo_pairs_trimmed: u64,
    pub tpe_pairs_trimmed: u64,
    pub adapter_bases_trimmed: u64,

    // Stage 3: PhiX / artifact / low-entropy filtering
    pub phix_artifact_pairs_removed: u64,
    pub low_entropy_pairs_removed: u64,
    pub pairs_after_filter: u64,

    // Stage 4: Quality trimming, minlen & quality/N-base filtering
    pub qtrim_bases_trimmed: u64,
    pub minlen_pairs_removed: u64,
    pub low_quality_pairs_removed: u64,
    pub too_many_n_pairs_removed: u64,
    pub pairs_after_qtrim: u64,

    // Stage 5: Optional overlap merging
    pub merged_pairs: u64,
    pub unmerged_pairs: u64,
    pub insert_size_sum: u64,
    pub insert_size_hist: Vec<u64>,

    // FastQC-style pre-QC and post-QC distributions
    pub pre_qc: ReadMetrics,
    pub post_qc: ReadMetrics,
    pub post_merged_qc: ReadMetrics,
}

impl Default for QcStats {
    fn default() -> Self {
        Self {
            raw_pairs: 0,
            pair_id_matches: 0,
            pair_id_mismatches: 0,
            native_illumina_headers: 0,
            sra_or_other_headers: 0,
            pcr_duplicates_removed: 0,
            optical_duplicates_removed: 0,
            pairs_after_dedupe: 0,
            r1_adapter_trimmed: 0,
            r2_adapter_trimmed: 0,
            tbo_pairs_trimmed: 0,
            tpe_pairs_trimmed: 0,
            adapter_bases_trimmed: 0,
            phix_artifact_pairs_removed: 0,
            low_entropy_pairs_removed: 0,
            pairs_after_filter: 0,
            qtrim_bases_trimmed: 0,
            minlen_pairs_removed: 0,
            low_quality_pairs_removed: 0,
            too_many_n_pairs_removed: 0,
            pairs_after_qtrim: 0,
            merged_pairs: 0,
            unmerged_pairs: 0,
            insert_size_sum: 0,
            insert_size_hist: vec![0u64; MAX_INSERT_BIN + 1],
            pre_qc: ReadMetrics::default(),
            post_qc: ReadMetrics::default(),
            post_merged_qc: ReadMetrics::default(),
        }
    }
}

impl QcStats {
    pub fn record_insert_size(&mut self, ins: usize) {
        self.insert_size_sum += ins as u64;
        let bin = ins.min(MAX_INSERT_BIN);
        self.insert_size_hist[bin] += 1;
    }

    pub fn merge(&mut self, other: &QcStats) {
        self.raw_pairs += other.raw_pairs;
        self.pair_id_matches += other.pair_id_matches;
        self.pair_id_mismatches += other.pair_id_mismatches;
        self.native_illumina_headers += other.native_illumina_headers;
        self.sra_or_other_headers += other.sra_or_other_headers;
        self.pcr_duplicates_removed += other.pcr_duplicates_removed;
        self.optical_duplicates_removed += other.optical_duplicates_removed;
        self.pairs_after_dedupe += other.pairs_after_dedupe;
        self.r1_adapter_trimmed += other.r1_adapter_trimmed;
        self.r2_adapter_trimmed += other.r2_adapter_trimmed;
        self.tbo_pairs_trimmed += other.tbo_pairs_trimmed;
        self.tpe_pairs_trimmed += other.tpe_pairs_trimmed;
        self.adapter_bases_trimmed += other.adapter_bases_trimmed;
        self.phix_artifact_pairs_removed += other.phix_artifact_pairs_removed;
        self.low_entropy_pairs_removed += other.low_entropy_pairs_removed;
        self.pairs_after_filter += other.pairs_after_filter;
        self.qtrim_bases_trimmed += other.qtrim_bases_trimmed;
        self.minlen_pairs_removed += other.minlen_pairs_removed;
        self.low_quality_pairs_removed += other.low_quality_pairs_removed;
        self.too_many_n_pairs_removed += other.too_many_n_pairs_removed;
        self.pairs_after_qtrim += other.pairs_after_qtrim;
        self.merged_pairs += other.merged_pairs;
        self.unmerged_pairs += other.unmerged_pairs;
        self.insert_size_sum += other.insert_size_sum;
        for i in 0..=MAX_INSERT_BIN {
            self.insert_size_hist[i] += other.insert_size_hist[i];
        }
        self.pre_qc.merge(&other.pre_qc);
        self.post_qc.merge(&other.post_qc);
        self.post_merged_qc.merge(&other.post_merged_qc);
    }

    fn insert_size_median(&self) -> usize {
        if self.merged_pairs == 0 {
            return 0;
        }
        let target = self.merged_pairs / 2;
        let mut cum = 0u64;
        for (len, &cnt) in self.insert_size_hist.iter().enumerate() {
            cum += cnt;
            if cum > target {
                return len;
            }
        }
        0
    }

    /// Serialize complete QC summary to pretty-printed JSON (zero external dependencies).
    pub fn to_json(&self, wall_secs: f64, threads: usize) -> String {
        let total_dups = self.pcr_duplicates_removed + self.optical_duplicates_removed;
        let dup_rate = ratio(total_dups, self.raw_pairs);
        let adapter_reads = self.r1_adapter_trimmed + self.r2_adapter_trimmed;
        let adapter_hit_rate = ratio(adapter_reads, self.pairs_after_dedupe * 2);
        let phix_rate = ratio(self.phix_artifact_pairs_removed, self.pairs_after_dedupe);
        let low_ent_rate = ratio(self.low_entropy_pairs_removed, self.pairs_after_dedupe);
        let survival_rate = ratio(self.pairs_after_qtrim, self.raw_pairs);
        let merge_rate = ratio(self.merged_pairs, self.pairs_after_qtrim);
        let mean_ins = if self.merged_pairs == 0 {
            0.0
        } else {
            self.insert_size_sum as f64 / self.merged_pairs as f64
        };
        let med_ins = self.insert_size_median();
        let pairs_per_sec = if wall_secs > 0.0 {
            self.raw_pairs as f64 / wall_secs
        } else {
            0.0
        };

        let mut out = String::with_capacity(4096);
        out.push_str("{\n");
        out.push_str("  \"tool\": \"fastprep-rs\",\n");
        out.push_str("  \"version\": \"0.1.0\",\n");
        out.push_str(&format!("  \"threads\": {threads},\n"));
        out.push_str(&format!("  \"wall_secs\": {wall_secs:.4},\n"));
        out.push_str(&format!("  \"pairs_per_sec\": {pairs_per_sec:.2},\n"));
        out.push_str(&format!(
            "  \"m_pairs_per_sec\": {:.6},\n",
            pairs_per_sec / 1e6
        ));

        out.push_str("  \"pair_audit\": {\n");
        out.push_str(&format!("    \"raw_pairs\": {},\n", self.raw_pairs));
        out.push_str(&format!("    \"pair_id_matches\": {},\n", self.pair_id_matches));
        out.push_str(&format!("    \"pair_id_mismatches\": {},\n", self.pair_id_mismatches));
        out.push_str(&format!(
            "    \"native_illumina_headers\": {},\n",
            self.native_illumina_headers
        ));
        out.push_str(&format!(
            "    \"sra_or_other_headers\": {}\n",
            self.sra_or_other_headers
        ));
        out.push_str("  },\n");

        out.push_str("  \"stages\": {\n");
        out.push_str(&format!("    \"raw_pairs\": {},\n", self.raw_pairs));
        out.push_str(&format!(
            "    \"pcr_duplicates_removed\": {},\n",
            self.pcr_duplicates_removed
        ));
        out.push_str(&format!(
            "    \"optical_duplicates_removed\": {},\n",
            self.optical_duplicates_removed
        ));
        out.push_str(&format!("    \"duplication_rate\": {dup_rate:.6},\n"));
        out.push_str(&format!(
            "    \"pairs_after_dedupe\": {},\n",
            self.pairs_after_dedupe
        ));
        out.push_str(&format!(
            "    \"r1_adapter_trimmed\": {},\n",
            self.r1_adapter_trimmed
        ));
        out.push_str(&format!(
            "    \"r2_adapter_trimmed\": {},\n",
            self.r2_adapter_trimmed
        ));
        out.push_str(&format!(
            "    \"tbo_pairs_trimmed\": {},\n",
            self.tbo_pairs_trimmed
        ));
        out.push_str(&format!(
            "    \"tpe_pairs_trimmed\": {},\n",
            self.tpe_pairs_trimmed
        ));
        out.push_str(&format!(
            "    \"adapter_bases_trimmed\": {},\n",
            self.adapter_bases_trimmed
        ));
        out.push_str(&format!("    \"adapter_hit_rate\": {adapter_hit_rate:.6},\n"));
        out.push_str(&format!(
            "    \"phix_artifact_pairs_removed\": {},\n",
            self.phix_artifact_pairs_removed
        ));
        out.push_str(&format!("    \"phix_artifact_hit_rate\": {phix_rate:.6},\n"));
        out.push_str(&format!(
            "    \"low_entropy_pairs_removed\": {},\n",
            self.low_entropy_pairs_removed
        ));
        out.push_str(&format!("    \"low_entropy_rate\": {low_ent_rate:.6},\n"));
        out.push_str(&format!(
            "    \"pairs_after_filter\": {},\n",
            self.pairs_after_filter
        ));
        out.push_str(&format!(
            "    \"qtrim_bases_trimmed\": {},\n",
            self.qtrim_bases_trimmed
        ));
        out.push_str(&format!(
            "    \"minlen_pairs_removed\": {},\n",
            self.minlen_pairs_removed
        ));
        out.push_str(&format!(
            "    \"low_quality_pairs_removed\": {},\n",
            self.low_quality_pairs_removed
        ));
        out.push_str(&format!(
            "    \"too_many_n_pairs_removed\": {},\n",
            self.too_many_n_pairs_removed
        ));
        out.push_str(&format!(
            "    \"pairs_after_qtrim\": {},\n",
            self.pairs_after_qtrim
        ));
        out.push_str(&format!("    \"pair_survival_rate\": {survival_rate:.6},\n"));
        out.push_str(&format!("    \"merged_pairs\": {},\n", self.merged_pairs));
        out.push_str(&format!("    \"unmerged_pairs\": {},\n", self.unmerged_pairs));
        out.push_str(&format!("    \"merge_rate\": {merge_rate:.6},\n"));
        out.push_str(&format!("    \"insert_size_mean\": {mean_ins:.2},\n"));
        out.push_str(&format!("    \"insert_size_median\": {med_ins}\n"));
        out.push_str("  },\n");

        out.push_str("  \"pre_qc\": ");
        write_metrics_json(&mut out, &self.pre_qc, "  ");
        out.push_str(",\n");

        out.push_str("  \"post_qc_paired\": ");
        write_metrics_json(&mut out, &self.post_qc, "  ");
        out.push_str(",\n");

        out.push_str("  \"post_qc_merged\": ");
        write_metrics_json(&mut out, &self.post_merged_qc, "  ");
        out.push_str(",\n");

        // Compact non-zero insert size histogram
        out.push_str("  \"insert_size_histogram\": {");
        let mut first = true;
        for (len, &cnt) in self.insert_size_hist.iter().enumerate() {
            if cnt > 0 {
                if !first {
                    out.push(',');
                }
                first = false;
                out.push_str(&format!("\"{len}\":{cnt}"));
            }
        }
        out.push_str("}\n");
        out.push_str("}\n");
        out
    }
}

fn write_metrics_json(out: &mut String, m: &ReadMetrics, indent: &str) {
    out.push_str("{\n");
    out.push_str(&format!("{indent}  \"reads\": {},\n", m.reads));
    out.push_str(&format!("{indent}  \"bases\": {},\n", m.bases));
    out.push_str(&format!("{indent}  \"q20_pct\": {:.4},\n", m.q20_pct()));
    out.push_str(&format!("{indent}  \"q30_pct\": {:.4},\n", m.q30_pct()));
    out.push_str(&format!("{indent}  \"mean_q\": {:.4},\n", m.mean_q()));
    out.push_str(&format!("{indent}  \"gc_pct\": {:.4},\n", m.gc_pct()));
    out.push_str(&format!("{indent}  \"n_bases\": {},\n", m.n_bases));
    out.push_str(&format!(
        "{indent}  \"len_min\": {},\n",
        m.effective_min_len()
    ));
    out.push_str(&format!("{indent}  \"len_mean\": {:.2},\n", m.mean_len()));
    out.push_str(&format!("{indent}  \"len_max\": {},\n", m.max_len));
    out.push_str(&format!("{indent}  \"gc_hist_0_to_100\": ["));
    for (i, &c) in m.gc_hist.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push_str(&c.to_string());
    }
    out.push_str("]\n");
    out.push_str(&format!("{indent}}}"));
}

#[inline]
fn ratio(num: u64, den: u64) -> f64 {
    if den == 0 {
        0.0
    } else {
        num as f64 / den as f64
    }
}
