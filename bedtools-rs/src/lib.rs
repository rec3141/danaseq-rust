//! Core library for `bedtools-rs`: zero-dependency genomic interval algebra and BAM/FASTA engine.

pub mod bam;
pub mod cmd_closest;
pub mod cmd_complement;
pub mod cmd_coverage;
pub mod cmd_genomecov;
pub mod cmd_getfasta;
pub mod cmd_intersect;
pub mod cmd_maskfasta;
pub mod cmd_merge;
pub mod cmd_slop_flank;
pub mod cmd_sort;
pub mod cmd_subtract;
pub mod fasta;
pub mod io_util;
pub mod record;
