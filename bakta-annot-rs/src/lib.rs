//! `bakta-annot-rs`: Zero-dependency pure-Rust prokaryotic genome & metagenome annotator.

pub mod annotate;
pub mod blosum;
pub mod cds;
pub mod cds_model;
pub mod crispr;
pub mod fasta;
pub mod genetic_code;
pub mod output;
pub mod pipeline;
pub mod rrna;
pub mod rrna_motifs;
pub mod trna;
pub mod zlib;

#[cfg(test)]
mod tests;
