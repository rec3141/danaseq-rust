//! Zero-dependency pure-Rust replacement for KofamScan (`kofam`), eggNOG-mapper (`emapper`),
//! and KEGG-Decoder (`kegg-decoder`) with standalone inline SVG heatmap generation.

pub mod dp;
pub mod emapper;
pub mod fasta;
pub mod hmm;
pub mod kegg_decoder;
pub mod kegg_decoder_db;
pub mod kofam;
pub mod protsearch;
pub mod zlib;
