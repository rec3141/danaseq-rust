//! `orfcall-rs`: zero-dependency pure-Rust metagenomic prokaryotic gene caller
//! with Prodigal 2.6.3 metagenomic parity and native multi-genetic-code
//! (`11`, `4`, `15`, `25`, `111`, `--auto-code`) support.

pub mod dp;
pub mod fasta;
pub mod genetic_code;
pub mod model;
pub mod output;
pub mod prodigal_meta;
pub mod prodigal_models;
pub mod zlib;
