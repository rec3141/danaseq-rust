//! `vizprep-rs`: zero-dependency pure-Rust visualization preprocessing,
//! canonical tetramer/pentamer CLR + PCA/t-SNE projection, and RNA expression
//! summary suite for `danaSeq`.

mod io;
mod json;
mod mag_viz;
mod rna_viz;
mod tetramer;

use std::env;

fn print_top_help() {
    eprintln!(
        "vizprep-rs {} — zero-dependency visualization preprocessing & k-mer projection suite\n\
         \n\
         Usage: vizprep-rs <SUBCOMMAND> [OPTIONS]\n\
         \n\
         Subcommands:\n\
           mag-viz    Ingest danaSeq MAG results in parallel -> JSON bundles + unbinned star-metrics\n\
           tetramer   Stream canonical 4-mer (136) / 5-mer (512) freqs + CLR + PCA/Barnes-Hut t-SNE\n\
           rna-viz    Summarize featureCounts/featcount-rs counts + TPM + annotations -> RNA viewer JSONs\n\
         \n\
         Run `vizprep-rs <SUBCOMMAND> --help` for subcommand options.",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_top_help();
        std::process::exit(1);
    }

    let sub = args[1].as_str();
    let rest = &args[2..];

    let res: Result<(), String> = match sub {
        "-h" | "--help" | "help" => {
            print_top_help();
            return;
        }
        "-V" | "--version" => {
            println!("vizprep-rs {}", env!("CARGO_PKG_VERSION"));
            return;
        }
        "mag-viz" => mag_viz::parse_mag_viz_args(rest).and_then(|c| mag_viz::run_mag_viz(&c)),
        "tetramer" => tetramer::parse_tetramer_args(rest).and_then(|c| tetramer::run_tetramer(&c)),
        "rna-viz" => rna_viz::parse_rna_viz_args(rest).and_then(|c| rna_viz::run_rna_viz(&c)),
        other => Err(format!("unknown subcommand '{other}' (expected mag-viz|tetramer|rna-viz)")),
    };

    if let Err(msg) = res {
        eprintln!("[vizprep-rs] ERROR: {msg}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests;
