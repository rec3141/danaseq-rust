//! Command-line entry point for `quast-rs`.

use std::env;
use std::process;

use quast_rs::cli::parse_args;
use quast_rs::run_pipeline;

fn main() {
    let cfg = match parse_args(env::args()) {
        Ok(Some(c)) => c,
        Ok(None) => return,
        Err(msg) => {
            eprintln!("error: {}", msg);
            process::exit(2);
        }
    };

    if let Err(err) = run_pipeline(&cfg) {
        eprintln!("error: {}", err);
        process::exit(1);
    }
}
