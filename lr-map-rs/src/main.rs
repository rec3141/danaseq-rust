//! CLI entrypoint for `lr-map-rs`.

use std::process::ExitCode;

use lr_map_rs::cli::parse_args;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let cfg = match parse_args(&args) {
        Ok(Some(c)) => c,
        Ok(None) => return ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("[ERROR] {}", e);
            return ExitCode::FAILURE;
        }
    };

    if let Err(e) = lr_map_rs::run(&cfg) {
        eprintln!("[ERROR] {}", e);
        return ExitCode::FAILURE;
    }
    ExitCode::SUCCESS
}
