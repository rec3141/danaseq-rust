mod assemble;
mod cli;
mod correct;
mod io;
mod kmer;
mod norm;
mod sketch;
#[cfg(test)]
mod tests;

use std::time::Instant;

use crate::cli::{parse_args, Config, Mode};
use crate::kmer::{Kmer256, KmerWord};

fn dispatch_mode<K: KmerWord>(cfg: &Config, t0: Instant) -> std::io::Result<()> {
    match cfg.mode {
        Mode::Norm => {
            let st = norm::run_norm::<K>(cfg)?;
            if !cfg.quiet {
                let dt = t0.elapsed().as_secs_f64();
                let keep_pct = if st.reads_in > 0 {
                    100.0 * (st.reads_out as f64) / (st.reads_in as f64)
                } else {
                    0.0
                };
                let mreads_s = if dt > 0.0 {
                    (st.reads_in as f64) / 1e6 / dt
                } else {
                    0.0
                };
                eprintln!(
                    "[bbnorm-rs:norm] k={} target={} min={} mem={}MB threads={} | reads_in={} reads_out={} ({:.2}%) dropped_low={} dropped_high={} corrected_bases={} | {:.3}s ({:.3} M reads/s)",
                    cfg.k,
                    cfg.target,
                    cfg.min_depth,
                    cfg.mem_mb,
                    cfg.threads,
                    st.reads_in,
                    st.reads_out,
                    keep_pct,
                    st.dropped_low_depth,
                    st.dropped_high_depth,
                    st.bases_corrected,
                    dt,
                    mreads_s
                );
            }
        }
        Mode::Correct => {
            let st = correct::run_correct::<K>(cfg)?;
            if !cfg.quiet {
                let dt = t0.elapsed().as_secs_f64();
                let mreads_s = if dt > 0.0 {
                    (st.reads_total as f64) / 1e6 / dt
                } else {
                    0.0
                };
                eprintln!(
                    "[bbnorm-rs:correct] k={} minsolid={} ratio={:.1} mem={}MB threads={} | reads={} reads_corrected={} bases_corrected={} | {:.3}s ({:.3} M reads/s)",
                    cfg.k,
                    cfg.min_solid,
                    cfg.err_ratio,
                    cfg.mem_mb,
                    cfg.threads,
                    st.reads_total,
                    st.reads_corrected,
                    st.bases_corrected,
                    dt,
                    mreads_s
                );
            }
        }
        Mode::Assemble => {
            let st = assemble::run_assemble::<K>(cfg)?;
            if !cfg.quiet {
                let dt = t0.elapsed().as_secs_f64();
                eprintln!(
                    "[bbnorm-rs:assemble] k={} minsolid={} mincontig={} mem={}MB threads={} | reads_in={} solid_kmers={}->{} tips_clipped={} bubbles_popped={} contigs={} total_bp={} N50={} max={} | {:.3}s",
                    cfg.k,
                    cfg.min_solid,
                    cfg.min_contig,
                    cfg.mem_mb,
                    cfg.threads,
                    st.reads_in,
                    st.solid_kmers_initial,
                    st.solid_kmers_final,
                    st.tips_clipped,
                    st.bubbles_popped,
                    st.contigs_out,
                    st.total_bp,
                    st.n50,
                    st.max_contig,
                    dt
                );
            }
        }
    }
    Ok(())
}

fn main() {
    let t0 = Instant::now();
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("[bbnorm-rs] Error: {e}");
            std::process::exit(2);
        }
    };

    let res = if cfg.k <= u64::MAX_K {
        dispatch_mode::<u64>(&cfg, t0)
    } else if cfg.k <= u128::MAX_K {
        dispatch_mode::<u128>(&cfg, t0)
    } else {
        dispatch_mode::<Kmer256>(&cfg, t0)
    };

    if let Err(e) = res {
        eprintln!("[bbnorm-rs] Fatal ({}) error: {e}", cfg.mode.as_str());
        std::process::exit(1);
    }
}
