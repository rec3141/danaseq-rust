//! Subprocess execution with exact per-child wall time, CPU time, and peak RSS telemetry.

use std::fs::{self, File};
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::Instant;

#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Timeval {
    tv_sec: i64,
    tv_usec: i64,
}

#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Rusage {
    ru_utime: Timeval,
    ru_stime: Timeval,
    ru_maxrss: i64,
    ru_ixrss: i64,
    ru_idrss: i64,
    ru_isrss: i64,
    ru_minflt: i64,
    ru_majflt: i64,
    ru_nswap: i64,
    ru_inblock: i64,
    ru_oublock: i64,
    ru_msgsnd: i64,
    ru_msgrcv: i64,
    ru_nsignals: i64,
    ru_nvcsw: i64,
    ru_nivcsw: i64,
}

const RUSAGE_SELF: i32 = 0;

extern "C" {
    fn wait4(pid: i32, status: *mut i32, options: i32, rusage: *mut Rusage) -> i32;
    fn getrusage(who: i32, usage: *mut Rusage) -> i32;
}

fn timeval_to_secs(tv: Timeval) -> f64 {
    (tv.tv_sec as f64) + (tv.tv_usec as f64) * 1e-6
}

fn self_rusage() -> Option<(f64, f64, u64)> {
    let mut rusage = Rusage::default();
    let ret = unsafe { getrusage(RUSAGE_SELF, &mut rusage) };
    if ret == 0 {
        Some((
            timeval_to_secs(rusage.ru_utime),
            timeval_to_secs(rusage.ru_stime),
            rusage.ru_maxrss.max(0) as u64,
        ))
    } else {
        None
    }
}

/// Resource and timing metrics captured for a single subprocess stage.
#[derive(Debug, Clone)]
pub struct StageRecord {
    pub name: String,
    pub tool: String,
    pub command: Vec<String>,
    pub status: String,
    pub exit_code: i32,
    pub wall_sec: f64,
    pub user_sec: f64,
    pub sys_sec: f64,
    pub peak_rss_kb: u64,
    pub peak_rss_mb: f64,
    pub log_path: Option<String>,
    pub note: Option<String>,
}

/// Runs an external command, redirecting stdout and stderr to `log_path`, and reaps it
/// via Linux `wait4` to capture exact per-child peak RSS (KiB) and CPU time.
pub fn run_stage(
    name: &str,
    tool: &str,
    program: &Path,
    args: &[String],
    log_path: &Path,
) -> Result<StageRecord, String> {
    if let Some(parent) = log_path.parent() {
        fs::create_dir_all(parent)
            .map_err(|e| format!("failed to create log dir {}: {}", parent.display(), e))?;
    }
    let out_file = File::create(log_path)
        .map_err(|e| format!("failed to create log {}: {}", log_path.display(), e))?;
    let err_file = out_file
        .try_clone()
        .map_err(|e| format!("failed to clone log handle {}: {}", log_path.display(), e))?;

    let mut full_cmd = Vec::with_capacity(args.len() + 1);
    full_cmd.push(program.display().to_string());
    full_cmd.extend(args.iter().cloned());

    let t0 = Instant::now();
    let mut cmd = Command::new(program);
    cmd.args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::from(out_file))
        .stderr(Stdio::from(err_file));

    let child = cmd
        .spawn()
        .map_err(|e| format!("failed to spawn {}: {}", program.display(), e))?;
    let pid = child.id() as i32;

    let mut status_raw: i32 = 0;
    let mut rusage = Rusage::default();
    let ret = unsafe { wait4(pid, &mut status_raw, 0, &mut rusage) };
    let wall_sec = t0.elapsed().as_secs_f64();

    if ret < 0 {
        return Err(format!(
            "wait4 failed for {} (pid {}): {}",
            name,
            pid,
            std::io::Error::last_os_error()
        ));
    }

    // Decode POSIX wait status: normal exit vs signal termination.
    let exit_code = if (status_raw & 0x7f) == 0 {
        (status_raw >> 8) & 0xff
    } else {
        128 + (status_raw & 0x7f)
    };

    let user_sec = timeval_to_secs(rusage.ru_utime);
    let sys_sec = timeval_to_secs(rusage.ru_stime);
    let peak_rss_kb = rusage.ru_maxrss.max(0) as u64;
    let peak_rss_mb = (peak_rss_kb as f64) / 1024.0;

    let status = if exit_code == 0 { "ok" } else { "failed" }.to_string();

    Ok(StageRecord {
        name: name.to_string(),
        tool: tool.to_string(),
        command: full_cmd,
        status,
        exit_code,
        wall_sec,
        user_sec,
        sys_sec,
        peak_rss_kb,
        peak_rss_mb,
        log_path: Some(log_path.display().to_string()),
        note: None,
    })
}

/// Captures wall clock and `getrusage(RUSAGE_SELF)` CPU deltas around an in-process step.
#[derive(Debug, Clone, Copy)]
pub struct InProcessTimer {
    start_wall: Instant,
    start_cpu: Option<(f64, f64)>,
}

impl InProcessTimer {
    /// Records the start wall time and current process user/system CPU times.
    pub fn start() -> Self {
        let start_cpu = self_rusage().map(|(u, s, _)| (u, s));
        Self {
            start_wall: Instant::now(),
            start_cpu,
        }
    }

    /// Finalizes a stage record using measured `getrusage(RUSAGE_SELF)` user/sys CPU deltas
    /// and a single `VmHWM` read (falling back to `ru_maxrss` when `/proc/self/status` is unavailable).
    pub fn finish(self, name: &str, tool: &str, note: Option<String>) -> StageRecord {
        let wall_sec = self.start_wall.elapsed().as_secs_f64();
        let end_ru = self_rusage();
        let (user_sec, sys_sec) = match (self.start_cpu, end_ru) {
            (Some((u0, s0)), Some((u1, s1, _))) => ((u1 - u0).max(0.0), (s1 - s0).max(0.0)),
            _ => (0.0, 0.0),
        };
        let mut peak_rss_kb = read_self_vmhwm_kb();
        if peak_rss_kb == 0 {
            if let Some((_, _, maxrss)) = end_ru {
                peak_rss_kb = maxrss;
            }
        }
        let peak_rss_mb = (peak_rss_kb as f64) / 1024.0;
        StageRecord {
            name: name.to_string(),
            tool: tool.to_string(),
            command: vec![format!("danaseq-rs::{}", name)],
            status: "ok".to_string(),
            exit_code: 0,
            wall_sec,
            user_sec,
            sys_sec,
            peak_rss_kb,
            peak_rss_mb,
            log_path: None,
            note,
        }
    }
}

/// Reads current process high-water mark RSS (VmHWM) from `/proc/self/status` in KiB.
pub fn read_self_vmhwm_kb() -> u64 {
    if let Ok(text) = fs::read_to_string("/proc/self/status") {
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(tok) = rest.split_whitespace().next() {
                    if let Ok(kb) = tok.parse::<u64>() {
                        return kb;
                    }
                }
            }
        }
    }
    0
}
