//! Zero-dependency persistent scoped worker pool using a lock-free spin-then-park
//! generation barrier for low-latency data-parallel loops.

use std::hint::spin_loop;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};

/// Thin `Sync` wrapper for disjoint per-worker mutable raw-pointer access inside `WorkerPool::run`.
#[derive(Clone, Copy)]
pub struct SyncMutPtr<T>(*mut T);

unsafe impl<T: Send> Send for SyncMutPtr<T> {}
unsafe impl<T: Send> Sync for SyncMutPtr<T> {}

impl<T> SyncMutPtr<T> {
    #[inline]
    pub fn new(ptr: *mut T) -> Self {
        Self(ptr)
    }

    #[inline]
    pub fn as_ptr(&self) -> *mut T {
        self.0
    }
}

const SPIN_ITERS: usize = 40_000;

struct PoolShared {
    generation: AtomicUsize,
    active_bg: AtomicUsize,
    done_count: AtomicUsize,
    sleeping: AtomicUsize,
    shutdown: AtomicBool,
    panicked: AtomicBool,
    job_fn: AtomicUsize,
    job_ctx: AtomicUsize,
    mu: Mutex<()>,
    cv: Condvar,
}

/// Persistent thread pool that executes worker `0` on the calling thread and
/// workers `1..n_threads` on reusable background OS threads.
pub struct WorkerPool {
    n_threads: usize,
    shared: Arc<PoolShared>,
    handles: Vec<JoinHandle<()>>,
}

struct WaitGuard<'a> {
    shared: &'a PoolShared,
    n_bg: usize,
}

impl<'a> Drop for WaitGuard<'a> {
    fn drop(&mut self) {
        let mut spins = 0usize;
        while self.shared.done_count.load(Ordering::Acquire) < self.n_bg {
            if spins < 100_000 {
                spin_loop();
                spins += 1;
            } else {
                thread::yield_now();
            }
        }
    }
}

impl WorkerPool {
    /// Create a worker pool with `n_threads` total execution lanes (including caller).
    pub fn new(n_threads: usize) -> Self {
        let n_threads = n_threads.max(1);
        let shared = Arc::new(PoolShared {
            generation: AtomicUsize::new(0),
            active_bg: AtomicUsize::new(0),
            done_count: AtomicUsize::new(0),
            sleeping: AtomicUsize::new(0),
            shutdown: AtomicBool::new(false),
            panicked: AtomicBool::new(false),
            job_fn: AtomicUsize::new(0),
            job_ctx: AtomicUsize::new(0),
            mu: Mutex::new(()),
            cv: Condvar::new(),
        });

        let n_bg = n_threads - 1;
        let mut handles = Vec::with_capacity(n_bg);
        for tid in 1..=n_bg {
            let st = Arc::clone(&shared);
            let h = thread::spawn(move || worker_loop(tid, st));
            handles.push(h);
        }

        Self {
            n_threads,
            shared,
            handles,
        }
    }

    #[inline]
    pub fn num_threads(&self) -> usize {
        self.n_threads
    }

    /// Execute `f(tid)` for `tid` in `0..active` where `active = n_active.clamp(1, self.n_threads)`.
    /// Blocks until all workers complete before returning.
    pub fn run<F>(&mut self, n_active: usize, f: F)
    where
        F: Fn(usize) + Sync,
    {
        let active = n_active.min(self.n_threads).max(1);
        if active <= 1 || self.handles.is_empty() {
            f(0);
            return;
        }

        fn trampoline<F: Fn(usize) + Sync>(ctx: *const (), tid: usize) {
            let func = unsafe { &*(ctx as *const F) };
            func(tid);
        }

        let n_bg = self.handles.len();
        self.shared
            .job_fn
            .store(trampoline::<F> as *const () as usize, Ordering::Relaxed);
        self.shared
            .job_ctx
            .store(&f as *const F as usize, Ordering::Relaxed);
        self.shared.active_bg.store(active - 1, Ordering::Relaxed);
        self.shared.done_count.store(0, Ordering::Relaxed);
        self.shared.panicked.store(false, Ordering::Relaxed);

        let next_gen = self.shared.generation.load(Ordering::Relaxed) + 1;
        self.shared.generation.store(next_gen, Ordering::SeqCst);

        if self.shared.sleeping.load(Ordering::SeqCst) > 0 {
            let _guard = self.shared.mu.lock().unwrap();
            self.shared.cv.notify_all();
        }

        {
            let _wait = WaitGuard {
                shared: &self.shared,
                n_bg,
            };
            f(0);
        }

        if self.shared.panicked.load(Ordering::Acquire) {
            panic!("worker thread panicked inside WorkerPool::run");
        }
    }
}

impl Drop for WorkerPool {
    fn drop(&mut self) {
        if self.handles.is_empty() {
            return;
        }
        self.shared.shutdown.store(true, Ordering::SeqCst);
        {
            let _guard = self.shared.mu.lock().unwrap();
            self.shared.cv.notify_all();
        }
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

fn worker_loop(tid: usize, shared: Arc<PoolShared>) {
    let mut my_gen = 0usize;
    loop {
        let mut cur_gen = shared.generation.load(Ordering::Acquire);
        if cur_gen == my_gen {
            for _ in 0..SPIN_ITERS {
                spin_loop();
                cur_gen = shared.generation.load(Ordering::Acquire);
                if cur_gen != my_gen || shared.shutdown.load(Ordering::Acquire) {
                    break;
                }
            }
        }
        if cur_gen == my_gen && !shared.shutdown.load(Ordering::Acquire) {
            let mut guard = shared.mu.lock().unwrap();
            shared.sleeping.fetch_add(1, Ordering::SeqCst);
            while shared.generation.load(Ordering::SeqCst) == my_gen
                && !shared.shutdown.load(Ordering::SeqCst)
            {
                guard = shared.cv.wait(guard).unwrap();
            }
            shared.sleeping.fetch_sub(1, Ordering::SeqCst);
            drop(guard);
            cur_gen = shared.generation.load(Ordering::Acquire);
        }
        if shared.shutdown.load(Ordering::Acquire) && cur_gen == my_gen {
            break;
        }
        my_gen = cur_gen;

        let active_bg = shared.active_bg.load(Ordering::Relaxed);
        if tid <= active_bg {
            let fn_ptr: fn(*const (), usize) =
                unsafe { std::mem::transmute(shared.job_fn.load(Ordering::Relaxed)) };
            let ctx = shared.job_ctx.load(Ordering::Relaxed) as *const ();
            let res = catch_unwind(AssertUnwindSafe(|| fn_ptr(ctx, tid)));
            if res.is_err() {
                shared.panicked.store(true, Ordering::Release);
            }
        }
        shared.done_count.fetch_add(1, Ordering::Release);
    }
}
