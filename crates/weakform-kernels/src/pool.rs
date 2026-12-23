//! Threads that wait for work, which takes much less time than starting new ones.

use std::any::Any;
use std::mem::{MaybeUninit, transmute};
use std::num::NonZero;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, OnceLock, PoisonError};
use std::thread;
use std::time::Duration;

/// Number of times a thread looks for work before it sleeps.
const PATIENCE: usize = 2000;
/// Longest sleep of a thread that waits for something else than work.
const NAP: Duration = Duration::from_micros(200);

/// Work that is divided into numbered tasks.
struct Job {
    /// Only valid until all tasks are finished, see [`run`].
    work: *const (dyn Fn(usize) + Sync),
    count: usize,
    next: AtomicUsize,
    finished: AtomicUsize,
    panic: Mutex<Option<Box<dyn Any + Send>>>,
}

// SAFETY: `work` can be shared between threads because it is `Sync`, and everything
// else is `Send` and `Sync` by itself.
unsafe impl Send for Job {}
// SAFETY: As above.
unsafe impl Sync for Job {}

impl Job {
    /// Runs one task if there is one left.
    fn help(&self) -> bool {
        // The check first keeps the counter from overflowing.
        if self.next.load(Ordering::Relaxed) >= self.count {
            return false;
        }
        let index = self.next.fetch_add(1, Ordering::Relaxed);
        if index >= self.count {
            return false;
        }
        // SAFETY: This task is not finished, so `run` has not returned yet and still
        // borrows the function.
        let work = unsafe { &*self.work };
        if let Err(panic) = catch_unwind(AssertUnwindSafe(|| work(index))) {
            lock(&self.panic).get_or_insert(panic);
        }
        // Makes the results visible to the thread that sees the last task finish.
        self.finished.fetch_add(1, Ordering::Release);
        true
    }

    fn is_finished(&self) -> bool {
        self.finished.load(Ordering::Acquire) == self.count
    }
}

struct Pool {
    /// Jobs that may have tasks left, the latest at the end.
    jobs: Mutex<Vec<Arc<Job>>>,
    /// Number of `jobs`, which can be read without the lock.
    count: AtomicUsize,
    added: Condvar,
}

/// Tasks run outside of any lock, so a panic never leaves a value half changed.
fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Number of threads used for parallel work.
pub fn thread_count() -> usize {
    static COUNT: OnceLock<usize> = OnceLock::new();
    *COUNT.get_or_init(|| thread::available_parallelism().map_or(1, NonZero::get))
}

fn pool() -> &'static Pool {
    static POOL: OnceLock<Pool> = OnceLock::new();
    static STARTED: OnceLock<()> = OnceLock::new();
    let pool = POOL.get_or_init(|| Pool {
        jobs: Mutex::new(Vec::new()),
        count: AtomicUsize::new(0),
        added: Condvar::new(),
    });
    STARTED.get_or_init(|| {
        for _ in 1..thread_count() {
            // Without the thread, the others do its work.
            let _ = thread::Builder::new()
                .name("weakform worker".to_owned())
                .spawn(|| pool.serve());
        }
    });
    pool
}

impl Pool {
    fn find(&self) -> Option<Arc<Job>> {
        if self.count.load(Ordering::Relaxed) == 0 {
            return None;
        }
        // Nested jobs come last. Others wait for them, so they are the most urgent.
        let jobs = lock(&self.jobs);
        let has_tasks = |job: &&Arc<Job>| job.next.load(Ordering::Relaxed) < job.count;
        jobs.iter().rev().find(has_tasks).cloned()
    }

    fn serve(&self) {
        loop {
            let mut idle = 0;
            while idle < PATIENCE {
                match self.find() {
                    Some(job) => {
                        while job.help() {}
                        idle = 0;
                    }
                    None => {
                        idle += 1;
                        std::hint::spin_loop();
                    }
                }
            }
            let jobs = lock(&self.jobs);
            if jobs.is_empty() {
                drop(
                    self.added
                        .wait(jobs)
                        .unwrap_or_else(PoisonError::into_inner),
                );
            } else {
                // All tasks are taken, but nested ones may follow.
                drop(self.added.wait_timeout(jobs, NAP));
            }
        }
    }
}

/// Calls `work` with all numbers below `count`, on several threads at once.
///
/// Returns when all calls have finished. Tasks may call this function themselves.
pub fn run(count: usize, work: &(dyn Fn(usize) + Sync)) {
    if count <= 1 || thread_count() == 1 {
        (0..count).for_each(work);
        return;
    }
    // SAFETY: Only the lifetime changes. The function is called by tasks alone, and
    // this function does not return before all of them are finished.
    let work: *const (dyn Fn(usize) + Sync) = unsafe {
        transmute::<*const (dyn Fn(usize) + Sync + '_), *const (dyn Fn(usize) + Sync + 'static)>(
            work,
        )
    };
    let job = Arc::new(Job {
        work,
        count,
        next: AtomicUsize::new(0),
        finished: AtomicUsize::new(0),
        panic: Mutex::new(None),
    });
    let pool = pool();
    {
        let mut jobs = lock(&pool.jobs);
        jobs.push(job.clone());
        pool.count.store(jobs.len(), Ordering::Relaxed);
    }
    pool.added.notify_all();
    while job.help() {}
    let mut attempts = 0;
    while !job.is_finished() {
        attempts += 1;
        if attempts < PATIENCE {
            std::hint::spin_loop();
        } else {
            thread::yield_now();
        }
    }
    {
        let mut jobs = lock(&pool.jobs);
        jobs.retain(|other| !Arc::ptr_eq(other, &job));
        pool.count.store(jobs.len(), Ordering::Relaxed);
    }
    let panic = lock(&job.panic).take();
    if let Some(panic) = panic {
        resume_unwind(panic);
    }
}

/// Helps with the work of other threads as long as `condition` holds.
///
/// This is meant for tasks that have to wait for the results of others.
pub fn help_while(condition: impl Fn() -> bool) {
    let pool = pool();
    let mut idle = 0;
    while condition() {
        let helped = pool.find().is_some_and(|job| job.help());
        if helped {
            idle = 0;
            continue;
        }
        idle += 1;
        if idle < PATIENCE {
            std::hint::spin_loop();
        } else {
            thread::sleep(NAP / 4);
        }
    }
}

/// A pointer that tasks on several threads use for different parts of a slice.
struct Shared<T>(*mut T);

// SAFETY: The tasks access separate parts, as if these were sent to their threads.
unsafe impl<T: Send> Sync for Shared<T> {}

impl<T> Shared<T> {
    fn get(&self) -> *mut T {
        self.0
    }
}

/// Calls `work` for all consecutive parts of a slice with a length of `size`, which
/// only the last one may fall short of. The first argument is the number of the part.
pub fn for_each_chunk<T: Send>(
    values: &mut [T],
    size: usize,
    work: impl Fn(usize, &mut [T]) + Sync,
) {
    assert!(size > 0, "parts must not be empty");
    let length = values.len();
    let shared = Shared(values.as_mut_ptr());
    run(length.div_ceil(size), &|index| {
        let start = index * size;
        let count = size.min(length - start);
        // SAFETY: The range is inside of the slice, and those of other tasks do not
        // overlap with it. The slice is borrowed until all tasks are finished.
        let part = unsafe { std::slice::from_raw_parts_mut(shared.get().add(start), count) };
        work(index, part);
    });
}

/// The results of `compute` for all numbers below `count`.
pub fn map<T: Send>(count: usize, compute: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let mut results: Vec<MaybeUninit<T>> = (0..count).map(|_| MaybeUninit::uninit()).collect();
    // If a task panics, the results of the others are leaked, which is safe.
    for_each_chunk(&mut results, 1, |index, result| {
        result[0].write(compute(index));
    });
    results
        .into_iter()
        // SAFETY: Every task has written its result, or the call above has panicked.
        .map(|result| unsafe { result.assume_init() })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nested_jobs_compute_everything_once() {
        for _ in 0..50 {
            let sums = map(20, |i| {
                let mut values = vec![0usize; 1000];
                for_each_chunk(&mut values, 7, |part, values| {
                    for (offset, value) in values.iter_mut().enumerate() {
                        *value += i * (part * 7 + offset);
                    }
                });
                values.iter().sum::<usize>()
            });
            let expected: Vec<usize> = (0..20).map(|i| i * 999 * 500).collect();
            assert_eq!(sums, expected);
        }
    }

    #[test]
    fn waiting_tasks_help_others() {
        let done = AtomicUsize::new(0);
        // More tasks that wait than there are threads.
        run(2 * thread_count() + 1, &|index| {
            if index == 2 * thread_count() {
                let work = |_| {
                    done.fetch_add(1, Ordering::Relaxed);
                };
                run(100, &work);
            } else {
                help_while(|| done.load(Ordering::Relaxed) < 100);
            }
        });
        assert_eq!(done.load(Ordering::Relaxed), 100);
    }

    #[test]
    fn panics_reach_the_caller() {
        let result = catch_unwind(|| run(10, &|i| assert!(i != 7, "seven")));
        assert!(result.is_err());
        assert_eq!(map(3, |i| i), [0, 1, 2]);
    }
}
