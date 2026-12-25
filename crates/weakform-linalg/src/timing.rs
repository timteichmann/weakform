//! Measures where a calculation spends its time.

use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

/// A part of a calculation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    /// Integrals over the mesh.
    Assembly,
    /// Finding the best order of elimination.
    Analysis,
    /// Exact or approximate factorization.
    Factorization,
    /// Solutions with given factors, and iterations.
    Solution,
}

const PHASES: [Phase; 4] = [
    Phase::Assembly,
    Phase::Analysis,
    Phase::Factorization,
    Phase::Solution,
];

/// Nanoseconds spent in each phase since the start of the program.
static TIMES: [AtomicU64; PHASES.len()] = [const { AtomicU64::new(0) }; PHASES.len()];

/// How often each phase has run since the start of the program.
static COUNTS: [AtomicU64; PHASES.len()] = [const { AtomicU64::new(0) }; PHASES.len()];

/// Runs `work` and adds its duration to a phase.
///
/// Phases should not be nested, or the time counts for both.
pub fn timed<T>(phase: Phase, work: impl FnOnce() -> T) -> T {
    let start = Instant::now();
    let result = work();
    let nanoseconds = u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX);
    TIMES[phase as usize].fetch_add(nanoseconds, Ordering::Relaxed);
    COUNTS[phase as usize].fetch_add(1, Ordering::Relaxed);
    result
}

/// The time spent in each phase since the start of the program, and how often it has run.
pub fn phase_times() -> [(Phase, Duration, u64); PHASES.len()] {
    PHASES.map(|phase| {
        let time = TIMES[phase as usize].load(Ordering::Relaxed);
        let count = COUNTS[phase as usize].load(Ordering::Relaxed);
        (phase, Duration::from_nanos(time), count)
    })
}
