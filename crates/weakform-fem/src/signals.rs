//! Parts of the equations that depend on nothing but the time, such as a voltage that is
//! switched on and off again.
//!
//! The error of a time step follows from the solutions at its ends, which do not show what
//! happens in between. Steps therefore have to end where such a part has a peak that would be
//! missed. Reliable bounds of the expressions show whether there is one.

use weakform_symbolic::{Bounds, Graph, Program, Symbol};

use crate::Problem;
use crate::problem::Constraint;

/// Share of the range of a signal that may be missed between two steps.
const MISSED: f64 = 0.1;
/// Largest number of ranges for which bounds are calculated in one search. Only functions with
/// a huge number of turns need more.
const MOST_RANGES: usize = 20_000;

struct Signal {
    program: Program,
    /// The largest change that may be missed.
    limit: f64,
}

impl Signal {
    fn at(&self, time: f64) -> f64 {
        let mut result = [0.0];
        self.program.evaluate(&[time], &mut Vec::new(), &mut result);
        result[0]
    }

    /// The first range found, from left to right, in which the value in the middle is outside
    /// of the known ones by more than a limit.
    fn search(&self, whole: Bounds, known: Bounds, limit: f64) -> Option<Bounds> {
        let mut rest = vec![whole];
        for _ in 0..MOST_RANGES {
            let [start, end] = rest.pop()?;
            let excess = |[low, high]: Bounds, known: Bounds| (known[0] - low).max(high - known[1]);
            if excess(self.program.bounds(&[[start, end]])[0], known) <= limit {
                continue;
            }
            let middle = 0.5 * (start + end);
            if middle <= start || middle >= end {
                continue;
            }
            let value = self.at(middle);
            if excess([value; 2], known) > limit {
                return Some([start, end]);
            }
            rest.extend([[middle, end], [start, middle]]);
        }
        None
    }

    /// The smallest and largest value, both with an error of at most a tenth of the range.
    fn range(&self, whole: Bounds, tolerance: f64) -> Bounds {
        let mut known = [f64::INFINITY, f64::NEG_INFINITY];
        for time in whole {
            let value = self.at(time);
            known = [known[0].min(value), known[1].max(value)];
        }
        while let Some([start, end]) = self.search(whole, known, allowed(known, tolerance)) {
            let value = self.at(0.5 * (start + end));
            known = [known[0].min(value), known[1].max(value)];
        }
        known
    }

    /// The end of a step that does not miss a peak.
    fn end_of_step(&self, now: f64, mut end: f64) -> f64 {
        loop {
            let [first, last] = [now, end].map(|time| self.at(time));
            let known = [first.min(last), first.max(last)];
            let Some(range) = self.search([now, end], known, self.limit) else {
                return end;
            };
            let sign = if self.at(0.5 * (range[0] + range[1])) > known[1] {
                1.0
            } else {
                -1.0
            };
            end = largest(range, |time| sign * self.at(time));
        }
    }
}

/// What may be missed. Changes that are small compared to the values hardly matter.
fn allowed([low, high]: Bounds, tolerance: f64) -> f64 {
    let size = low.abs().max(high.abs());
    (MISSED * (high - low)).max(tolerance * size)
}

/// Where a function is largest close to the middle of a range, by the golden section.
fn largest([mut low, mut high]: Bounds, value: impl Fn(f64) -> f64) -> f64 {
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut best = 0.5 * (low + high);
    let mut most = value(best);
    for _ in 0..40 {
        let [left, right] = [high - ratio * (high - low), low + ratio * (high - low)];
        let [a, b] = [left, right].map(&value);
        for (time, value) in [(left, a), (right, b)] {
            if value > most {
                (best, most) = (time, value);
            }
        }
        if a > b { high = right } else { low = left }
    }
    best
}

/// All parts of a problem that depend on nothing but the time.
pub(crate) struct Signals(Vec<Signal>);

impl Signals {
    pub fn new(problem: &Problem, whole: Bounds, tolerance: f64) -> Self {
        let mut graph = Graph::default();
        let mut roots = Vec::new();
        for term in &problem.terms {
            roots.push(graph.insert(&term.coefficient));
        }
        for constraint in &problem.constraints {
            match constraint {
                Constraint::Component { value, .. } | Constraint::Point { value, .. } => {
                    roots.push(graph.insert(value));
                }
                Constraint::Tangential { value, .. } => {
                    roots.extend(value.iter().map(|value| graph.insert(value)));
                }
            }
        }
        let functions = graph.functions_of(&roots, Symbol::Time);
        let signals = functions.into_iter().filter_map(|function| {
            let mut signal = Signal {
                program: graph.compile(&[function]),
                limit: 0.0,
            };
            let range = signal.range(whole, tolerance);
            signal.limit = allowed(range, tolerance);
            // The time itself and others without a turn need no attention, but finding that
            // out is as fast as any other step. Undefined ones are reported by the solver.
            (signal.limit.is_finite() && signal.limit > 0.0).then_some(signal)
        });
        Signals(signals.collect())
    }

    /// The end of a step at or before the given one, at which no signal has a peak that the
    /// solutions at both ends do not show.
    pub fn end_of_step(&self, now: f64, end: f64) -> f64 {
        let signals = self.0.iter();
        signals.fold(end, |end, signal| signal.end_of_step(now, end))
    }
}
