//! Time integration.

use weakform_linalg::GmresOptions;
use weakform_symbolic::{Expr, Graph, Slot, Symbol};

use crate::problem::FieldData;
use crate::signals::Signals;
use crate::solve::{Delays, RateFormula, System};
use crate::{Error, Problem, SolveOptions, SolveReport, State};

#[derive(Clone, Copy, Debug)]
pub struct TransientOptions {
    pub end: f64,
    pub first_step: f64,
    pub largest_step: f64,
    /// Accepted error per step relative to the largest value of each field.
    /// `None` keeps the step at `first_step`.
    pub tolerance: Option<f64>,
    pub nonlinear: SolveOptions,
}

impl TransientOptions {
    /// Adaptive steps from the current time of a state until `end`.
    pub fn until(end: f64) -> Self {
        TransientOptions {
            end,
            first_step: 1e-4 * end,
            largest_step: 0.1 * end,
            tolerance: Some(1e-3),
            nonlinear: SolveOptions::default(),
        }
    }

    /// Steps of constant length until `end`.
    pub fn fixed(end: f64, step: f64) -> Self {
        TransientOptions {
            first_step: step,
            largest_step: step,
            tolerance: None,
            ..TransientOptions::until(end)
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct TransientReport {
    pub steps: usize,
    pub rejected_steps: usize,
    pub newton_iterations: usize,
}

/// What happens after a time step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Decision {
    Continue,
    /// Returns with the solution so far.
    Pause,
    /// Returns with the solution before the step.
    Reject,
    /// Replaces the step by one of this length.
    Shorten(f64),
}

/// A solution in time that may be continued, even on another mesh.
#[derive(Clone, Debug)]
pub struct Evolution {
    /// Up to three previous solutions, latest first.
    previous: Vec<State>,
    /// The mean value of each unknown of a node at the start.
    means: Vec<Vec<f64>>,
    /// The largest size of the difference to them so far, for each field.
    largest: Vec<f64>,
    start: f64,
    /// Where the solution started, or changed suddenly for the last time.
    onset: f64,
    /// The length of the next step.
    step: f64,
    /// The rest of a step of given length that is taken in several parts.
    parts: Option<Parts>,
    /// The ends of all steps so far.
    times: Vec<f64>,
    /// Where steps should end, see [`Self::follow`].
    guide: Vec<f64>,
    pub report: TransientReport,
}

/// A step of given length whose equations could only be solved in several shorter ones.
#[derive(Clone, Debug)]
struct Parts {
    end: f64,
    /// The length of the next part.
    length: f64,
    /// The solutions before the step.
    before: Vec<State>,
}

impl Evolution {
    /// The solution so far.
    pub fn state(&self) -> &State {
        &self.previous[0]
    }

    /// The ends of all steps so far.
    pub fn times(&self) -> &[f64] {
        &self.times
    }

    /// Lets adaptive steps end at the same times as those of a similar problem.
    ///
    /// Only where they are not accurate enough, they are divided further. Without this, errors
    /// in time change suddenly from one problem to another, because the number of steps does.
    pub fn follow(&mut self, times: Vec<f64>) {
        self.guide = times;
    }

    /// The end of the next step according to the guide, without the end of the last step.
    fn guided_end(&self, end: f64) -> Option<f64> {
        /// Rounding errors of the times that are given.
        const SAME: f64 = 1e-12;
        let now = self.previous[0].time;
        let after = now + SAME * (end - self.start);
        let times = self.guide.iter().copied();
        let next = times.filter(|&time| time > after).fold(end, f64::min);
        (self.guide.last().is_some_and(|&last| last > after)).then_some(next)
    }

    pub fn has_ended(&self, options: &TransientOptions) -> bool {
        let remaining = options.end - self.previous[0].time;
        remaining <= 1e-10 * (options.end - self.start).abs()
    }

    /// Replaces the previous solutions, for example by those on another mesh.
    ///
    /// # Panics
    /// If `change` returns another number of states.
    pub fn replace(&mut self, change: impl FnOnce(&[State]) -> Vec<State>) {
        let states = change(&self.previous);
        assert_eq!(states.len(), self.previous.len());
        self.previous = states;
    }
}

/// Steps may grow by at most this factor, which keeps the method stable. The limit for steps
/// that always grow is 1 + √2.
const LARGEST_GROWTH: f64 = 2.0;

/// Shortest parts of a step of given length.
const SHORTEST_PART: f64 = 1.0 / 256.0;

/// Errors of the iterations compared to those of a step in time, below which they do not
/// matter. Common values are 0.01 to 0.1.
const NEGLIGIBLE: f64 = 0.01;

/// Changes of a field are small if they are below this fraction of its values.
const LEAST_CHANGE: f64 = 1e-3;

/// The root mean square of values in which each one counts as much as its square.
///
/// Unlike a common mean value, it does not depend on how much of the values is zero, so that
/// places where nothing happens do not hide the errors of others.
pub(crate) fn local_size(values: impl Iterator<Item = f64> + Clone) -> f64 {
    // Numbers whose square is no normal one soon lose digits, and count as zero.
    let smallest = f64::MIN_POSITIVE.sqrt();
    let largest = values.clone().fold(0.0, |a: f64, b| a.max(b.abs()));
    if largest < smallest {
        return 0.0;
    }
    if !largest.is_finite() {
        return largest;
    }
    let mut sums = [0.0; 2];
    for value in values {
        let square = (value / largest).powi(2);
        sums[0] += square;
        sums[1] += square * square;
    }
    largest * (sums[1] / sums[0]).sqrt()
}

impl Problem {
    /// Integrates the system in time with implicit steps of second order.
    ///
    /// `observe` is called after every accepted step. The initial state does
    /// not have to satisfy the constraints.
    pub fn solve_transient(
        &self,
        state: &mut State,
        options: &TransientOptions,
        mut observe: impl FnMut(&State),
    ) -> Result<TransientReport, Error> {
        let mut evolution = self.evolution(state.clone(), options);
        self.continue_transient(&mut evolution, options, |state| {
            observe(state);
            Decision::Continue
        })?;
        *state = evolution.previous.swap_remove(0);
        Ok(evolution.report)
    }

    /// The start of a solution in time for [`Problem::continue_transient`].
    pub fn evolution(&self, state: State, options: &TransientOptions) -> Evolution {
        assert!(options.first_step > 0.0);
        let means = self.means(&state);
        Evolution {
            largest: self.sizes_of_change(&state.values, &means),
            means,
            start: state.time,
            onset: state.time,
            previous: vec![state],
            step: options.first_step,
            parts: None,
            times: Vec::new(),
            guide: Vec::new(),
            report: TransientReport::default(),
        }
    }

    /// Integrates the system in time until the end or until `decide` interrupts it.
    ///
    /// `decide` is called after every step that is accurate enough in time.
    pub fn continue_transient(
        &self,
        evolution: &mut Evolution,
        options: &TransientOptions,
        mut decide: impl FnMut(&State) -> Decision,
    ) -> Result<(), Error> {
        let mut system = System::new(self)?;
        let dynamic = self.dynamic_fields(false);
        let with_rates = self.fields_with_rates(false);
        let signals = options
            .tolerance
            .map(|tolerance| Signals::new(self, [evolution.start, options.end], tolerance));
        // Whether the last step was not accurate enough.
        let mut is_repeated = false;
        // The error of the first step from the current time that was not.
        let mut first_error = None;
        while !evolution.has_ended(options) {
            let guided =
                (evolution.guided_end(options.end)).filter(|_| options.tolerance.is_some());
            let Evolution {
                previous,
                means,
                largest,
                start,
                onset,
                step,
                parts,
                times,
                report,
                ..
            } = evolution;
            let start = *start;
            let now = previous[0].time;
            let remaining = options.end - now;
            if let Some(end) = guided {
                let growing = previous[1..]
                    .first()
                    .map(|last| LARGEST_GROWTH * (now - last.time));
                let whole = end - now;
                if !is_repeated {
                    // Rounding errors must not divide a step.
                    *step = growing.map_or(whole, |largest| (largest * (1.0 + 1e-9)).min(whole));
                }
            }
            let remaining = guided.map_or(remaining, |end| end - now);
            // Two similar steps at the end are better than a tiny last one.
            let current = if let Some(parts) = parts {
                parts.length
            } else if *step >= remaining * (1.0 - 1e-9) {
                remaining
            } else if options.tolerance.is_some() && 2.0 * *step > remaining {
                remaining / 2.0
            } else {
                *step
            };
            let time = match guided {
                Some(end) if current == remaining => end,
                _ => now + current,
            };
            let seen = match &signals {
                Some(signals) if guided.is_none() => signals.end_of_step(now, time),
                _ => time,
            };
            let (time, current) = if seen < time && seen - now > 1e-9 * current {
                (seen, seen - now)
            } else {
                (time, current)
            };
            let mut next = extrapolate(previous, time);
            next.time_step = current;
            let predicted = next.values.clone();
            // Before the first step, fields without a rate may have any values.
            let count = previous.len();
            if count > 1 && previous[count - 1].time == *onset {
                let known = extrapolate(&previous[..count - 1], now + current);
                for (index, field) in self.fields.iter().enumerate() {
                    if !with_rates.contains(&index) {
                        let range = self.dof_range(field);
                        next.values[range.clone()].copy_from_slice(&known.values[range]);
                    }
                }
            }
            let mut rates = self.rate_formula(previous, current);
            if let Some(tolerance) = options.tolerance {
                // Pressures and other fields without a rate may have been much larger once.
                let sizes = self.sizes_of_change(&next.values, means);
                let sizes = sizes.into_iter().zip(&*largest);
                let sizes = sizes.enumerate().map(|(field, (size, largest))| {
                    match dynamic.contains(&field) {
                        true => size.max(*largest),
                        false => size,
                    }
                });
                rates.accepted = sizes.map(|size| NEGLIGIBLE * tolerance * size).collect();
            }
            let mut outcome = self.newton(&mut system, &mut next, &rates, &options.nonlinear);
            if options.tolerance.is_none()
                && count > 1
                && outcome.as_ref().is_err_and(Error::is_failed_search)
            {
                // The length of the step is given, but not where the search starts.
                next.values.clone_from(&previous[0].values);
                outcome = self.newton(&mut system, &mut next, &rates, &options.nonlinear);
            }
            if options.tolerance.is_none() && outcome.as_ref().is_err_and(Error::is_failed_search) {
                next.values.clone_from(&previous[0].values);
                let staged =
                    self.newton_in_stages(&mut system, &mut next, &rates, &options.nonlinear);
                // The first error tells more about the equations.
                if staged.is_ok() {
                    outcome = staged;
                }
            }
            if let (Some(follow), Ok(first)) = (&self.followers, &mut outcome) {
                let mut round = 0;
                outcome = loop {
                    if follow(self, &mut next, round)? {
                        break outcome;
                    }
                    round += 1;
                    match self.newton(&mut system, &mut next, &rates, &options.nonlinear) {
                        Ok(more) => first.newton_iterations += more.newton_iterations,
                        error => break error,
                    }
                };
            }
            match outcome {
                Ok(outcome) => report.newton_iterations += outcome.newton_iterations,
                // A different step may help, but not with equations that have no solution.
                Err(error) if error.is_failed_search() && options.tolerance.is_some() => {
                    report.rejected_steps += 1;
                    is_repeated = true;
                    *step = current / 4.0;
                    if *step < 1e-12 * (options.end - start) {
                        return Err(Error::StepTooSmall { time: now });
                    }
                    continue;
                }
                Err(error) if error.is_failed_search() => {
                    let end = parts.as_ref().map_or(now + current, |parts| parts.end);
                    let length = current / 2.0;
                    if length < SHORTEST_PART * *step {
                        return Err(error);
                    }
                    report.rejected_steps += 1;
                    match parts {
                        Some(parts) => parts.length = length,
                        None => {
                            let before = previous.clone();
                            *parts = Some(Parts {
                                end,
                                length,
                                before,
                            });
                        }
                    }
                    continue;
                }
                Err(error) => return Err(error),
            }
            if let Some(Parts { end, length, .. }) = parts {
                let rest = *end - next.time;
                if rest > 0.5 * SHORTEST_PART * *step {
                    // Two or more parts of this length remain, or one that ends with the step.
                    *length = (2.0 * *length).min(rest);
                    previous.insert(0, next);
                    previous.truncate(3);
                    continue;
                }
                next.time = *end;
                // The last part can be tiny. The next step would magnify its errors, so it
                // follows after the whole step.
                *previous = parts.take().map_or_else(Vec::new, |parts| parts.before);
            }
            if let Some(tolerance) = options.tolerance
                && previous.len() > 1
            {
                let (factor, order) = error_factor(previous, current);
                let sizes = self.sizes_of_change(&next.values, means);
                let difference: Vec<f64> = next
                    .values
                    .iter()
                    .zip(&predicted)
                    .map(|(a, b)| factor * (a - b))
                    .collect();
                let errors = self.local_sizes(&difference);
                let largest_error = |rounding: &[f64]| {
                    let errors =
                        dynamic
                            .iter()
                            .filter(|&&field| errors[field] > 0.0)
                            .map(|&field| {
                                let size = sizes[field].max(largest[field]);
                                errors[field] / (tolerance * size + rounding[field])
                            });
                    errors.fold(0.0, f64::max)
                };
                let mut error = largest_error(&vec![0.0; self.fields.len()]);
                if error > 1.0 {
                    // Shorter steps do not reduce rounding errors. Those of a displacement
                    // even become larger in a velocity.
                    error = largest_error(&self.local_sizes(&system.rounding));
                }
                let growth = 0.85 * error.max(1e-10).powf(-1.0 / (order + 1.0));
                if error > 1.5 {
                    report.rejected_steps += 1;
                    is_repeated = true;
                    *step = current * growth.clamp(0.1, 0.8);
                    let first = *first_error.get_or_insert(error);
                    let shortest = 1e-12 * (options.end - start);
                    if *step < shortest {
                        // The error of a sudden change does not depend on the step, and what
                        // was before does not matter for what follows. A solution that grows
                        // without limit has small errors in short steps.
                        let is_sudden = error > 0.5 * first && now - *onset > 1e3 * shortest;
                        if !is_sudden {
                            return Err(Error::StepTooSmall { time: now });
                        }
                        previous.truncate(1);
                        *onset = now;
                    }
                    continue;
                }
                *step = (current * growth.clamp(0.2, LARGEST_GROWTH)).min(options.largest_step);
            }
            let decision = decide(&next);
            if decision == Decision::Reject {
                // The step was accurate in time, so the same one is tried again.
                *step = current;
                return Ok(());
            }
            if let Decision::Shorten(length) = decision {
                report.rejected_steps += 1;
                is_repeated = true;
                *step = length;
                continue;
            }
            let sizes = self.sizes_of_change(&next.values, means);
            for (largest, size) in largest.iter_mut().zip(sizes) {
                *largest = size.max(*largest);
            }
            is_repeated = false;
            first_error = None;
            times.push(next.time);
            report.steps += 1;
            previous.insert(0, next);
            previous.truncate(3);
            if decision == Decision::Pause {
                return Ok(());
            }
        }
        Ok(())
    }

    /// Makes the previous solutions of an evolution fit to the mesh of this problem.
    ///
    /// Solutions from another mesh do not exactly satisfy equations without a time
    /// derivative, such as the conservation of volume. A sudden correction in the next
    /// step would look like an error in time and demand tiny steps. All previous
    /// solutions get this correction here, which a very short step yields.
    pub fn settle(
        &self,
        evolution: &mut Evolution,
        options: &TransientOptions,
    ) -> Result<(), Error> {
        const SHORT: f64 = 1e-3;
        let step = SHORT * evolution.step;
        let last = &evolution.previous[0];
        let mut next = last.clone();
        next.time += step;
        next.time_step = step;
        let rates = self.rate_formula(std::slice::from_ref(last), step);
        let mut system = System::new(self)?;
        match self.newton(&mut system, &mut next, &rates, &options.nonlinear) {
            Ok(outcome) => evolution.report.newton_iterations += outcome.newton_iterations,
            // The steps to come may still work without the correction.
            Err(error) if error.is_failed_search() => return Ok(()),
            Err(error) => return Err(error),
        }
        let values = last.values.clone();
        for field in self.dynamic_fields(false) {
            for dof in self.dof_range(&self.fields[field]) {
                let correction = next.values[dof] - values[dof];
                for state in &mut evolution.previous {
                    state.values[dof] += correction;
                }
            }
        }
        Ok(())
    }

    /// Solves the stationary system by following how the state develops in time.
    ///
    /// This finds solutions that are too far from `state` for [`Problem::solve`]. The
    /// equations must contain the rates of the unknowns. The steps are not accurate
    /// in time and grow as fast as the solver allows. `progress` gets their number and the
    /// relative change in each.
    pub fn solve_gradually(
        &self,
        state: &mut State,
        options: &SolveOptions,
        progress: &mut dyn FnMut(usize, f64),
    ) -> Result<SolveReport, Error> {
        const LARGEST_STEP_COUNT: usize = 300;
        /// Changes in a step below which the stationary solution should be close.
        const SMALL_CHANGE: f64 = 0.03;
        /// How much closer the solution should be after an attempt to find it that failed.
        const NEXT_CHANGE: f64 = 0.3;
        /// Steps in which the changes should become smaller. Otherwise, the steps may go
        /// around the solution forever, which only an attempt to find it can end.
        const STEPS_FOR_PROGRESS: usize = 20;
        /// The same for an attempt that is only worth trying.
        const STEPS_BEFORE_ATTEMPT: usize = 4;
        /// Length from which steps are counted, as changes grow along with shorter ones.
        const LONG_STEP: f64 = 1e3;
        /// Changes compared to the smallest ones so far that count as progress.
        const PROGRESS: f64 = 0.7;
        /// Least number of steps after an attempt that failed. It doubles each time, as such an
        /// attempt can take as long as many steps.
        const STEPS_AFTER_ATTEMPT: usize = 2;
        /// Accuracy of a step compared to the changes in the one before, within limits.
        const RELATIVE_ACCURACY: f64 = 0.03;
        const ACCURACIES: [f64; 2] = [1e-3, 0.03];
        /// Accuracy of the steps to come compared to that of one which nothing had to change.
        const MORE_ACCURATE: f64 = 0.1;
        /// Growth of the changes after which earlier steps say nothing about the next ones.
        const SUDDEN_GROWTH: f64 = 2.0;
        /// Iterations for a linear system, after which a shorter step is faster.
        const LARGEST_ITERATION_COUNT: usize = 150;
        /// Changes in a step compared to those allowed in an iteration.
        const LARGEST_CHANGE: f64 = 2.0;
        /// Attempts to find the solution from steps without progress that have to fail before
        /// it counts as one that fluctuates.
        const LOST_ATTEMPTS: usize = 2;
        /// Length of the steps in which it does so. Longer ones would skip changes.
        const FLUCTUATING_STEP: f64 = 100.0;
        /// Changes in such a step below which nothing fluctuates any more. The mean would still
        /// contain the way to the solution.
        const SETTLED_CHANGE: f64 = 1e-3;
        let mut coarse = SolveOptions {
            tolerance: options.tolerance.max(1e-6),
            max_iterations: options.max_iterations.min(12),
            linear: GmresOptions {
                max_iterations: options.linear.max_iterations.min(LARGEST_ITERATION_COUNT),
                tolerance: options.linear.tolerance.max(ACCURACIES[1]),
                ..options.linear
            },
            patience: Some(3),
            roughness: 0.1,
            ..*options
        };
        let mut system = System::new(self)?;
        let mut report = SolveReport {
            newton_iterations: 0,
            linear_iterations: 0,
            residual: f64::INFINITY,
            fluctuation: None,
        };
        let mut step = 1.0;
        // Grows slowly where longer steps have failed.
        let mut largest_step = f64::INFINITY;
        let mut last_error = None;
        // Steps have to grow after an attempt to find the solution that failed, and there
        // have to be some of them.
        let mut next_attempt = 0.0;
        let mut next_attempt_count = 0;
        let mut steps_after_attempt = STEPS_AFTER_ATTEMPT;
        let mut small_change = SMALL_CHANGE;
        // Attempts become more thorough, because the steps alone were not sufficient.
        let mut patience = 1;
        let mut smallest_change = f64::INFINITY;
        let mut steps_without_progress = 0;
        let mut lost_attempts = 0;
        let mut mean: Option<Mean> = None;
        let mut settled_change = SETTLED_CHANGE;
        let dynamic = self.dynamic_fields(true);
        let mut delays = Delays::default();
        // What the last step had led to if it was improved then.
        let mut plain: Option<Vec<f64>> = None;
        let mut last_change = f64::INFINITY;
        for count in 0.. {
            if count >= LARGEST_STEP_COUNT && mean.as_ref().is_none_or(Mean::is_full) {
                break;
            }
            let mut next = state.clone();
            next.time_step = step;
            next.is_approaching = true;
            let rates = self.rate_formula(std::slice::from_ref(state), step);
            let outcome = match self.newton(&mut system, &mut next, &rates, &coarse) {
                Ok(outcome) => outcome,
                // Shorter steps do not help where the equations have no value.
                Err(
                    error @ Error::NotConverged {
                        iterations: 0,
                        residual,
                        ..
                    },
                ) if !residual.is_finite() => return Err(error),
                Err(error) if error.is_failed_search() => {
                    if let Some(values) = plain.take() {
                        state.values = values;
                        delays = Delays::default();
                        continue;
                    }
                    largest_step = step / 2.0;
                    step /= 8.0;
                    if step < 1e-30 {
                        return Err(error);
                    }
                    last_error = Some(error);
                    continue;
                }
                Err(error) => return Err(error),
            };
            if outcome.newton_iterations == 0 {
                // Otherwise, nothing would ever change again.
                coarse.tolerance = (MORE_ACCURATE * coarse.tolerance).max(options.tolerance);
            }
            report.newton_iterations += outcome.newton_iterations;
            report.linear_iterations += outcome.linear_iterations;
            let changes = next.values.iter().zip(&state.values).map(|(a, b)| a - b);
            let changes: Vec<f64> = changes.collect();
            let is_sudden = self.fields.iter().any(|field| {
                let limit = LARGEST_CHANGE * field.largest_change;
                changes[self.dof_range(field)]
                    .iter()
                    .any(|change| change.abs() > limit)
            });
            if is_sudden && step > 1e-30 {
                step /= 8.0;
                continue;
            }
            let changes = self.field_sizes(&changes);
            let sizes = self.field_sizes(&next.values);
            let relative = dynamic.iter().map(|&field| match changes[field] {
                0.0 => 0.0,
                change => change / sizes[field],
            });
            let change = relative.fold(0.0, f64::max);
            progress(count + 1, change);
            if step < LONG_STEP || change <= PROGRESS * smallest_change {
                smallest_change = change;
                steps_without_progress = 0;
            } else {
                steps_without_progress += 1;
            }
            if let Some(mean) = &mut mean {
                next.rates.fill(0.0);
                next.is_approaching = false;
                *state = next;
                if change <= settled_change {
                    settled_change *= NEXT_CHANGE;
                    match self.attempt(state, options, patience, &mut report) {
                        Ok(()) => return Ok(report),
                        Err(error) => last_error = Some(error),
                    }
                }
                step = (2.0 * step).min(FLUCTUATING_STEP).min(largest_step);
                if let Some(fluctuation) = mean.add(self, &dynamic, state) {
                    report.fluctuation = Some(fluctuation);
                    report.residual = change;
                    return Ok(report);
                }
                continue;
            }
            let is_stuck = steps_without_progress >= STEPS_FOR_PROGRESS;
            let is_small = change <= small_change;
            let is_likely = is_small || steps_without_progress >= STEPS_BEFORE_ATTEMPT;
            let is_due = step >= next_attempt && count >= next_attempt_count;
            let is_close = is_stuck || is_due && is_likely;
            if is_close {
                next_attempt = 16.0 * step;
                next_attempt_count = count + steps_after_attempt;
                steps_after_attempt *= 2;
                if is_small || is_stuck {
                    small_change *= NEXT_CHANGE;
                    steps_without_progress = 0;
                }
            }
            next.rates.fill(0.0);
            next.time_step = state.time_step;
            next.is_approaching = false;
            // Long steps are those of a fixed point iteration.
            plain = None;
            if step >= LONG_STEP && !is_close {
                if change > SUDDEN_GROWTH * last_change {
                    delays = Delays::default();
                }
                let mut scale = vec![1.0; next.values.len()];
                for (field, &size) in self.fields.iter().zip(&sizes) {
                    if size > 0.0 {
                        scale[self.dof_range(field)].fill(size);
                    }
                }
                let changes = next.values.iter().zip(&state.values).zip(&scale);
                let mut changes: Vec<f64> = changes.map(|((a, b), size)| (a - b) / size).collect();
                delays.improve(&mut changes, &scale, &state.values);
                plain = Some(next.values.clone());
                for (i, change) in changes.into_iter().enumerate() {
                    next.values[i] = state.values[i] + change * scale[i];
                }
            }
            last_change = change;
            let accuracy = (RELATIVE_ACCURACY * change).clamp(ACCURACIES[0], ACCURACIES[1]);
            coarse.linear.tolerance = options.linear.tolerance.max(accuracy);
            *state = next;
            if step == largest_step {
                largest_step *= if outcome.newton_iterations <= 4 {
                    3.0
                } else {
                    1.5
                };
            }
            step *= match outcome.newton_iterations {
                0..=4 => 4.0,
                5..=7 => 2.0,
                _ => 1.0,
            };
            step = step.min(largest_step);
            if is_close {
                match self.attempt(state, options, patience, &mut report) {
                    Ok(()) => return Ok(report),
                    Err(error) => last_error = Some(error),
                }
                patience = patience.saturating_mul(2);
                lost_attempts += usize::from(is_stuck);
                if lost_attempts >= LOST_ATTEMPTS {
                    mean = Some(Mean::default());
                    step = step.min(FLUCTUATING_STEP);
                }
            }
        }
        Err(last_error.unwrap_or(Error::NotConverged {
            iterations: report.newton_iterations,
            field: String::new(),
            residual: f64::INFINITY,
        }))
    }

    /// Tries to find the stationary solution from a state that should be close to it, which
    /// stays as it is otherwise.
    fn attempt(
        &self,
        state: &mut State,
        options: &SolveOptions,
        patience: usize,
        report: &mut SolveReport,
    ) -> Result<(), Error> {
        /// Iterations for a linear system in the first attempt.
        const LEAST_ITERATION_COUNT: usize = 150;
        let options = SolveOptions {
            patience: Some(patience),
            // It may take as long as the steps so far.
            most_linear_iterations: match report.linear_iterations {
                0 => usize::MAX,
                count => count,
            },
            // Exact linear systems can take as long as dozens of steps.
            linear: GmresOptions {
                max_iterations: options
                    .linear
                    .max_iterations
                    .min(patience.saturating_mul(LEAST_ITERATION_COUNT)),
                ..options.linear
            },
            ..*options
        };
        let mut last = state.clone();
        let outcome = self.solve(&mut last, &options)?;
        *state = last;
        report.newton_iterations += outcome.newton_iterations;
        report.linear_iterations += outcome.linear_iterations;
        report.residual = outcome.residual;
        Ok(())
    }

    /// The mean value of each unknown of a node, for all fields.
    ///
    /// Only differences to them say how accurate a solution has to be, as the zero of a
    /// temperature or a potential has no meaning.
    pub(crate) fn means(&self, state: &State) -> Vec<Vec<f64>> {
        let of_field = |field: &FieldData| {
            let values = &state.values[self.dof_range(field)];
            let mut means = vec![0.0; field.stride];
            if field.element.is_nodal() {
                let nodes = values.len() / field.stride;
                for (index, value) in values.iter().enumerate() {
                    means[index % field.stride] += value / nodes as f64;
                }
            }
            means
        };
        self.fields.iter().map(of_field).collect()
    }

    /// The sizes to which errors of a solution are relative.
    pub(crate) fn sizes_of_change(&self, values: &[f64], means: &[Vec<f64>]) -> Vec<f64> {
        let fields = self.fields.iter().zip(means);
        let sizes = fields.map(|(field, means)| {
            let values = &values[self.dof_range(field)];
            let means = means.iter().cycle();
            let change = local_size(values.iter().zip(means).map(|(value, mean)| value - mean));
            let least = LEAST_CHANGE * local_size(values.iter().copied());
            change.max(least).max(self.typical_value(field))
        });
        sizes.collect()
    }

    /// Size of the values of each field where they are not close to zero.
    fn local_sizes(&self, values: &[f64]) -> Vec<f64> {
        let fields = self.fields.iter();
        let ranges = fields.map(|field| self.dof_range(field));
        ranges
            .map(|range| local_size(values[range].iter().copied()))
            .collect()
    }

    /// Root mean square of the values of each field.
    fn field_sizes(&self, values: &[f64]) -> Vec<f64> {
        self.fields
            .iter()
            .map(|field| {
                let range = self.dof_range(field);
                let count = range.len() as f64;
                weakform_linalg::norm(&values[range]) / count.sqrt()
            })
            .collect()
    }

    /// How the rates at the end of a step follow from the values.
    pub(crate) fn rate_formula(&self, previous: &[State], step: f64) -> RateFormula {
        let last_step = previous.get(1).map(|state| previous[0].time - state.time);
        let mut factors = Vec::new();
        let mut history = vec![0.0; self.dof_count()];
        for field in &self.fields {
            let last_step = last_step.filter(|_| !field.is_sudden);
            let [new, near, far] = backward_difference(step, last_step);
            factors.push(new);
            for dof in self.dof_range(field) {
                history[dof] = near * previous[0].values[dof];
                if last_step.is_some() {
                    history[dof] += far * previous[1].values[dof];
                }
            }
        }
        RateFormula {
            factors,
            history,
            accepted: Vec::new(),
        }
    }

    /// Indices of the fields that determine the length of the steps.
    ///
    /// These are the ones whose time derivative appears in the equations. Fields
    /// with sudden changes would always demand tiny steps at the changes. They are
    /// judged by their effect on all other fields.
    fn dynamic_fields(&self, is_approaching: bool) -> Vec<usize> {
        let mut fields = self.fields_with_rates(is_approaching);
        if fields.iter().any(|&field| self.fields[field].is_sudden) {
            fields = (0..self.fields.len()).collect();
            fields.retain(|&field| !self.fields[field].is_sudden);
        }
        fields
    }

    /// Indices of the fields whose time derivative appears in the equations.
    pub(crate) fn fields_with_rates(&self, is_approaching: bool) -> Vec<usize> {
        let mut graph = Graph::default();
        let terms: Vec<_> = self
            .terms
            .iter()
            .map(|term| {
                // Delayed values need rates, but only on the way to a stationary solution.
                let coefficient = term.coefficient.substitute(&|symbol| match symbol {
                    Symbol::Approach if !is_approaching => Some(0.0.into()),
                    _ => None,
                });
                graph.insert(&coefficient)
            })
            .collect();
        let mut fields: Vec<usize> = graph
            .compile(&terms)
            .symbols()
            .iter()
            .filter_map(|symbol| match symbol {
                Symbol::Field(slot) if slot.part.is_rate() => Some(slot.field.0),
                _ => None,
            })
            .collect();
        fields.sort_unstable();
        fields.dedup();
        fields
    }
}

/// The mean of the states in successive steps, in two halves.
#[derive(Default)]
struct Mean {
    sums: [Vec<f64>; 2],
    /// Sums of the squares of the sizes of all fields.
    squares: Vec<f64>,
    count: usize,
    /// How often the number of states has doubled.
    doublings: u32,
}

impl Mean {
    const MOST_DOUBLINGS: u32 = 3;

    /// Whether slower fluctuations are not worth the time.
    fn is_full(&self) -> bool {
        self.doublings >= Self::MOST_DOUBLINGS
    }

    /// Number of states in each half.
    fn half(&self) -> usize {
        40 << self.doublings
    }

    /// Adds a state, which the mean replaces as soon as it hardly changes any more. Returns
    /// the size of the fluctuations around it then, compared to that of the field for which
    /// they are largest.
    fn add(&mut self, problem: &Problem, fields: &[usize], state: &mut State) -> Option<f64> {
        /// Largest difference between the halves, compared to the fluctuations.
        const LARGEST_DRIFT: f64 = 1.0;
        self.squares.resize(problem.fields.len(), 0.0);
        let sizes = problem.field_sizes(&state.values);
        let squares = self.squares.iter_mut().zip(&sizes);
        squares.for_each(|(sum, size)| *sum += size * size);
        let half = self.half();
        let sums = &mut self.sums[self.count / half];
        sums.resize(state.values.len(), 0.0);
        let sums = sums.iter_mut().zip(&state.values);
        sums.for_each(|(sum, value)| *sum += value);
        self.count += 1;
        if self.count < 2 * half {
            return None;
        }
        let halves = || self.sums[0].iter().zip(&self.sums[1]);
        let count = self.count as f64;
        let values: Vec<f64> = halves().map(|(a, b)| (a + b) / count).collect();
        let drift: Vec<f64> = halves().map(|(a, b)| (b - a) / half as f64).collect();
        let sizes = problem.field_sizes(&values);
        let drifts = problem.field_sizes(&drift);
        let mut largest: f64 = 0.0;
        let mut is_settled = true;
        for &field in fields.iter().filter(|&&field| sizes[field] > 0.0) {
            let square = self.squares[field] / count - sizes[field].powi(2);
            let fluctuation = square.max(0.0).sqrt();
            is_settled &= drifts[field] <= LARGEST_DRIFT * fluctuation;
            largest = largest.max(fluctuation / sizes[field]);
        }
        if is_settled {
            state.values = values;
            return Some(largest);
        }
        // Slow fluctuations need more states.
        let [first, second] = &mut self.sums;
        first.iter_mut().zip(second).for_each(|(sum, other)| {
            *sum += *other;
            *other = 0.0;
        });
        self.doublings += 1;
        None
    }
}

/// Continues the polynomial through all given states to another time.
pub(crate) fn extrapolate(previous: &[State], time: f64) -> State {
    let mut result = previous[0].clone();
    result.time = time;
    if previous.len() == 1 {
        return result;
    }
    result.values.fill(0.0);
    for (i, state) in previous.iter().enumerate() {
        let weight: f64 = previous
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, other)| (time - other.time) / (state.time - other.time))
            .product();
        for (value, known) in result.values.iter_mut().zip(&state.values) {
            *value += weight * known;
        }
    }
    result
}

/// Factors of the new, the previous and the second to last values in a rate.
///
/// The formula is of second order, or of first order without a second to last value.
fn backward_difference(step: f64, last_step: Option<f64>) -> [f64; 3] {
    let Some(last_step) = last_step else {
        return [1.0 / step, -1.0 / step, 0.0];
    };
    let ratio = step / last_step;
    [
        (1.0 + 2.0 * ratio) / (1.0 + ratio) / step,
        -(1.0 + ratio) / step,
        ratio * ratio / (1.0 + ratio) / step,
    ]
}

/// Error of a step as a fraction of the correction to the extrapolated state.
///
/// Also returns the order that determines how the error depends on the step.
pub(crate) fn error_factor(previous: &[State], h: f64) -> (f64, f64) {
    let back = |i: usize| previous[0].time - previous[i].time;
    if previous.len() < 3 {
        let extrapolation = h * (h + back(1)) / 2.0;
        let formula = h * h / 2.0;
        return (formula / (extrapolation + formula), 1.0);
    }
    let extrapolation = h * (h + back(1)) * (h + back(2)) / 6.0;
    let formula = (h * (h + back(1))).powi(2) / (6.0 * (2.0 * h + back(1)));
    (formula / (extrapolation + formula), 2.0)
}

/// The current time as an expression.
pub fn time() -> Expr {
    Expr::symbol(Symbol::Time)
}

/// The length of the current time step as an expression.
///
/// It serves to write equations for the change in a step rather than for a rate.
pub fn time_step() -> Expr {
    Expr::symbol(Symbol::TimeStep)
}

/// The number 1 in [`Problem::solve_gradually`] until the solution is found, else 0.
///
/// Terms with this factor can guide the way to a solution without affecting it.
pub fn approaching() -> Expr {
    Expr::symbol(Symbol::Approach)
}

/// The current value of an expression, or that at the beginning of the step in
/// [`Problem::solve_gradually`].
///
/// There, steps can be longer than the time in which something grows by itself. With
/// this value in the term that describes the growth, such steps are possible. If a flow is
/// carried along with this velocity, each step is a linear problem and stable whatever
/// its length. The solution is not affected, since nothing changes any more in the end.
///
/// Rates stay as they are. The expression must not contain anything that is delayed already.
pub fn delayed(value: &Expr) -> Expr {
    let rate = |slot: Slot| {
        let part = slot.part.to_rate()?;
        Some(Slot { part, ..slot })
    };
    value.substitute(&|symbol| {
        let rate = match symbol {
            Symbol::Field(slot) => Symbol::Field(rate(slot)?),
            Symbol::Neighbor(slot) => Symbol::Neighbor(rate(slot)?),
            Symbol::Approach => panic!("the expression is delayed already"),
            _ => return None,
        };
        let change = time_step() * Expr::symbol(rate);
        Some(Expr::symbol(symbol) - approaching() * change)
    })
}

#[cfg(test)]
mod tests {
    use weakform_mesh::interval_mesh;

    use super::*;
    use crate::{Element, Region};

    #[test]
    fn similar_problems_share_their_steps() {
        // Something approaches a wave in time.
        let solve = |rate: f64, guide: &[f64]| {
            let mut problem = Problem::new(interval_mesh(0.0, 1.0, 1));
            let field = problem.add_field("value", 1, Element::Linear);
            let excess = field.value(0) - (10.0 * time()).sin();
            let sum = field.rate(0) + rate * excess;
            problem.add_term(Region::Volume, field.value_slot(0), sum);
            let options = TransientOptions::until(1.0);
            let mut evolution = problem.evolution(problem.zero_state(), &options);
            evolution.follow(guide.to_vec());
            problem
                .continue_transient(&mut evolution, &options, |_| Decision::Continue)
                .unwrap();
            let end = evolution.state().values[0];
            let [r, w] = [rate, 10.0];
            let forced = r * (r * w.sin() - w * w.cos()) + r * w * (-r).exp();
            let error = end - forced / (r * r + w * w);
            (evolution.times().to_vec(), error)
        };
        let (times, error) = solve(5.0, &[]);
        assert!(error.abs() < 1e-2, "{error}");
        let (same, same_error) = solve(5.0, &times);
        assert_eq!(times, same);
        assert!((error - same_error).abs() < 1e-9);
        // The error hardly depends on small changes.
        for change in [1e-4, 1e-3, 1e-2] {
            let (_, other) = solve(5.0 + change, &times);
            assert!(
                (other - error).abs() < 0.1 * change,
                "{change}: {other}, {error}"
            );
        }
        // Steps that are too long for a much faster problem are divided.
        let (more, error) = solve(100.0, &times);
        assert!(more.len() > times.len() && error.abs() < 1e-2, "{error}");
        assert!(times.iter().all(|time| more.contains(time)));
    }

    #[test]
    fn a_solution_that_settles_late_is_no_mean() {
        // Long steps go around the solution, and Newton's method only finds it from nearby.
        let mut problem = Problem::new(interval_mesh(0.0, 1.0, 400));
        let field = problem.add_field("value", 1, Element::Linear);
        let distance = delayed(&field.value(0)) - 3.0;
        let square = distance.pow(2.0);
        let is_near = (4.0 * (1.0 - &square)).max(&0.0.into()).min(&1.0.into());
        let next = 3.0 - is_near * &distance * (1.0 + 1.9 * (20.0 * square).cos());
        let sum = field.rate(0) + 0.01 * (field.value(0) - next);
        problem.add_term(Region::Volume, field.value_slot(0), sum);
        let mut state = problem.zero_state();
        problem.set_values(&mut state, field, 0, |_, [x, ..]| 3.0 + (500.0 * x).sin());
        let options = SolveOptions {
            max_iterations: 3,
            ..SolveOptions::default()
        };
        let report = problem.solve_gradually(&mut state, &options, &mut |_, _| ());
        assert_eq!(report.unwrap().fluctuation, None);
        assert!(state.values.iter().all(|value| (value - 3.0).abs() < 1e-6));
    }

    #[test]
    fn slow_fluctuations_need_a_longer_mean() {
        let mut problem = Problem::new(interval_mesh(0.0, 1.0, 4));
        problem.add_field("speed", 1, Element::Linear);
        let mean_of = |period: f64| {
            let mut mean = Mean::default();
            for count in 0..1000 {
                let mut state = problem.zero_state();
                let phase = f64::from(count) / period * std::f64::consts::TAU;
                state.values.fill(3.0 + 0.3 * phase.sin());
                if let Some(fluctuation) = mean.add(&problem, &[0], &mut state) {
                    return (count + 1, state.values[0], fluctuation);
                }
            }
            panic!("no mean");
        };
        for (period, expected) in [(10.0, 80), (100.0, 160)] {
            let (count, value, fluctuation) = mean_of(period);
            assert_eq!(count, expected);
            assert!((value - 3.0).abs() < 0.1, "{value}");
            assert!((fluctuation - 0.0707).abs() < 0.01, "{fluctuation}");
        }
    }
}
