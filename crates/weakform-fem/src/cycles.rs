//! Fast cycles next to slow changes.
//!
//! What repeats with a period, such as an alternating current, is computed for few of the
//! cycles. How a cycle changes the state at its beginning is the rate of the slow changes, which
//! implicit steps over many cycles follow. Without an end, the state is found that a cycle does not
//! change at all.

use weakform_kernels::add_scaled;
use weakform_linalg::{Analysis, CsrMatrix, GmresOptions, Preconditioner, SparseLu, gmres, norm};

use crate::signals::Signals;
use crate::solve::{Mixing, System, eliminate, factors};
use crate::transient::{error_factor, extrapolate, local_size};
use crate::{Error, Problem, SolveOptions, State};

#[derive(Clone, Copy, Debug)]
pub struct CycleOptions {
    pub period: f64,
    /// The time after which the last cycle ends. `None` finds a cycle that repeats itself.
    pub end: Option<f64>,
    /// Number of steps in each cycle.
    pub steps: usize,
    /// Accepted error of a slow step relative to the largest change of each field.
    pub tolerance: f64,
    /// The longest time that a slow step may skip.
    pub largest_step: f64,
    pub nonlinear: SolveOptions,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct CycleReport {
    /// Time steps, in all cycles that were computed.
    pub steps: usize,
    pub newton_iterations: usize,
    /// Cycles that were computed, also those on the way to others.
    pub computed: usize,
    /// Cycles until the end.
    pub cycles: usize,
}

/// Slow steps over fewer cycles than this take longer than the cycles themselves.
const LEAST_JUMP: usize = 6;
/// Slow steps grow by at most this factor.
const LARGEST_GROWTH: usize = 2;
/// Changes of the start of a cycle, compared to the tolerance, below which it is found.
const NEGLIGIBLE: f64 = 0.01;
/// Largest number of attempts to find the start of a cycle.
const MOST_ROUNDS: usize = 60;

/// The time derivatives and the rest of the linearized equations, as means over a cycle.
struct Averaged {
    rates: CsrMatrix,
    /// Times the period.
    rest: CsrMatrix,
    /// Unknowns that are prescribed, have no equation or change suddenly.
    fixed: Vec<bool>,
}

/// The equation `slope * start - change + rest = 0` for the start of a cycle, where
/// `change` is what the cycle adds to it.
struct Condition {
    slope: f64,
    rest: Vec<f64>,
}

struct Cycles<'a> {
    problem: &'a Problem,
    options: &'a CycleOptions,
    system: System,
    /// The ends of the steps from the start of a cycle.
    ends: Vec<f64>,
    /// Indices of the fields with a rate.
    dynamic: Vec<usize>,
    means: Vec<Vec<f64>>,
    /// The largest change of each field in the solution so far.
    largest: Vec<f64>,
    report: CycleReport,
}

impl Problem {
    /// Integrates the system in time over many similar cycles, of which most are skipped.
    ///
    /// `observe` is called at the start and after each step of all cycles that belong to the
    /// solution. `state` is that at the end of the last one.
    pub fn solve_cycles(
        &self,
        state: &mut State,
        options: &CycleOptions,
        mut observe: impl FnMut(&State),
    ) -> Result<CycleReport, Error> {
        assert!(options.period > 0.0 && options.steps > 0);
        let means = self.means(state);
        let mut cycles = Cycles {
            problem: self,
            options,
            system: System::new(self)?,
            ends: self.steps_of_cycle(state.time, options),
            dynamic: self.fields_with_rates(false),
            largest: self.sizes_of_change(&state.values, &means),
            means,
            report: CycleReport::default(),
        };
        let states = match options.end {
            Some(end) => cycles.follow(state, end, &mut observe)?,
            None => {
                let states = cycles.settle(state)?;
                states.iter().for_each(&mut observe);
                states
            }
        };
        *state = states.into_iter().next_back().expect("a cycle has steps");
        Ok(cycles.report)
    }

    /// The ends of all steps from the start of a cycle. None of them misses a peak of
    /// anything that is prescribed.
    fn steps_of_cycle(&self, start: f64, options: &CycleOptions) -> Vec<f64> {
        const TOLERANCE: f64 = 1e-3;
        let period = options.period;
        let signals = Signals::new(self, [start, start + period], TOLERANCE);
        let mut ends: Vec<f64> = Vec::new();
        for step in 1..=options.steps {
            let end = period * step as f64 / options.steps as f64;
            loop {
                let last = ends.last().copied().unwrap_or(0.0);
                let seen = signals.end_of_step(start + last, start + end) - start;
                if seen >= end || seen - last <= 1e-6 * period || end - seen <= 1e-6 * period {
                    break;
                }
                ends.push(seen);
            }
            ends.push(end);
        }
        ends
    }
}

impl Cycles<'_> {
    /// Finds the cycle that ends as it begins.
    fn settle(&mut self, state: &State) -> Result<Vec<State>, Error> {
        /// Cycles in which fast changes settle by themselves.
        const FIRST: usize = 2;
        let mut last = self.run(std::slice::from_ref(state))?;
        for _ in 1..FIRST {
            last = self.run(&self.next_start(&last, state.time))?;
        }
        let start = last.last().expect("a cycle has steps").values.clone();
        let condition = Condition {
            slope: 0.0,
            rest: vec![0.0; start.len()],
        };
        self.report.cycles = 1;
        self.find(&last, state.time, start, &condition)
    }

    /// Follows the slow changes until the end.
    fn follow(
        &mut self,
        state: &State,
        end: f64,
        observe: &mut impl FnMut(&State),
    ) -> Result<Vec<State>, Error> {
        let period = self.options.period;
        let first = state.time;
        let total = (((end - first) / period - 1e-6).ceil() as usize).max(1);
        self.report.cycles = total;
        let time_of = |cycle: usize| first + period * cycle as f64;
        // The starts of some cycles so far.
        let mut known: Vec<(usize, State)> = vec![(0, state.clone())];
        let mut last: Vec<State> = Vec::new();
        let mut longest = usize::MAX;
        // Cycles without a slow step after one that has failed, as the next one would fail as well,
        // and how many of them are left.
        const LONGEST_PAUSE: usize = 1000;
        let mut pause: usize = 0;
        let mut waiting: usize = 0;
        loop {
            let (now, _) = *known.last().expect("begins with one");
            // The last cycle is always computed.
            let remaining = total - 1 - now;
            let allowed = (self.options.largest_step / period) as usize;
            // Both earlier starts below are within three quarters of the step.
            let mut jump = (4 * (now - known[0].0) / 3)
                .min(longest)
                .min(allowed)
                .min(remaining);
            if jump < remaining && 2 * jump > remaining {
                jump = remaining.div_ceil(2);
            }
            // The latest starts that are far enough away.
            let mut earlier: Vec<usize> = Vec::new();
            let mut before = now;
            for part in [LARGEST_GROWTH, 2 * LARGEST_GROWTH] {
                let distance = (jump / part).max(1);
                let place = known.partition_point(|(cycle, _)| cycle + distance <= before);
                let Some(place) = place.checked_sub(1) else {
                    break;
                };
                earlier.push(place);
                before = known[place].0;
            }
            if waiting > 0 || jump < LEAST_JUMP || earlier.len() < 2 {
                let start = match last.is_empty() {
                    true => vec![known[0].1.clone()],
                    false => self.next_start(&last, time_of(now)),
                };
                last = self.run(&start)?;
                waiting = waiting.saturating_sub(1);
                longest = longest.max(LEAST_JUMP);
            } else {
                let target = now + jump;
                let at = |place: usize| &known[place].1;
                let present = known.len() - 1;
                let near = &[at(present).clone(), at(earlier[0]).clone()];
                let previous = [near[0].clone(), near[1].clone(), at(earlier[1]).clone()];
                let time = time_of(target);
                let predicted = extrapolate(&previous, time).values;
                let guess = extrapolate(near, time).values;
                let [slope, new, old] = slopes(jump as f64, (now - known[earlier[0]].0) as f64);
                let values = near[0].values.iter().zip(&near[1].values);
                let condition = Condition {
                    slope,
                    rest: values.map(|(a, b)| new * a + old * b).collect(),
                };
                let found = self.find(&last, time, guess, &condition);
                let next = match found {
                    Ok(next) => next,
                    Err(error) if error.is_failed_search() => {
                        // Factors from states without a meaning must not serve the next cycle.
                        self.system = System::new(self.problem)?;
                        longest = jump / 4;
                        pause = (2 * pause).clamp(LEAST_JUMP, LONGEST_PAUSE);
                        waiting = if longest < LEAST_JUMP { pause } else { 0 };
                        continue;
                    }
                    Err(error) => return Err(error),
                };
                let (factor, order) = error_factor(&previous, period * jump as f64);
                let difference = next[0].values.iter().zip(&predicted);
                let difference: Vec<f64> = difference.map(|(a, b)| factor * (a - b)).collect();
                // Unlike in single steps, sudden changes count as well: nothing else would show
                // that they are wrong.
                let error = self.size(&self.dynamic, &difference, &next) / self.options.tolerance;
                let growth = 0.85 * error.max(1e-10).powf(-1.0 / (order + 1.0));
                longest = (jump as f64 * growth.clamp(0.2, LARGEST_GROWTH as f64)) as usize;
                if error > 1.5 {
                    longest = longest.min(jump - 1);
                    pause = (2 * pause).clamp(LEAST_JUMP, LONGEST_PAUSE);
                    waiting = if longest < LEAST_JUMP { pause } else { 0 };
                    continue;
                }
                pause = 0;
                known.push((target, next[0].clone()));
                last = next;
            }
            last.iter().for_each(&mut *observe);
            self.largest = self.sizes(&last);
            let done = known.last().expect("begins with one").0 + 1;
            if done >= total {
                return Ok(last);
            }
            known.push((done, last.last().expect("a cycle has steps").clone()));
            // Only the latest ones are needed for longer steps.
            const MOST: usize = 24;
            if known.len() > MOST {
                known.remove(0);
            }
        }
    }

    /// The states before a cycle that begins at a time where another one has ended, latest first.
    fn next_start(&self, last: &[State], time: f64) -> Vec<State> {
        let [.., before, end] = last else {
            panic!("a cycle has steps");
        };
        let mut start = end.clone();
        let mut earlier = before.clone();
        earlier.time = time - (end.time - before.time);
        start.time = time;
        vec![start, earlier]
    }

    /// Computes a cycle. The first of the states is that at its start.
    fn run(&mut self, start: &[State]) -> Result<Vec<State>, Error> {
        let mut previous = start.to_vec();
        let mut states = vec![start[0].clone()];
        let mut last = 0.0;
        for &end in &self.ends {
            let step = end - last;
            last = end;
            let mut next = extrapolate(&previous, start[0].time + end);
            next.time_step = step;
            let rates = self.problem.rate_formula(&previous, step);
            let options = &self.options.nonlinear;
            let problem = self.problem;
            let mut outcome = problem.newton(&mut self.system, &mut next, &rates, options);
            if outcome.as_ref().is_err_and(Error::is_failed_search) {
                next.values.clone_from(&previous[0].values);
                outcome = problem.newton(&mut self.system, &mut next, &rates, options);
            }
            self.report.newton_iterations += outcome?.newton_iterations;
            self.report.steps += 1;
            states.push(next.clone());
            previous.insert(0, next);
            previous.truncate(3);
        }
        self.report.computed += 1;
        Ok(states)
    }

    /// Finds the cycle at a time whose start satisfies a condition. `last` is a similar one.
    fn find(
        &mut self,
        last: &[State],
        time: f64,
        mut start: Vec<f64>,
        condition: &Condition,
    ) -> Result<Vec<State>, Error> {
        /// Number of rounds in which changes have to become this much smaller. Otherwise, the
        /// averages are computed again, which forgets what the rounds have shown. Vibrations
        /// need some of them, because averages say little about these.
        const PATIENCE: usize = 25;
        const PROGRESS: f64 = 0.1;
        /// How often a change is divided if the equations have no solution after it.
        const MOST_DIVISIONS: usize = 6;
        let limit = NEGLIGIBLE * self.options.tolerance;
        let dynamic = self.has_rate();
        // The formula for the first rates also needs the state before, which is another unknown.
        let trend = |states: &[State]| -> Vec<f64> {
            let [.., before, end] = states else {
                panic!("a cycle has steps");
            };
            let pairs = end.values.iter().zip(&before.values);
            pairs.map(|(end, before)| end - before).collect()
        };
        let mut change = trend(last);
        let mut previous = self.next_start(last, time);
        let mut sizes = Vec::new();
        let mut averaged: Option<Averaged> = None;
        let mut mixing = Mixing::default();
        let mut step: Vec<f64> = Vec::new();
        let mut divisions = 0;
        let mut size = f64::INFINITY;
        // The size at the last averages, and the rounds since.
        let mut before = f64::INFINITY;
        let mut rounds = 0;
        for _ in 0..MOST_ROUNDS {
            previous[0].values.clone_from(&start);
            previous[1].values.clone_from(&start);
            add_scaled(&mut previous[1].values, -1.0, &change);
            let states = match self.run(&previous) {
                Ok(states) => states,
                Err(error) if error.is_failed_search() && divisions < MOST_DIVISIONS => {
                    if step.is_empty() {
                        return Err(error);
                    }
                    divisions += 1;
                    self.system = System::new(self.problem)?;
                    mixing = Mixing::default();
                    // Takes back three quarters of the last change.
                    let (own, other) = step.split_at(dynamic.len());
                    add_scaled(&mut start, -0.75, own);
                    add_scaled(&mut change, -0.75, other);
                    step.iter_mut().for_each(|value| *value *= 0.25);
                    continue;
                }
                Err(error) => return Err(error),
            };
            divisions = 0;
            let end = &states[states.len() - 1].values;
            let changes = end.iter().zip(&start).enumerate();
            let residual = changes.map(|(i, (end, start))| match dynamic[i] {
                true => end - start - condition.slope * start - condition.rest[i],
                false => end - start,
            });
            let residual: Vec<f64> = residual.collect();
            rounds += 1;
            if rounds > PATIENCE && size <= PROGRESS * before {
                (rounds, before) = (1, size);
            }
            if averaged.is_none() || rounds > PATIENCE {
                averaged = Some(self.average(&states)?);
                mixing = Mixing::default();
                sizes = self.sizes(&states);
                (rounds, before) = (1, size);
            }
            let averaged = averaged.as_ref().expect("computed above");
            step = self.correct(averaged, condition.slope, &residual, &dynamic)?;
            let sudden = self.sudden_steps(&states, condition.slope, &residual)?;
            sudden.iter().for_each(|&(dof, value)| step[dof] = value);
            let mut other = trend(&states);
            add_scaled(&mut other, -1.0, &change);
            let changes = [&step, &other].map(|error| self.size(&self.dynamic, error, &states));
            size = changes[0].max(changes[1]);
            if size <= limit {
                return Ok(states);
            }
            step.append(&mut other);
            let scale = |values: &mut [f64], inverse: bool| {
                for (field, size) in self.problem.fields.iter().zip(&sizes) {
                    let factor = match inverse {
                        _ if *size == 0.0 => 1.0,
                        true => 1.0 / size,
                        false => *size,
                    };
                    let range = self.problem.dof_range(field);
                    for values in values.chunks_exact_mut(start.len()) {
                        let values = &mut values[range.clone()];
                        values.iter_mut().for_each(|value| *value *= factor);
                    }
                }
            };
            // Unknowns without a rate follow from the others.
            for (value, dynamic) in step.iter_mut().zip(dynamic.iter().cycle()) {
                *value *= f64::from(u8::from(*dynamic));
            }
            scale(&mut step, true);
            mixing.improve(&mut step);
            scale(&mut step, false);
            // These steps are exact until something else changes, unlike what others suggest.
            sudden.iter().for_each(|&(dof, value)| step[dof] = value);
            let (own, other) = step.split_at(dynamic.len());
            add_scaled(&mut start, 1.0, own);
            add_scaled(&mut change, 1.0, other);
        }
        Err(Error::NotConverged {
            iterations: MOST_ROUNDS,
            field: String::new(),
            residual: size,
        })
    }

    /// Whether each unknown belongs to a field with a rate.
    fn has_rate(&self) -> Vec<bool> {
        let mut result = vec![false; self.problem.dof_count()];
        for &field in &self.dynamic {
            result[self.problem.dof_range(&self.problem.fields[field])].fill(true);
        }
        result
    }

    /// The largest changes of all fields so far, including those in a cycle.
    fn sizes(&self, states: &[State]) -> Vec<f64> {
        let mut result = self.largest.clone();
        for state in states {
            let sizes = self.problem.sizes_of_change(&state.values, &self.means);
            for (largest, size) in result.iter_mut().zip(sizes) {
                *largest = size.max(*largest);
            }
        }
        result
    }

    /// The largest size of an error in some fields, compared to their changes.
    fn size(&self, fields: &[usize], error: &[f64], states: &[State]) -> f64 {
        let sizes = self.sizes(states);
        let errors = fields.iter().map(|&index| {
            let range = self.problem.dof_range(&self.problem.fields[index]);
            match local_size(error[range].iter().copied()) {
                0.0 => 0.0,
                error => error / sizes[index],
            }
        });
        // Undefined values must not count as small.
        errors.fold(0.0, |a: f64, b| if b.is_nan() { b } else { a.max(b) })
    }

    /// The linearized equations as means over a cycle.
    fn average(&mut self, states: &[State]) -> Result<Averaged, Error> {
        let problem = self.problem;
        let mut total: Option<(CsrMatrix, CsrMatrix)> = None;
        let factors = [0.0, 1.0].map(|factor| vec![factor; problem.fields.len()]);
        for state in &states[1..] {
            self.system.fit(problem, state);
            let mut pattern = (*self.system.matrix).clone();
            let mut parts = factors.each_ref().map(|factors| {
                pattern.set_zero();
                let kernels = &self.system.kernels;
                let rest = problem.assemble(kernels, state, factors, Some(&mut pattern));
                (pattern.clone(), rest.remote)
            });
            // Rates enter linearly.
            let values = parts[0].0.values().to_vec();
            add_scaled(parts[1].0.values_mut(), -1.0, &values);
            let [(rest, remote), (rates, _)] = &mut parts;
            if !remote.is_empty() {
                let mut entries = vec![Vec::new(); rest.size()];
                remote
                    .iter()
                    .for_each(|part| part.add_entries(&mut entries));
                *rest = rest.with_entries(entries);
            }
            rates
                .values_mut()
                .iter_mut()
                .for_each(|value| *value *= state.time_step / self.options.period);
            rest.values_mut()
                .iter_mut()
                .for_each(|value| *value *= state.time_step);
            total = Some(match total {
                None => (rates.clone(), rest.clone()),
                Some((old_rates, old_rest)) => (sum(old_rates, rates), sum(old_rest, rest)),
            });
        }
        let (rates, rest) = total.expect("a cycle has steps");
        // Both with the same places.
        let (rates, rest) = (add(&rates, &zero(&rest)), add(&zero(&rates), &rest));
        let mut fixed = problem.apply_constraints(&mut states[states.len() - 1].clone())?;
        for field in problem.fields.iter().filter(|field| field.is_sudden) {
            fixed[problem.dof_range(field)].fill(true);
        }
        for (row, fixed) in fixed.iter_mut().enumerate() {
            let entries = rates.row(row).1.iter().chain(rest.row(row).1);
            *fixed |= entries.into_iter().all(|&value| value == 0.0);
        }
        Ok(Averaged { rates, rest, fixed })
    }

    /// Steps of the unknowns whose laws refer to their value before each step in time, such as
    /// the largest one so far.
    ///
    /// A cycle keeps such a value, adds something to it or replaces it, so that averages have no
    /// meaning. What is left of a change at the start follows from the diagonal in each step.
    fn sudden_steps(
        &mut self,
        states: &[State],
        slope: f64,
        residual: &[f64],
    ) -> Result<Vec<(usize, f64)>, Error> {
        let problem = self.problem;
        let fields = problem.fields.iter().filter(|field| field.is_sudden);
        let dofs: Vec<usize> = fields.flat_map(|field| problem.dof_range(field)).collect();
        if dofs.is_empty() {
            return Ok(Vec::new());
        }
        let mut left = vec![1.0; dofs.len()];
        for state in &states[1..] {
            self.system.fit(problem, state);
            let mut matrix = (*self.system.matrix).clone();
            let [without, with] = [0.0, 1.0 / state.time_step].map(|factor| {
                let factors = vec![factor; problem.fields.len()];
                matrix.set_zero();
                problem.assemble(&self.system.kernels, state, &factors, Some(&mut matrix));
                matrix.diagonal()
            });
            for (left, &dof) in left.iter_mut().zip(&dofs) {
                if with[dof] != 0.0 {
                    *left *= (with[dof] - without[dof]) / with[dof];
                }
            }
        }
        let steps = dofs.iter().zip(left).map(|(&dof, left)| {
            // Something that grows with each cycle never settles, which the search will find.
            let factor = Some(slope + 1.0 - left).filter(|factor| *factor > 1e-9);
            (dof, residual[dof] / factor.unwrap_or(1.0))
        });
        Ok(steps.collect())
    }

    /// A step towards the start of a cycle that has no residual.
    ///
    /// For something that settles with a rate `z` per cycle, the exact step is the residual
    /// divided by `slope + 1 - exp(-z)`. This one leaves less than a third of the error,
    /// whatever `z` is: the cycle itself takes care of what is fast, and the averaged
    /// equations of what is slow.
    fn correct(
        &self,
        averaged: &Averaged,
        slope: f64,
        residual: &[f64],
        dynamic: &[bool],
    ) -> Result<Vec<f64>, Error> {
        let Averaged { rates, rest, fixed } = averaged;
        let mut matrix = rest.clone();
        let pairs = matrix.values_mut().iter_mut().zip(rates.values());
        pairs.for_each(|(value, rate)| *value = slope * rate + (slope + 1.0) * *value);
        let mut free = residual.to_vec();
        for ((value, dynamic), fixed) in free.iter_mut().zip(dynamic).zip(fixed) {
            if !dynamic || *fixed {
                *value = 0.0;
            }
        }
        let mut right = vec![0.0; free.len()];
        rates.multiply(&free, &mut right);
        eliminate(&mut matrix, fixed);
        let scale = self.problem.scaling(&matrix);
        matrix.scale_symmetrically(&scale);
        for ((value, scale), fixed) in right.iter_mut().zip(&scale).zip(fixed) {
            *value *= if *fixed { 0.0 } else { *scale };
        }
        let mut step = vec![0.0; right.len()];
        if norm(&right) > 0.0 {
            self.solve(matrix, fixed, &scale, &right, &mut step)?;
        }
        for (i, value) in step.iter_mut().enumerate() {
            let slow = *value * scale[i];
            *value = match dynamic[i] && !fixed[i] {
                true => (residual[i] + slow) / (slope + 1.0),
                false => residual[i],
            };
        }
        Ok(step)
    }

    fn solve(
        &self,
        matrix: CsrMatrix,
        fixed: &[bool],
        scale: &[f64],
        right: &[f64],
        step: &mut [f64],
    ) -> Result<(), Error> {
        /// The step itself is only that of an iteration.
        const ACCURACY: f64 = 1e-3;
        const NEEDED: f64 = 0.1;
        /// Unknowns up to which factors need little time in three dimensions.
        const DIRECT: usize = 60_000;
        let problem = self.problem;
        let is_direct =
            problem.mesh.dimension() < 3 || matrix.size() < DIRECT || problem.has_edges();
        let matrix = std::sync::Arc::new(matrix);
        let solver: Box<dyn Preconditioner> = if is_direct {
            let analysis = Analysis::new(&matrix, None).with_corrections();
            let factors: SparseLu = factors(&matrix, &analysis)?;
            Box::new(factors)
        } else {
            problem.divided_solver(&matrix, fixed, scale, false)
        };
        let options = GmresOptions {
            tolerance: ACCURACY,
            max_iterations: 200,
            ..GmresOptions::default()
        };
        let outcome = gmres(&*matrix, &*solver, right, step, &options);
        if outcome.is_within(NEEDED) {
            Ok(())
        } else {
            Err(Error::Singular)
        }
    }
}

/// Adds a matrix to another one, which mostly has the same places.
fn sum(mut a: CsrMatrix, b: &CsrMatrix) -> CsrMatrix {
    let is_same = |row: usize| a.row(row).0 == b.row(row).0;
    if !(0..a.size()).all(is_same) {
        return add(&a, b);
    }
    add_scaled(a.values_mut(), 1.0, b.values());
    a
}

/// The sum of two matrices, with places for the entries of both.
fn add(a: &CsrMatrix, b: &CsrMatrix) -> CsrMatrix {
    let entries = (0..b.size()).map(|row| {
        let (columns, values) = b.row(row);
        columns
            .iter()
            .copied()
            .zip(values.iter().copied())
            .collect()
    });
    a.with_entries(entries.collect())
}

fn zero(matrix: &CsrMatrix) -> CsrMatrix {
    let mut result = matrix.clone();
    result.set_zero();
    result
}

/// Factors of the new, the present and an earlier start in the change during the cycle that
/// begins with the new one.
///
/// Counted in cycles, the new one is `step` after the present one, which is `last_step` after the
/// earlier one. The formula is exact for all changes up to second order in the number of
/// the cycle, so that nothing is lost if the slow step is not much longer than a cycle. For
/// long ones, it is that of steps in time.
fn slopes(step: f64, last_step: f64) -> [f64; 3] {
    let whole = step + last_step;
    [
        (step + 1.0) * (whole + 1.0) / (step * whole) - 1.0,
        -(whole + 1.0) / (last_step * step),
        (step + 1.0) / (last_step * whole),
    ]
}

#[cfg(test)]
mod tests {
    use weakform_mesh::interval_mesh;

    use super::*;
    use crate::{Element, Region, time};

    fn options(period: f64, end: Option<f64>) -> CycleOptions {
        CycleOptions {
            period,
            end,
            steps: 40,
            tolerance: 1e-3,
            largest_step: f64::INFINITY,
            nonlinear: SolveOptions::default(),
        }
    }

    /// A value that settles with a rate, driven by `1 + sin(2 pi t)`.
    fn driven(rate: f64) -> Problem {
        let mut problem = Problem::new(interval_mesh(0.0, 1.0, 1));
        let field = problem.add_field("value", 1, Element::Linear);
        let source = 1.0 + (std::f64::consts::TAU * time()).sin();
        let sum = field.rate(0) + rate * field.value(0) - source;
        problem.add_term(Region::Volume, field.value_slot(0), sum);
        problem
    }

    #[test]
    fn slopes_are_exact_for_second_order() {
        let value = |cycle: f64| 3.0 * cycle * cycle - 2.0 * cycle + 5.0;
        for (step, last_step) in [(1.0, 1.0), (7.0, 4.0), (1000.0, 700.0)] {
            let [new, present, old] = slopes(step, last_step);
            let change = new * value(step) + present * value(0.0) + old * value(-last_step);
            let exact = value(step + 1.0) - value(step);
            assert!((change / exact - 1.0).abs() < 1e-8);
        }
    }

    #[test]
    fn cycles_settle_at_any_rate() {
        for rate in [1e-6, 1e-3, 0.1, 1.0, 10.0, 1e3] {
            let problem = driven(rate);
            let mut state = problem.zero_state();
            let mut mean = 0.0;
            let mut last = 0.0;
            let report = problem.solve_cycles(&mut state, &options(1.0, None), |state| {
                mean += state.values[0] * (state.time - last);
                last = state.time;
            });
            assert!(report.unwrap().computed <= 12);
            assert!((mean * rate - 1.0).abs() < 1e-4, "{rate}: {}", mean * rate);
        }
    }

    #[test]
    fn slow_changes_are_followed() {
        // It approaches its mean within 1000 cycles.
        let rate = 1e-3;
        let problem = driven(rate);
        let mut state = problem.zero_state();
        let options = options(1.0, Some(2000.0));
        let report = problem.solve_cycles(&mut state, &options, |_| ()).unwrap();
        let w = std::f64::consts::TAU;
        let decay = (-2000.0 * rate).exp();
        let exact = (1.0 - decay) / rate - w * (1.0 - decay) / (rate * rate + w * w);
        let error = state.values[0] / exact - 1.0;
        assert!(error.abs() < 5e-3, "{error}");
        assert!((state.time - 2000.0).abs() < 1e-6);
        assert!(report.computed < 200, "{}", report.computed);
    }
}
