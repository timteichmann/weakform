//! Time integration.

use weakform_symbolic::{Expr, Graph, Part, Symbol};

use crate::solve::{RateFormula, System};
use crate::{Error, Problem, SolveOptions, State};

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

/// Steps may grow by at most this factor, which keeps the method stable.
const LARGEST_GROWTH: f64 = 2.0;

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
        assert!(options.first_step > 0.0);
        let mut system = System::new(self)?;
        let dynamic = self.dynamic_fields();
        let mut report = TransientReport::default();
        // Previous solutions, latest first.
        let mut previous: Vec<State> = vec![state.clone()];
        let mut largest: Vec<f64> = self.field_sizes(&state.values);
        let start = state.time;
        let mut step = options.first_step;
        loop {
            let now = previous[0].time;
            let remaining = options.end - now;
            if remaining <= 1e-10 * (options.end - start).abs() {
                *state = previous.swap_remove(0);
                return Ok(report);
            }
            // Two similar steps at the end are better than a tiny last one.
            let current = if step >= remaining * (1.0 - 1e-9) {
                remaining
            } else if options.tolerance.is_some() && 2.0 * step > remaining {
                remaining / 2.0
            } else {
                step
            };
            let mut next = extrapolate(&previous, now + current);
            let predicted = next.values.clone();
            let rates = backward_difference(&previous, current);
            match self.newton(&mut system, &mut next, &rates, &options.nonlinear) {
                Ok(outcome) => report.newton_iterations += outcome.newton_iterations,
                // A different step may help, but not with equations that have no solution.
                Err(Error::NotConverged { .. } | Error::Singular)
                    if options.tolerance.is_some() =>
                {
                    report.rejected_steps += 1;
                    step = current / 4.0;
                    if step < 1e-12 * (options.end - start) {
                        return Err(Error::StepTooSmall { time: now });
                    }
                    continue;
                }
                Err(error) => return Err(error),
            }
            if let Some(tolerance) = options.tolerance
                && previous.len() > 1
            {
                let (factor, order) = error_factor(&previous, current);
                let sizes = self.field_sizes(&next.values);
                let difference: Vec<f64> = next
                    .values
                    .iter()
                    .zip(&predicted)
                    .map(|(a, b)| factor * (a - b))
                    .collect();
                let errors = self.field_sizes(&difference);
                let error = dynamic
                    .iter()
                    .filter(|&&field| errors[field] > 0.0)
                    .map(|&field| errors[field] / (tolerance * sizes[field].max(largest[field])))
                    .fold(0.0, f64::max);
                let growth = 0.85 * error.max(1e-10).powf(-1.0 / (order + 1.0));
                if error > 1.5 {
                    report.rejected_steps += 1;
                    step = current * growth.clamp(0.1, 0.8);
                    if step < 1e-12 * (options.end - start) {
                        return Err(Error::StepTooSmall { time: now });
                    }
                    continue;
                }
                step = (current * growth.clamp(0.2, LARGEST_GROWTH)).min(options.largest_step);
            }
            for (largest, size) in largest.iter_mut().zip(self.field_sizes(&next.values)) {
                *largest = size.max(*largest);
            }
            report.steps += 1;
            observe(&next);
            previous.insert(0, next);
            previous.truncate(3);
        }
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

    /// Indices of the fields whose time derivative appears in the equations.
    fn dynamic_fields(&self) -> Vec<usize> {
        let mut graph = Graph::default();
        let terms: Vec<_> = self
            .terms
            .iter()
            .map(|term| graph.insert(&term.coefficient))
            .collect();
        let mut fields: Vec<usize> = graph
            .compile(&terms)
            .symbols()
            .iter()
            .filter_map(|symbol| match symbol {
                Symbol::Field(slot) if slot.part == Part::Rate => Some(slot.field.0),
                _ => None,
            })
            .collect();
        fields.sort_unstable();
        fields.dedup();
        fields
    }
}

/// Continues the polynomial through all given states to another time.
fn extrapolate(previous: &[State], time: f64) -> State {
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

/// Backward difference formula of second order, or first order in the first step.
fn backward_difference(previous: &[State], step: f64) -> RateFormula {
    if previous.len() == 1 {
        return RateFormula {
            factor: 1.0 / step,
            history: previous[0].values.iter().map(|x| -x / step).collect(),
        };
    }
    let ratio = step / (previous[0].time - previous[1].time);
    let near = -(1.0 + ratio) / step;
    let far = ratio * ratio / (1.0 + ratio) / step;
    RateFormula {
        factor: (1.0 + 2.0 * ratio) / (1.0 + ratio) / step,
        history: previous[0]
            .values
            .iter()
            .zip(&previous[1].values)
            .map(|(a, b)| near * a + far * b)
            .collect(),
    }
}

/// Error of a step as a fraction of the correction to the extrapolated state.
///
/// Also returns the order that determines how the error depends on the step.
fn error_factor(previous: &[State], h: f64) -> (f64, f64) {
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
