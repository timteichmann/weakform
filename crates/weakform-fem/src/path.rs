//! Solutions that are found by raising loads from zero.

use weakform_symbolic::{Expr, Symbol};

use crate::problem::{Constraint, Term};
use crate::{Error, Problem, SolveOptions, SolveReport, State};

/// The part of loads on the way of [`Problem::solve_along_path`], from 0 to 1.
///
/// It is 1 in all other solutions, so that a factor in front of a load does not affect them.
pub fn load_share() -> Expr {
    Expr::symbol(Symbol::LoadShare)
}

/// The value of an expression with some part of the loads.
pub(crate) fn at_share(expr: &Expr, share: f64) -> Expr {
    if !expr.contains(Symbol::LoadShare) {
        return expr.clone();
    }
    expr.substitute(&|symbol| (symbol == Symbol::LoadShare).then(|| share.into()))
}

impl Problem {
    /// Solves the stationary system by raising the loads from zero, as far at once as the
    /// solver allows.
    ///
    /// This finds solutions that are too far from `state` for [`Problem::solve`], as long as
    /// one without loads is easy to find. Loads are what contains [`load_share`].
    /// `progress` gets the number of steps and the part that is left.
    pub fn solve_along_path(
        &self,
        state: &mut State,
        options: &SolveOptions,
        progress: &mut dyn FnMut(usize, f64),
    ) -> Result<SolveReport, Error> {
        /// Change of the share in a step below which there seems to be no solution.
        const SMALLEST_STEP: f64 = 1e-9;
        const LARGEST_STEP_COUNT: usize = 500;
        /// Iterations after which steps are not extended, and after which they fail.
        const FEW_ITERATIONS: usize = 6;
        const MANY_ITERATIONS: usize = 15;
        let mut report = self.with_share(0.0).solve(state, options)?;
        let on_the_way = SolveOptions {
            max_iterations: options.max_iterations.min(MANY_ITERATIONS),
            patience: Some(3),
            ..*options
        };
        let mut share = 0.0;
        let mut step: f64 = 1.0;
        // The solution before the last one, which shows where the next one is.
        let mut before: Option<(f64, Vec<f64>)> = None;
        for count in 1..=LARGEST_STEP_COUNT {
            let next = match share + step {
                next if next > 1.0 - 1e-6 => 1.0,
                next => next,
            };
            let problem = match next {
                1.0 => None,
                _ => Some(self.with_share(next)),
            };
            let problem = problem.as_ref().unwrap_or(self);
            let mut trial = state.clone();
            if let Some((earlier, values)) = &before {
                let factor = (next - share) / (share - earlier);
                for (value, earlier) in trial.values.iter_mut().zip(values) {
                    *value += factor * (*value - earlier);
                }
            }
            match problem.solve(&mut trial, &on_the_way) {
                Ok(outcome) => {
                    report.newton_iterations += outcome.newton_iterations;
                    report.linear_iterations += outcome.linear_iterations;
                    report.residual = outcome.residual;
                    let last = std::mem::replace(state, trial);
                    before = Some((share, last.values));
                    share = next;
                    progress(count, 1.0 - share);
                    if share == 1.0 {
                        return Ok(report);
                    }
                    if outcome.newton_iterations <= FEW_ITERATIONS {
                        step *= 2.0;
                    }
                }
                Err(error) if error.is_failed_search() && step > SMALLEST_STEP => {
                    step /= 4.0;
                    if step <= SMALLEST_STEP {
                        return Err(error);
                    }
                }
                Err(error) => return Err(error),
            }
        }
        Err(Error::NotConverged {
            iterations: report.newton_iterations,
            field: String::new(),
            residual: 1.0 - share,
        })
    }

    /// The same problem with some part of the loads.
    fn with_share(&self, share: f64) -> Problem {
        let terms = self.terms.iter().map(|term| Term {
            coefficient: at_share(&term.coefficient, share),
            ..term.clone()
        });
        let mut constraints = self.constraints.clone();
        for value in constraints.iter_mut().flat_map(Constraint::values_mut) {
            *value = at_share(value, share);
        }
        let mut problem = self.with_equations(terms.collect(), constraints);
        problem.distant.clone_from(&self.distant);
        problem
    }
}
