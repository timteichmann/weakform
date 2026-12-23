use weakform_linalg::{GmresOptions, Ilu0, TwoLevel, gmres, norm};

use crate::problem::Residual;
use crate::{Error, Problem, State};

/// Residuals below this fraction of the terms that cancel in them are rounding errors.
const ROUNDING: f64 = 1e-13;

#[derive(Clone, Copy, Debug)]
pub struct SolveOptions {
    /// Largest accepted residual of each field, relative to the size of the
    /// contributions that cancel in it.
    pub tolerance: f64,
    pub max_iterations: usize,
    pub linear: GmresOptions,
}

impl Default for SolveOptions {
    fn default() -> Self {
        SolveOptions {
            tolerance: 1e-9,
            max_iterations: 25,
            linear: GmresOptions::default(),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SolveReport {
    pub newton_iterations: usize,
    /// Sum over all Newton iterations.
    pub linear_iterations: usize,
    /// Largest relative residual of any field.
    pub residual: f64,
}

impl Problem {
    /// Solves the coupled stationary system with Newton's method, starting from `state`.
    pub fn solve(&self, state: &mut State, options: &SolveOptions) -> Result<SolveReport, Error> {
        assert_eq!(state.0.len(), self.dof_count());
        let fixed = self.apply_constraints(state)?;
        let residual_kernels = self.compile_kernels(false)?;
        let kernels = self.compile_kernels(true)?;
        let mut matrix = self.create_matrix(&kernels);
        let mut linear_iterations = 0;
        // Size of the terms `J x` before they cancel, from the previous iteration.
        // Contributions can cancel almost completely, for example in stress-free
        // thermal expansion, which leaves only rounding errors to compare with.
        let mut cancelling = vec![0.0; self.dof_count()];
        // Largest contributions to each field in any iteration so far.
        let mut peaks = vec![0.0; self.fields().len()];
        for iteration in 0.. {
            let mut residual = self.assemble(&residual_kernels, state, None);
            for (dof, &fixed) in fixed.iter().enumerate() {
                if fixed {
                    residual.values[dof] = 0.0;
                    residual.magnitudes[dof] = 0.0;
                }
            }
            let (field, size) = self.worst_field(&residual, &cancelling, &mut peaks);
            if size <= options.tolerance {
                return Ok(SolveReport {
                    newton_iterations: iteration,
                    linear_iterations,
                    residual: size,
                });
            }
            if iteration >= options.max_iterations || !size.is_finite() {
                return Err(Error::NotConverged {
                    iterations: iteration,
                    field,
                    residual: size,
                });
            }

            matrix.set_zero();
            self.assemble(&kernels, state, Some(&mut matrix));
            for (row, size) in cancelling.iter_mut().enumerate() {
                let (columns, values) = matrix.row(row);
                *size = columns
                    .iter()
                    .zip(values)
                    .map(|(&column, value)| (value * state.0[column as usize]).abs())
                    .sum();
            }
            eliminate(&mut matrix, &fixed);
            // Fields may differ by many orders of magnitude. Scaling the diagonal
            // to one makes their residuals comparable.
            let scale: Vec<f64> = (0..matrix.size())
                .map(|row| match matrix.get(row, row).abs() {
                    0.0 => 1.0,
                    diagonal => diagonal.sqrt().recip(),
                })
                .collect();
            matrix.scale_symmetrically(&scale);
            let rhs: Vec<f64> = residual
                .values
                .iter()
                .zip(&scale)
                .map(|(r, s)| -r * s)
                .collect();
            let smoother = Ilu0::new(&matrix).map_err(Error::Factorization)?;
            let preconditioner = TwoLevel::new(&matrix, smoother, self.aggregates(&fixed, &scale));
            let mut step = vec![0.0; rhs.len()];
            // An inaccurate step is corrected by the next Newton iteration, so the
            // linear solver does not have to converge fully.
            let outcome = gmres(&matrix, &preconditioner, &rhs, &mut step, &options.linear);
            linear_iterations += outcome.iterations;
            for ((value, step), scale) in state.0.iter_mut().zip(&step).zip(&scale) {
                *value += step * scale;
            }
        }
        unreachable!("the iteration only ends by returning")
    }

    /// Name and relative residual of the field that is furthest from convergence.
    fn worst_field(
        &self,
        residual: &Residual,
        cancelling: &[f64],
        peaks: &mut [f64],
    ) -> (String, f64) {
        let mut worst = (String::new(), 0.0);
        for (field, peak) in self.fields().iter().zip(peaks) {
            let range = self.dof_range(field);
            let value = norm(&residual.values[range.clone()]);
            let magnitude = norm(&residual.magnitudes[range.clone()]);
            *peak = magnitude.max(*peak);
            // Rounding errors are compared with the peak rather than ignored: in a
            // problem without solution the state grows until everything is rounding.
            let reference = if value <= ROUNDING * norm(&cancelling[range]) {
                *peak
            } else {
                magnitude
            };
            let size = if value == 0.0 { 0.0 } else { value / reference };
            if size > worst.1 || size.is_nan() {
                worst = (field.name.clone(), size);
            }
        }
        worst
    }
}

/// Replaces the rows and columns of fixed unknowns by those of the identity.
///
/// Dropping the columns is valid because fixed unknowns do not change in a step.
fn eliminate(matrix: &mut weakform_linalg::CsrMatrix, fixed: &[bool]) {
    for row in 0..matrix.size() {
        let (columns, values) = matrix.row_mut(row);
        for (&column, value) in columns.iter().zip(values) {
            let column = column as usize;
            if fixed[row] || fixed[column] {
                *value = if row == column { 1.0 } else { 0.0 };
            }
        }
    }
}
