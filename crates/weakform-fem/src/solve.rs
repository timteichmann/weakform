use weakform_linalg::{
    Analysis, CsrMatrix, GmresOptions, Phase, Preconditioner, Schwarz, SparseLu, TwoLevel, gmres,
    norm, timed,
};

use crate::assembly::{Kernel, Residual};
use crate::basis::Element;
use crate::{Error, Problem, State};

/// Residuals below this fraction of the terms that cancel in them are rounding errors.
const ROUNDING: f64 = 1e-13;
/// Steps below this fraction of the solution do not change it any more.
const NEGLIGIBLE_STEP: f64 = 1e-12;
/// Three-dimensional problems above this size are solved iteratively.
const DIRECT_LIMIT: usize = 60_000;
/// Number of unknowns of the parts that are solved exactly by the iterative solver.
const PART_SIZE: usize = 5000;
/// The same for parts with incomplete factorizations, which are cheaper.
const INCOMPLETE_SIZE: usize = 20_000;
/// Smaller diagonal entries of gradients, relative to those of other functions on
/// the same edge, are rounding errors.
const ROUNDED_DIAGONAL: f64 = 1e-12;
/// Diagonal entries of discontinuous fields that are smaller than this, relative to other
/// entries of the row, are what remains of fluxes that cancel.
const CANCELLED_DIAGONAL: f64 = 1e-6;
/// Largest ratio of two steps with the same factors, above which new ones are faster.
const SLOW_CONVERGENCE: f64 = 0.4;
/// Largest number of steps with the same factors.
const LARGEST_REUSE: usize = 12;
/// Largest relative change of the time step for which old factors may still be useful.
const SIMILAR_RATES: f64 = 0.4;
/// Smallest fraction of a Newton step that is taken.
const SMALLEST_DAMPING: f64 = 1.0 / 64.0;

/// Method for the linear systems.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LinearSolver {
    /// Chooses by the size and structure of the problem.
    Automatic,
    /// Sparse LU factorization. Robust, but demanding for large volumes.
    Direct,
    /// GMRES, preconditioned by an incomplete factorization or by exact solutions
    /// on small parts. Needs much less time and memory for large volumes.
    Iterative,
}

#[derive(Clone, Copy, Debug)]
pub struct SolveOptions {
    /// Largest accepted residual of each field, relative to the size of the
    /// contributions that cancel in it.
    pub tolerance: f64,
    pub max_iterations: usize,
    pub linear_solver: LinearSolver,
    pub linear: GmresOptions,
    /// Takes further steps with the same Jacobian as long as they converge quickly,
    /// which needs much less time than a new one.
    pub reuse: bool,
}

impl Default for SolveOptions {
    fn default() -> Self {
        SolveOptions {
            tolerance: 1e-9,
            max_iterations: 25,
            linear_solver: LinearSolver::Automatic,
            linear: GmresOptions::default(),
            reuse: true,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SolveReport {
    /// Steps with a new Jacobian.
    pub newton_iterations: usize,
    /// Sum over all Newton iterations.
    pub linear_iterations: usize,
    /// Largest relative residual of any field.
    pub residual: f64,
}

/// The compiled equations of a problem with storage for their Jacobian.
pub(crate) struct System {
    residual_kernels: Vec<Kernel>,
    pub kernels: Vec<Kernel>,
    pub matrix: CsrMatrix,
    /// Factors of an earlier Jacobian, which may still be close to the current one.
    factors: Option<Factors>,
    analysis: Option<Analysis>,
}

/// A factorized Jacobian with everything that belongs to it.
struct Factors {
    lu: SparseLu,
    scale: Vec<f64>,
    /// Unknowns that are prescribed or have no equation.
    fixed: Vec<bool>,
    /// Size of the terms that cancel in each equation.
    cancelling: Vec<f64>,
    /// Factors of the rates, which depend on the time step.
    rates: Vec<f64>,
}

impl Factors {
    fn is_similar(&self, rates: &RateFormula) -> bool {
        let pairs = self.rates.iter().zip(&rates.factors);
        pairs
            .into_iter()
            .all(|(old, new)| (new - old).abs() <= SIMILAR_RATES * old.abs())
    }

    /// The scaled step for a residual.
    fn step(&self, residual: &Residual) -> Vec<f64> {
        let mut step: Vec<f64> = (0..self.scale.len())
            .map(|i| {
                if self.fixed[i] {
                    0.0
                } else {
                    -residual.values[i] * self.scale[i]
                }
            })
            .collect();
        timed(Phase::Solution, || self.lu.apply(&mut step));
        step
    }
}

/// How steps with old factors ended.
enum Reuse {
    Converged(SolveReport),
    /// The state is closer to the solution than before.
    Slow,
    /// The state is the same as before.
    Failed,
}

/// Expresses the rates of a time step as `factor * values + history`.
pub(crate) struct RateFormula {
    /// For each field.
    pub factors: Vec<f64>,
    pub history: Vec<f64>,
}

impl RateFormula {
    fn update(&self, problem: &Problem, state: &mut State) {
        for (field, factor) in problem.fields.iter().zip(&self.factors) {
            for dof in problem.dof_range(field) {
                state.rates[dof] = factor * state.values[dof] + self.history[dof];
            }
        }
    }
}

impl System {
    pub fn new(problem: &Problem) -> Result<Self, Error> {
        let kernels = problem.compile_kernels(true)?;
        Ok(System {
            residual_kernels: problem.compile_kernels(false)?,
            matrix: problem.create_matrix(&kernels),
            kernels,
            factors: None,
            analysis: None,
        })
    }
}

impl Problem {
    /// Solves the coupled stationary system with Newton's method, starting from `state`.
    ///
    /// Time derivatives are taken to be zero.
    pub fn solve(&self, state: &mut State, options: &SolveOptions) -> Result<SolveReport, Error> {
        assert_eq!(state.values.len(), self.dof_count());
        let mut system = System::new(self)?;
        let rates = RateFormula {
            factors: self.no_rates(),
            history: vec![0.0; self.dof_count()],
        };
        self.newton(&mut system, state, &rates, options)
    }

    /// Factors for the rates of all fields if nothing changes in time.
    pub(crate) fn no_rates(&self) -> Vec<f64> {
        vec![0.0; self.fields.len()]
    }

    fn residual(
        &self,
        system: &System,
        state: &State,
        factors: &[f64],
        fixed: &[bool],
    ) -> Residual {
        let mut residual = timed(Phase::Assembly, || {
            self.assemble(&system.residual_kernels, state, factors, None)
        });
        for (dof, &fixed) in fixed.iter().enumerate() {
            if fixed {
                residual.values[dof] = 0.0;
                residual.magnitudes[dof] = 0.0;
            }
        }
        residual
    }

    pub(crate) fn newton(
        &self,
        system: &mut System,
        state: &mut State,
        rates: &RateFormula,
        options: &SolveOptions,
    ) -> Result<SolveReport, Error> {
        // Prescribed values are not imposed at once, which would create steep
        // gradients next to the boundary. They are part of the first step instead,
        // so that the linearized equations spread the change over the volume.
        let mut target = state.clone();
        let mut fixed = self.apply_constraints(&mut target)?;
        // Within a study in time, the last factors often lead to the solution.
        if system.factors.as_ref().is_some_and(|f| f.is_similar(rates)) {
            let start = state.clone();
            state.values.clone_from(&target.values);
            match self.reuse_factors(system, state, rates, options, None)? {
                Reuse::Converged(report) => return Ok(report),
                Reuse::Slow => {}
                Reuse::Failed => *state = start,
            }
        }
        system.factors = None;
        let target = target.values;
        let gap_to_target = |state: &State, fixed: &[bool]| -> Vec<f64> {
            (0..fixed.len())
                .map(|i| {
                    if fixed[i] {
                        target[i] - state.values[i]
                    } else {
                        0.0
                    }
                })
                .collect()
        };
        let mut gap = gap_to_target(state, &fixed);
        rates.update(self, state);
        let mut linear_iterations = 0;
        // Size of the terms `J x` before they cancel, from the previous iteration.
        // Contributions can cancel almost completely, for example in stress-free
        // thermal expansion, which leaves only rounding errors to compare with.
        let mut cancelling = vec![0.0; self.dof_count()];
        // Largest contributions to each field in any iteration so far.
        let mut peaks = vec![0.0; self.fields.len()];
        let mut residual = self.residual(system, state, &rates.factors, &fixed);
        // Relative size of the last step if its linear system was solved accurately.
        let mut last_step = f64::INFINITY;
        let mut is_direct = match options.linear_solver {
            LinearSolver::Direct => true,
            LinearSolver::Iterative => false,
            LinearSolver::Automatic => {
                // Fields on edges lead to sparse factors but slow iterations. Distant
                // sources couple too much for incomplete factors.
                self.dimension() < 3
                    || !self.distant.is_empty()
                    || system.matrix.size() < DIRECT_LIMIT
                    || self.fields.iter().any(|f| f.element.is_edge())
            }
        };
        let typical = self.typical_values();
        for iteration in 0.. {
            let (field, size) = self.worst_field(&residual, &cancelling, &mut peaks);
            let is_constrained = gap.iter().all(|&gap| gap == 0.0);
            if is_constrained && (size <= options.tolerance || last_step <= NEGLIGIBLE_STEP) {
                return Ok(SolveReport {
                    newton_iterations: iteration,
                    linear_iterations,
                    residual: size.min(last_step),
                });
            }
            if iteration >= options.max_iterations || !size.is_finite() {
                return Err(Error::NotConverged {
                    iterations: iteration,
                    field,
                    residual: size,
                });
            }

            let matrix = &mut system.matrix;
            matrix.set_zero();
            let mut inactive = Vec::new();
            timed(Phase::Assembly, || {
                self.assemble(&system.kernels, state, &rates.factors, Some(matrix))
            });
            for (row, size) in cancelling.iter_mut().enumerate() {
                let (columns, values) = matrix.row(row);
                if values.iter().all(|&value| value == 0.0) {
                    // No equation refers to this unknown, for instance because
                    // its field exists only in another domain.
                    fixed[row] = true;
                    inactive.push(row);
                }
                *size = columns
                    .iter()
                    .zip(values)
                    .map(|(&column, value)| {
                        let column = column as usize;
                        let size = state.values[column].abs().max(typical[column]);
                        let size = size + gap[column].abs();
                        value.abs() * size
                    })
                    .sum();
            }
            for row in inactive {
                gap[row] = 0.0;
            }
            let mut lifting = vec![0.0; gap.len()];
            matrix.multiply(&gap, &mut lifting);
            eliminate(matrix, &fixed);
            // Fields may differ by many orders of magnitude. Scaling the diagonal
            // to one makes their residuals comparable.
            let scale = self.scaling(matrix);
            matrix.scale_symmetrically(&scale);
            // Right-hand side for a residual and a fraction of the gap that remains.
            let right_hand_side = |residual: &Residual, remaining: f64| -> Vec<f64> {
                (0..gap.len())
                    .map(|i| {
                        if fixed[i] {
                            remaining * gap[i]
                        } else {
                            -(residual.values[i] + remaining * lifting[i]) * scale[i]
                        }
                    })
                    .collect()
            };
            let rhs = right_hand_side(&residual, 1.0);
            let mut step = vec![0.0; rhs.len()];
            let matrix = &system.matrix;
            let old = state.values.clone();
            // Size of the solution in the same scaling as the step.
            let position = old.iter().zip(&scale).map(|(x, s)| (x / s).powi(2));
            let position = position.sum::<f64>().sqrt();
            let mut damping = 1.0;
            let factors = is_direct.then(|| {
                let analysis = timed(Phase::Analysis, || {
                    Analysis::new(matrix, system.analysis.as_ref())
                });
                let analysis = system.analysis.insert(analysis);
                timed(Phase::Factorization, || {
                    SparseLu::with_analysis(matrix, analysis)
                })
            });
            let divided;
            let preconditioner: &dyn Preconditioner = match &factors {
                Some(factors) => factors,
                None => {
                    divided = timed(Phase::Factorization, || {
                        self.divided_solver(matrix, &fixed, &scale)
                    });
                    &*divided
                }
            };
            // Iterations also correct for rounding errors of the direct solver.
            let linear = if is_direct {
                GmresOptions {
                    max_iterations: 60,
                    restart: 30,
                    ..options.linear
                }
            } else {
                options.linear
            };
            let outcome = timed(Phase::Solution, || {
                gmres(matrix, preconditioner, &rhs, &mut step, &linear)
            });
            linear_iterations += outcome.iterations;
            if outcome.relative_residual.is_nan() || outcome.relative_residual > 1e-2 {
                if is_direct || options.linear_solver == LinearSolver::Iterative {
                    return Err(Error::Singular);
                }
                // Repeats this iteration.
                is_direct = true;
                continue;
            }
            // Of a step that is mostly rounding errors, only the size matters.
            let is_reliable = outcome.relative_residual <= 1e-4;
            last_step = relative_step(&step, position, is_reliable);
            // Size of the step that the preconditioner alone would take.
            let approximate_step = |mut rhs: Vec<f64>| {
                timed(Phase::Solution, || preconditioner.apply(&mut rhs));
                norm(&rhs)
            };
            let current = approximate_step(rhs);
            loop {
                advance(state, &old, &step, &scale, damping);
                rates.update(self, state);
                residual = self.residual(system, state, &rates.factors, &fixed);
                // The next step with the same Jacobian shows whether this one
                // comes closer to the solution, independent of any scaling.
                let next = approximate_step(right_hand_side(&residual, 1.0 - damping));
                let is_negligible = current <= 1e-8 * position;
                if is_negligible || next <= (1.0 - damping / 4.0) * current {
                    break;
                }
                damping /= 2.0;
                if damping < SMALLEST_DAMPING {
                    break;
                }
            }
            if damping == 1.0 {
                // Without rounding errors, so that the gap vanishes exactly. This
                // includes unknowns without an equation, which must not drift.
                for (i, value) in state.values.iter_mut().enumerate() {
                    if fixed[i] {
                        *value = target[i];
                    }
                }
            }
            gap = gap_to_target(state, &fixed);
            if let Some(lu) = factors.filter(|_| options.reuse)
                && gap.iter().all(|&gap| gap == 0.0)
            {
                system.factors = Some(Factors {
                    lu,
                    scale,
                    fixed: fixed.clone(),
                    cancelling: cancelling.clone(),
                    rates: rates.factors.clone(),
                });
                match self.reuse_factors(system, state, rates, options, Some(current))? {
                    Reuse::Converged(report) => {
                        return Ok(SolveReport {
                            newton_iterations: iteration + 1,
                            linear_iterations,
                            ..report
                        });
                    }
                    Reuse::Slow => residual = self.residual(system, state, &rates.factors, &fixed),
                    Reuse::Failed => {}
                }
            }
        }
        unreachable!("the iteration only ends by returning")
    }

    /// Improves a state with the factors of an earlier Jacobian as long as this
    /// converges quickly. Prescribed values must be in place.
    ///
    /// `last` is the size of the step before with the same factors.
    fn reuse_factors(
        &self,
        system: &System,
        state: &mut State,
        rates: &RateFormula,
        options: &SolveOptions,
        mut last: Option<f64>,
    ) -> Result<Reuse, Error> {
        let factors = system.factors.as_ref().expect("checked by the caller");
        let mut peaks = vec![0.0; self.fields.len()];
        let start = state.clone();
        rates.update(self, state);
        let mut residual = self.residual(system, state, &rates.factors, &factors.fixed);
        for iteration in 0.. {
            let (_, size) = self.worst_field(&residual, &factors.cancelling, &mut peaks);
            if size <= options.tolerance {
                return Ok(Reuse::Converged(SolveReport {
                    newton_iterations: 0,
                    linear_iterations: 0,
                    residual: size,
                }));
            }
            let step = factors.step(&residual);
            let current = norm(&step);
            let is_worse = !current.is_finite() || last.is_some_and(|last| current >= last);
            if is_worse && iteration > 0 {
                *state = start;
                return Ok(Reuse::Failed);
            }
            let is_slow = last.is_some_and(|last| current > SLOW_CONVERGENCE * last);
            if is_worse || is_slow || iteration == LARGEST_REUSE {
                return Ok(Reuse::Slow);
            }
            last = Some(current);
            let old = state.values.clone();
            advance(state, &old, &step, &factors.scale, 1.0);
            rates.update(self, state);
            residual = self.residual(system, state, &rates.factors, &factors.fixed);
        }
        unreachable!("the iteration only ends by returning")
    }

    /// Combines exact solutions on small parts with one for smooth changes.
    fn divided_solver<'a>(
        &self,
        matrix: &'a CsrMatrix,
        fixed: &[bool],
        scale: &[f64],
    ) -> Box<dyn Preconditioner + 'a> {
        // Often sufficient, and it needs the least memory.
        let is_simple = self
            .fields
            .iter()
            .all(|f| f.element.is_nodal() || f.element == Element::Uniform)
            && self.terms.iter().all(|t| !t.region.is_inner())
            && (0..matrix.size()).all(|row| matrix.get(row, row) != 0.0);
        let incomplete =
            || Schwarz::incomplete(matrix, &self.compact_parts(INCOMPLETE_SIZE), 0).ok();
        let incomplete = is_simple.then(incomplete).flatten();
        let smoother: Box<dyn Preconditioner> = match incomplete {
            Some(factors) => Box::new(factors),
            None => Box::new(Schwarz::new(matrix, &self.compact_parts(PART_SIZE), 1)),
        };
        Box::new(TwoLevel::new(
            matrix,
            smoother,
            self.aggregates(fixed, scale),
        ))
    }

    /// Factors that bring the diagonal of a matrix to one.
    ///
    /// Rows without a diagonal entry, such as those of a pressure, are scaled by
    /// their largest entry after the scaling of the columns.
    pub(crate) fn scaling(&self, matrix: &CsrMatrix) -> Vec<f64> {
        let size = matrix.size();
        let mut diagonal: Vec<f64> = (0..size).map(|row| matrix.get(row, row).abs()).collect();
        // Fluxes through a discontinuous cell can cancel on the diagonal, such as those of
        // mass at an outlet. The other entries of the row show its true size, because
        // the parts of such a field have values of a similar size.
        let is_discontinuous =
            |element: Element| matches!(element, Element::Constant | Element::DiscontinuousLinear);
        for field in self.fields.iter().filter(|f| is_discontinuous(f.element)) {
            let range = self.dof_range(field);
            for row in range.clone() {
                let (columns, values) = matrix.row(row);
                let entries = columns.iter().zip(values);
                let own = entries.filter(|&(&column, _)| range.contains(&(column as usize)));
                let largest = own.map(|(_, value)| value.abs()).fold(0.0, f64::max);
                if diagonal[row] < CANCELLED_DIAGONAL * largest {
                    diagonal[row] = largest;
                }
            }
        }
        // Gradients have no curl. Without other terms, all that is left on their
        // diagonal are rounding errors, compared to the other function of the edge.
        let mut is_rounded = vec![false; size];
        let edges = self.mesh.edges().len();
        for field in self
            .fields
            .iter()
            .filter(|f| f.element == Element::QuadraticEdge)
        {
            for first in field.offset..field.offset + edges {
                let second = first + edges;
                is_rounded[second] = diagonal[second] <= ROUNDED_DIAGONAL * diagonal[first];
            }
        }
        let mut scale = vec![1.0; size];
        for row in (0..size).filter(|&row| diagonal[row] > 0.0 && !is_rounded[row]) {
            scale[row] = diagonal[row].sqrt().recip();
        }
        // Largest entry of a row in the columns that are scaled already.
        let largest = |row: usize, scale: &[f64], is_scaled: &dyn Fn(usize) -> bool| {
            let (columns, values) = matrix.row(row);
            let entries = columns.iter().map(|&column| column as usize).zip(values);
            entries
                .filter(|&(column, _)| is_scaled(column))
                .map(|(column, value)| value.abs() * scale[column])
                .fold(0.0, f64::max)
        };
        let is_empty = |row: usize| diagonal[row] == 0.0 && !is_rounded[row];
        for row in (0..size).filter(|&row| is_empty(row)) {
            let largest = largest(row, &scale, &|j| diagonal[j] > 0.0 && !is_rounded[j]);
            if largest > 0.0 {
                scale[row] = largest.recip();
            }
        }
        for row in (0..size).filter(|&row| is_rounded[row]) {
            let largest = largest(row, &scale, &is_empty);
            if largest > 0.0 {
                scale[row] = largest.recip();
            } else if diagonal[row] > 0.0 {
                scale[row] = diagonal[row].sqrt().recip();
            }
        }
        scale
    }

    /// Name and relative residual of the field that is furthest from convergence.
    fn worst_field(
        &self,
        residual: &Residual,
        cancelling: &[f64],
        peaks: &mut [f64],
    ) -> (String, f64) {
        let mut worst = (String::new(), 0.0);
        for (field, peak) in self.fields.iter().zip(peaks) {
            let range = self.dof_range(field);
            let value = norm(&residual.values[range.clone()]);
            let magnitude = norm(&residual.magnitudes[range.clone()]);
            *peak = magnitude.max(*peak);
            // Rounding errors are compared with the peak rather than ignored: in a
            // problem without solution the state grows until everything is rounding.
            let cancelling = norm(&cancelling[range]);
            let reference = if value <= ROUNDING * cancelling {
                // While a field is almost zero, all of it may be rounding errors.
                if field.typical_size > 0.0 {
                    peak.max(cancelling)
                } else {
                    *peak
                }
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

/// Size of a step relative to the solution, or infinity if it is not reliable.
fn relative_step(step: &[f64], position: f64, is_reliable: bool) -> f64 {
    if is_reliable && position > 0.0 {
        norm(step) / position
    } else {
        f64::INFINITY
    }
}

/// Moves the state from `old` by a fraction of a scaled step.
fn advance(state: &mut State, old: &[f64], step: &[f64], scale: &[f64], damping: f64) {
    for (i, value) in state.values.iter_mut().enumerate() {
        *value = old[i] + damping * step[i] * scale[i];
    }
}

/// Replaces the rows and columns of fixed unknowns by those of the identity.
///
/// Dropping the columns is valid because fixed unknowns do not change in a step.
pub(crate) fn eliminate(matrix: &mut CsrMatrix, fixed: &[bool]) {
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
