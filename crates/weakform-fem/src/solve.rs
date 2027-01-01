use std::borrow::Cow;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, PoisonError};

use weakform_kernels::add_scaled;
use weakform_linalg::{
    Analysis, BlockIlu0, Border, Condensed, CsrMatrix, GmresOptions, Inner, Multigrid,
    MultigridOptions, Nested, Operator, Overlay, Phase, Preconditioner, Schwarz, SparseLu, Sweep,
    TwoLevel, dot, gmres, norm, timed,
};
use weakform_symbolic::Symbol;

use crate::assembly::{Kernel, Remote, Residual};
use crate::basis::Element;
use crate::local::Locals;
use crate::meeting::{Meetings, Way};
use crate::problem::{FieldData, Term};
use crate::transient::local_size;
use crate::{Error, Problem, Region, State};

/// Residuals below this fraction of the terms that cancel in them are rounding errors.
const ROUNDING: f64 = 1e-13;
/// Steps below this fraction of the solution do not change it any more.
const NEGLIGIBLE_STEP: f64 = 1e-12;
/// Three-dimensional problems above this size are solved iteratively.
const DIRECT_LIMIT: usize = 60_000;
/// The same for fields whose components are carried in many directions.
const SWEPT_DIRECT_LIMIT: usize = 5_000;
/// The same for linear elements, for which iterations are fastest.
const LINEAR_DIRECT_LIMIT: usize = 15_000;
/// Differences between opposite entries of a scaled matrix that are rounding errors.
const ROUNDED_ASYMMETRY: f64 = 1e-9;
/// The same for discontinuous fields, times the unknowns of each cell: the more there are,
/// the more unknowns are connected.
const DIRECT_BLOCKS: usize = 600_000;
/// Iterations are slow for problems with a pressure, so that factors with up to this many
/// values, which take about 3 GB, are used for them.
const DIRECT_VALUES: usize = 400_000_000;
/// The same where the corners of elements help the iterations.
const DIRECT_NESTED_VALUES: usize = 200_000_000;
/// Above this number of unknowns, factors for fields on edges are expected to have more
/// values than that. Counting them would take a large part of the time.
const DIRECT_EDGES: usize = 150_000;
/// How accurately the corners of quadratic elements are solved for.
const CORNER_TOLERANCE: f64 = 0.1;
const CORNER_ITERATIONS: usize = 30;
/// Up to this number of unknowns there, factors are faster and need little memory.
const DIRECT_CORNERS: usize = 20_000;
/// Number of unknowns of the parts that are solved exactly by the iterative solver.
const PART_SIZE: usize = 5000;
/// The same for parts with incomplete factorizations, which are cheaper.
const INCOMPLETE_SIZE: usize = 20_000;
/// Problems in time with discontinuous fields above this size are solved iteratively.
const LOCAL_LIMIT: usize = 2000;
/// Largest number of iterations for them, after which a direct solution is faster.
const LOCAL_ITERATIONS: usize = 120;
/// Iterations with the corners of elements before other solvers take over. Thin parts that
/// bend without a change of their volume need many.
const MOST_CORNER_STEPS: usize = 100;
/// Relative error of a linear system above which factors with single precision are not good
/// enough. Further steps correct for smaller ones.
const NEEDED_ACCURACY: f64 = 1e-6;
/// Number of cells of the parts for discontinuous fields.
const CELLS_PER_PART: usize = 200;
/// Smaller diagonal entries of gradients, relative to those of other functions on the same
/// edge, are rounding errors or terms that only make a potential unique.
const ROUNDED_DIAGONAL: f64 = 1e-6;
/// Diagonal entries of discontinuous fields that are smaller than this, relative to other
/// entries of the row, are what remains of fluxes that cancel.
const CANCELLED_DIAGONAL: f64 = 1e-6;
/// Largest ratio of two steps with the same factors, above which new ones are faster.
const SLOW_CONVERGENCE: f64 = 0.8;
/// The same if linear systems are solved by iteration. A step with earlier factors then takes
/// nearly as many iterations as one with new factors, which comes closer to the solution by
/// [`ITERATIVE_TOLERANCE`]. With this ratio, that takes 8 steps with earlier factors.
const SLOW_ITERATIVE_CONVERGENCE: f64 = 0.3;
/// Accuracy of linear systems that are solved with an earlier Jacobian by iteration. That
/// Jacobian rarely brings a step closer to the solution than by this factor, and the steps
/// after it correct for the rest.
const REUSED_TOLERANCE: f64 = 1e-2;
/// The same for a new Jacobian.
const ITERATIVE_TOLERANCE: f64 = 1e-4;
/// Iterations after which a less accurate step is taken, as the next one with a new Jacobian
/// comes closer to the solution than many more of them.
const ENOUGH_ITERATIONS: usize = 300;
/// Iterations for remote couplings after which factors should include them.
const MOST_FOR_REMOTE: usize = 60;
/// Largest number of entries of remote couplings that factors may include.
const DENSE_VALUES: usize = 20_000_000;
/// Largest number of steps with the same factors.
const LARGEST_REUSE: usize = 20;
/// Largest relative change of the time step for which old factors may still be useful.
const SIMILAR_RATES: f64 = 0.4;
/// Steps below this fraction of the solution are accepted if they do not become shorter in
/// several iterations. Errors of the discretization are much larger.
const TINY_STEP: f64 = 1e-5;
const MOST_WITHOUT_PROGRESS: usize = 4;
/// Relative change of a density in a step after which the next one hardly changes it, see
/// [`Problem::set_exponent`].
const SMALL_GROWTH: f64 = 1e-2;
/// Smallest fraction of a Newton step that is taken.
const SMALLEST_DAMPING: f64 = 1.0 / 64.0;
/// How much longer the next step may be than this one at the end of such a range.
const FAR_OFF: f64 = 4.0;
/// How often a step is shortened to find a small range in which the equations hold.
const MOST_TRIALS: usize = 12;
/// Trials where the Jacobian leaves something out. Its steps have only roughly the right
/// direction, so much shorter ones do not come closer, but a new Jacobian does.
const MOST_TRIALS_OF_INCOMPLETE: usize = 3;
/// Force along a step that may point back at its end, compared to that at its start.
const LARGEST_REVERSAL: f64 = 0.5;
/// Fraction below which a step is much shortened.
const LARGE_DAMPING: f64 = 0.2;
/// Growth of a step that even a small part of the last one leads to, after which another way
/// to the solution is better if there is one.
const LOST: f64 = 1.5;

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
    /// Number of much shortened steps in a row after which the solution seems to be too far
    /// away, if there is another way to find it. The same holds after about twice as many
    /// steps that come no closer.
    pub patience: Option<usize>,
    /// Iterations for all linear systems together, after which the same holds.
    pub most_linear_iterations: usize,
    /// Ends when the next step would be smaller than this fraction of the first one, which
    /// suffices on the way to a solution. Zero to reach `tolerance`.
    pub roughness: f64,
    /// Set by another thread to end the solution with [`Error::Stopped`].
    pub signal: Option<&'static AtomicBool>,
}

impl Default for SolveOptions {
    fn default() -> Self {
        SolveOptions {
            tolerance: 1e-9,
            max_iterations: 25,
            linear_solver: LinearSolver::Automatic,
            linear: GmresOptions::default(),
            reuse: true,
            patience: None,
            most_linear_iterations: usize::MAX,
            roughness: 0.0,
            signal: None,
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
    /// Set if there is no stationary solution and the state is the mean of one that
    /// fluctuates by this much, compared to its size.
    pub fluctuation: Option<f64>,
}

/// The compiled equations of a problem with storage for their Jacobian.
pub(crate) struct System {
    residual_kernels: Vec<Kernel>,
    pub kernels: Vec<Kernel>,
    pub matrix: Arc<CsrMatrix>,
    /// Errors of each unknown because its equation adds something of a certain size to
    /// values, see [`Problem::set_reference`].
    pub rounding: Vec<f64>,
    /// Cells that meet across gaps, whose couplings the matrix contains.
    meetings: Meetings,
    /// Whether terms can use values at the beginning of a step.
    has_delay: bool,
    /// Whether the Jacobian leaves out how derivatives in control volumes depend on their
    /// neighbors.
    pub leaves_out: bool,
    /// The Jacobian of a long step on that way, which guides iterations with `matrix`.
    guide: Option<Arc<CsrMatrix>>,
    /// What the matrix does not contain of the current Jacobian.
    remote: Vec<Box<dyn Remote>>,
    /// Factors of an earlier Jacobian, which may still be close to the current one.
    factors: Option<Factors>,
    /// Whether the last factors are still useful at the start of a step in time.
    trust: Trust,
    /// Whether the factors have to include the remote couplings.
    completes: Completes,
    /// How to factorize the matrix with the remote couplings.
    complete_analysis: Option<Analysis>,
    /// Whether there has been enough memory for factors before.
    has_room: bool,
    /// Whether iterations for discontinuous fields took too long before.
    needs_direct: bool,
    /// Whether factors would need too much memory, so that only iterations are left.
    lacks_room: bool,
    /// Whether solving for the corners of elements has not helped the iterations.
    has_slow_corners: bool,
    /// Resistance on the way to a solution.
    hold: Option<Hold>,
    /// Equations that are solved in each cell. `None` if there are none or if this has failed.
    locals: Option<Locals>,
}

/// Remembers how often factors of the step before have not led to the solution.
#[derive(Default)]
struct Trust {
    /// Number of steps that do not try them after the last failure.
    pause: usize,
    /// How many of these are left.
    remaining: usize,
}

impl Trust {
    /// Whether to try the factors in this step.
    fn is_due(&mut self) -> bool {
        let is_due = self.remaining == 0;
        self.remaining = self.remaining.saturating_sub(1);
        is_due
    }

    fn record(&mut self, has_converged: bool) {
        const LONGEST_PAUSE: usize = 7;
        self.pause = match has_converged {
            true => 0,
            false => (2 * self.pause + 1).min(LONGEST_PAUSE),
        };
        self.remaining = self.pause;
    }
}

/// Whether factors include the parts of a Jacobian that its matrix does not contain.
#[derive(Clone, Copy, PartialEq)]
enum Completes {
    /// Iterations take care of them.
    NotYet,
    /// There were too many iterations.
    Yes,
    /// The factors would be too large.
    Never,
}

/// Springs that hold every unknown where it was.
struct Hold {
    /// Compared to the diagonal of the Jacobian.
    strength: f64,
    diagonal: Vec<f64>,
    values: Vec<f64>,
}

/// Solves linear systems with an earlier Jacobian.
enum Solver {
    Direct(Exact),
    /// Speeds up iterations with the matrix of the [`System`].
    Iterative(Box<dyn Preconditioner>),
}

impl Solver {
    fn preconditioner(&self) -> &dyn Preconditioner {
        match self {
            Solver::Direct(factors) => factors,
            Solver::Iterative(preconditioner) => &**preconditioner,
        }
    }
}

/// Factors of a matrix, perhaps after unknowns inside of cells were eliminated.
struct Exact {
    factors: SparseLu,
    condensed: Option<Condensed>,
}

/// Stands for a solver that does not exist.
struct Unchanged;

impl Preconditioner for Unchanged {
    fn apply(&self, _: &mut [f64]) {}
}

impl Preconditioner for Exact {
    fn apply(&self, x: &mut [f64]) {
        match &self.condensed {
            Some(condensed) => condensed.solve(x, |rest| self.factors.apply(rest)),
            None => self.factors.apply(x),
        }
    }
}

/// A factorized Jacobian with everything that belongs to it.
struct Factors {
    solver: Solver,
    scale: Vec<f64>,
    /// Unknowns that are prescribed or have no equation.
    fixed: Vec<bool>,
    /// Size of the terms that cancel in each equation.
    cancelling: Vec<[f64; 2]>,
    /// Factors of the rates, which depend on the time step.
    rates: Vec<f64>,
    /// Accuracy of further solutions that are found by iteration.
    tolerance: f64,
}

impl Factors {
    fn is_similar(&self, rates: &RateFormula) -> bool {
        let pairs = self.rates.iter().zip(&rates.factors);
        pairs
            .into_iter()
            .all(|(old, new)| (new - old).abs() <= SIMILAR_RATES * old.abs())
    }

    /// The scaled step for a residual, or `None` if iterations do not find it.
    fn step(&self, system: &System, residual: &Residual) -> Option<Vec<f64>> {
        let mut step: Vec<f64> = (0..self.scale.len())
            .map(|i| {
                if self.fixed[i] {
                    0.0
                } else {
                    -residual.values[i] * self.scale[i]
                }
            })
            .collect();
        timed(Phase::Solution, || match &self.solver {
            Solver::Direct(factors) if system.remote.is_empty() => {
                factors.apply(&mut step);
                Some(step)
            }
            solver => {
                let jacobian = Jacobian {
                    matrix: &system.matrix,
                    remote: &system.remote,
                    fixed: &self.fixed,
                    scale: &self.scale,
                };
                let rhs = step;
                let mut step = vec![0.0; rhs.len()];
                let options = GmresOptions {
                    tolerance: self.tolerance,
                    max_iterations: 200,
                    ..GmresOptions::default()
                };
                let outcome = gmres(
                    &jacobian,
                    solver.preconditioner(),
                    &rhs,
                    &mut step,
                    &options,
                );
                outcome.converged.then_some(step)
            }
        })
    }
}

/// The complete linear system for a scaled step.
struct Jacobian<'a> {
    matrix: &'a CsrMatrix,
    remote: &'a [Box<dyn Remote>],
    fixed: &'a [bool],
    scale: &'a [f64],
}

impl Operator for Jacobian<'_> {
    fn size(&self) -> usize {
        self.matrix.size()
    }

    fn multiply(&self, x: &[f64], result: &mut [f64]) {
        self.matrix.multiply(x, result);
        if self.remote.is_empty() {
            return;
        }
        let is_free = |i: usize| f64::from(u8::from(!self.fixed[i]));
        let step = x.iter().enumerate();
        let step: Vec<f64> = step.map(|(i, x)| x * self.scale[i] * is_free(i)).collect();
        let mut rest = vec![0.0; x.len()];
        for part in self.remote {
            part.add_product(&step, &mut rest);
        }
        for (i, result) in result.iter_mut().enumerate() {
            *result += rest[i] * self.scale[i] * is_free(i);
        }
    }
}

impl Jacobian<'_> {
    /// The matrix with all other parts.
    fn complete(&self) -> CsrMatrix {
        let mut rows = vec![Vec::new(); self.matrix.size()];
        for part in self.remote {
            part.add_entries(&mut rows);
        }
        for (row, entries) in rows.iter_mut().enumerate() {
            if self.fixed[row] {
                entries.clear();
            }
            entries.retain(|(column, _)| !self.fixed[*column as usize]);
            for (column, value) in entries {
                *value *= self.scale[row] * self.scale[*column as usize];
            }
        }
        self.matrix.with_entries(rows)
    }
}

/// What is known already where steps with old factors begin.
#[derive(Default)]
struct Known {
    /// Size of the step before with the same factors.
    last: Option<f64>,
    /// The next step.
    step: Option<Vec<f64>>,
    residual: Option<Residual>,
    /// The step before, if all of it was taken.
    taken: Option<Vec<f64>>,
    /// Largest relative change of a density in it.
    growth: Option<f64>,
}

/// Improves steps with old factors by what the last ones have changed.
///
/// This is Anderson's acceleration of fixed point iterations: the combination of earlier states is
/// found that would have the smallest next step if the equations were linear.
#[derive(Default)]
pub struct Mixing {
    /// Changes of the state and of the step that followed. The latter are orthonormal.
    pairs: Vec<(Vec<f64>, Vec<f64>)>,
    /// The last step, and the change of the state that was made instead.
    last: Option<(Vec<f64>, Vec<f64>)>,
}

impl Mixing {
    /// Replaces a step by a better one.
    pub fn improve(&mut self, step: &mut [f64]) {
        /// Changes that depend on earlier ones up to this fraction say nothing new.
        const LEAST_NEW: f64 = 1e-6;
        let original = step.to_vec();
        if let Some((last, mut moved)) = self.last.take() {
            let mut change: Vec<f64> = step.iter().zip(&last).map(|(a, b)| a - b).collect();
            let whole = norm(&change);
            // The second pass removes the rounding errors of the first.
            for _ in 0..2 {
                for (other_moved, other) in &self.pairs {
                    let part = dot(&change, other);
                    add_scaled(&mut change, -part, other);
                    add_scaled(&mut moved, -part, other_moved);
                }
            }
            let size = norm(&change);
            if size > LEAST_NEW * whole {
                for values in [&mut change, &mut moved] {
                    values.iter_mut().for_each(|value| *value /= size);
                }
                self.pairs.push((moved, change));
            }
        }
        for (moved, change) in &self.pairs {
            let part = dot(&original, change);
            add_scaled(step, -part, change);
            add_scaled(step, -part, moved);
        }
        self.last = Some((original, step.to_vec()));
    }
}

/// Improves steps with a new Jacobian each time, which leaves out how some coefficients
/// change. These steps are those of a fixed point iteration as well.
#[derive(Default)]
pub(crate) struct Delays {
    mixing: Mixing,
    /// The first scale, in which all steps are compared.
    scale: Vec<f64>,
    /// The state at the last step.
    state: Vec<f64>,
}

impl Delays {
    /// Replaces a step from a state by a better one. It has its own scale.
    pub fn improve(&mut self, step: &mut [f64], scale: &[f64], state: &[f64]) {
        /// Slow changes need a long memory.
        const MOST_PAIRS: usize = 40;
        /// Values that are kept, which take about 300 MB.
        const MOST_VALUES: usize = 40_000_000;
        let most_pairs = MOST_PAIRS.min(MOST_VALUES / (2 * step.len().max(1))).max(1);
        if self.scale.is_empty() {
            self.scale = scale.to_vec();
        }
        let ratios = scale
            .iter()
            .zip(&self.scale)
            .map(|(own, first)| own / first);
        let mut common: Vec<f64> = step
            .iter()
            .zip(ratios.clone())
            .map(|(x, r)| x * r)
            .collect();
        if let Some((_, moved)) = &mut self.mixing.last {
            let changes = state.iter().zip(&self.state).map(|(new, old)| new - old);
            *moved = changes
                .zip(&self.scale)
                .map(|(x, first)| x / first)
                .collect();
        }
        if self.mixing.pairs.len() >= most_pairs {
            self.mixing.pairs.clear();
        }
        self.mixing.improve(&mut common);
        self.state = state.to_vec();
        for ((step, common), ratio) in step.iter_mut().zip(common).zip(ratios) {
            *step = common / ratio;
        }
    }
}

/// Looks for the best fraction of a step.
///
/// Equations that change abruptly, such as those of friction, may only hold in a small
/// range. It lies between a part of the step after which the next one goes on and another one
/// after which it turns back.
struct Search {
    /// Both ends of the range, with the part of the force along the step that is left there.
    range: [(f64, f64); 2],
    /// The end that has moved last.
    moved: Option<usize>,
}

impl Default for Search {
    fn default() -> Self {
        Search {
            range: [(0.0, 1.0), (f64::INFINITY, 0.0)],
            moved: None,
        }
    }
}

impl Search {
    /// Whether the range has an end after which the next step turns back.
    fn has_turned(&self) -> bool {
        self.range[1].0.is_finite()
    }

    fn is_narrow(&self) -> bool {
        const NARROW: f64 = 0.02;
        self.has_turned() && self.range[1].0 - self.range[0].0 <= NARROW * self.range[1].0
    }

    /// The fraction to try after another one with a part of the force that is left.
    fn next(&mut self, tried: f64, rest: f64) -> f64 {
        if !rest.is_finite() {
            return tried / 2.0;
        }
        let side = usize::from(rest <= 0.0);
        self.range[side] = (tried, rest);
        // An end that stays loses weight, so that it moves as well at some time
        // (the Illinois variant of the regula falsi).
        if self.moved.replace(side) == Some(side) {
            self.range[1 - side].1 /= 2.0;
        }
        let [(low, positive), (high, negative)] = self.range;
        if !self.has_turned() {
            return tried / 2.0;
        }
        /// Smallest part of the range that is left out.
        const MARGIN: f64 = 0.1;
        let part = positive / (positive - negative);
        low + (high - low) * part.clamp(MARGIN, 1.0 - MARGIN)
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
    /// Error of each field that does not matter in this step, as a root mean square. Empty
    /// if only the residual tells when a solution is good enough.
    pub accepted: Vec<f64>,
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
        problem.prepare_exteriors()?;
        let kernels = problem.compile_kernels(true)?;
        let mut symbols = kernels.iter().flat_map(|kernel| kernel.program.symbols());
        let has_delay = symbols.any(|&symbol| symbol == Symbol::Approach);
        let meetings = problem.overlapping_cells(&kernels);
        Ok(System {
            has_delay,
            leaves_out: kernels.iter().any(Kernel::leaves_out),
            guide: None,
            residual_kernels: problem.compile_kernels(false)?,
            matrix: Arc::new(problem.create_matrix(&kernels, &meetings)),
            rounding: vec![0.0; problem.dof_count()],
            meetings,
            kernels,
            remote: Vec::new(),
            completes: Completes::NotYet,
            complete_analysis: None,
            factors: None,
            trust: Trust::default(),
            has_room: false,
            needs_direct: false,
            lacks_room: false,
            has_slow_corners: false,
            hold: None,
            locals: problem.locals()?,
        })
    }
}

impl System {
    /// Calculates the rates of a state and solves the equations that only matter in a cell.
    fn settle(&self, problem: &Problem, state: &mut State, rates: &RateFormula) {
        problem.update_outer_slopes(&mut state.values);
        rates.update(problem, state);
        // The resistance is not part of these equations.
        if let Some(locals) = self.locals.as_ref().filter(|_| self.hold.is_none()) {
            locals.settle(state, rates);
        }
    }

    /// Gives the matrix the couplings of all cells that meet in a state.
    pub fn fit(&mut self, problem: &Problem, state: &State) {
        let regions = self.kernels.iter().map(|kernel| kernel.region);
        let regions: Vec<Region> = regions.filter(|r| r.meeting().is_some()).collect();
        // Cells at the same place stay together.
        let is_meeting = |region: &Region| matches!(region, Region::Meeting(..));
        if regions.iter().any(is_meeting)
            && problem.find_meetings(&regions, state, &mut self.meetings)
        {
            self.matrix = Arc::new(problem.create_matrix(&self.kernels, &self.meetings));
            self.guide = None;
            self.factors = None;
        }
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
            accepted: Vec::new(),
        };
        self.newton(&mut system, state, &rates, options)
    }

    /// Finds out how to factorize a matrix, or remembers it.
    fn analyze(&self, matrix: &CsrMatrix) -> Analysis {
        timed(Phase::Analysis, || {
            let mut last = self.analysis.lock().unwrap_or_else(PoisonError::into_inner);
            let analysis = Analysis::new(matrix, last.as_ref());
            last.insert(analysis).clone()
        })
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
        if let Some(hold) = &system.hold {
            for (dof, value) in state.values.iter().enumerate() {
                let force = hold.strength * hold.diagonal[dof] * (value - hold.values[dof]);
                residual.values[dof] += force;
                residual.magnitudes[dof] += force.abs();
            }
        }
        for (dof, &fixed) in fixed.iter().enumerate() {
            if fixed {
                residual.values[dof] = 0.0;
                residual.magnitudes[dof] = 0.0;
            }
        }
        residual
    }

    /// Finds a solution that is too far for [`Problem::newton`] in stages.
    ///
    /// All unknowns are held back at first, and less from one stage to the next. Bodies
    /// without a support do not get lost before they touch something then. The solution
    /// satisfies the equations without this resistance.
    pub(crate) fn newton_in_stages(
        &self,
        system: &mut System,
        state: &mut State,
        rates: &RateFormula,
        options: &SolveOptions,
    ) -> Result<SolveReport, Error> {
        /// Iterations for all stages together.
        const MOST_ITERATIONS: usize = 400;
        /// Strengths between which solutions are looked for.
        const STRENGTHS: [f64; 2] = [1e-12, 1e4];
        /// Strength below which the solution without resistance should be close.
        const SMALL: f64 = 1e-6;
        /// Factors by which the strength decreases after a stage.
        const EASING: [f64; 2] = [1.3, 10.0];
        system.fit(self, state);
        rates.update(self, state);
        let matrix = Arc::make_mut(&mut system.matrix);
        matrix.set_zero();
        self.assemble(&system.kernels, state, &rates.factors, Some(matrix));
        let diagonal: Vec<f64> = (0..matrix.size())
            .map(|row| matrix.get(row, row).abs())
            .collect();
        let coarse = SolveOptions {
            tolerance: options.tolerance.max(1e-6),
            max_iterations: options.max_iterations.min(12),
            patience: Some(3),
            roughness: 0.1,
            ..*options
        };
        let mut strength = 1.0;
        // Near the limit of what a stage can bridge, smaller steps waste fewer attempts.
        let mut easing = EASING[1];
        let mut passed = None;
        let mut iterations = 0;
        let mut spent = 0;
        let mut last_error = Error::Singular;
        while spent < MOST_ITERATIONS {
            system.factors = None;
            system.hold = Some(Hold {
                strength,
                diagonal: diagonal.clone(),
                values: state.values.clone(),
            });
            let mut next = state.clone();
            let outcome = self.newton(system, &mut next, rates, &coarse);
            system.hold = None;
            system.factors = None;
            match outcome {
                Ok(outcome) => {
                    iterations += outcome.newton_iterations;
                    spent += outcome.newton_iterations.max(1);
                    *state = next;
                    passed = Some(strength);
                    if outcome.newton_iterations <= 4 {
                        strength /= easing;
                        easing = (1.2 * easing).min(EASING[1]);
                    } else {
                        strength /= easing.min(3.0);
                    }
                }
                Err(error) if error.is_failed_search() => {
                    spent += error.iterations().max(1);
                    last_error = error;
                    easing = easing.sqrt().max(EASING[0]);
                    // What was enough for the last stage may not be enough for the next one.
                    strength = match passed.take() {
                        Some(passed) => passed / easing,
                        None => 5.0 * strength,
                    };
                }
                Err(error) => return Err(error),
            }
            if strength < SMALL {
                let mut next = state.clone();
                match self.newton(system, &mut next, rates, options) {
                    Ok(mut report) => {
                        *state = next;
                        report.newton_iterations += iterations;
                        return Ok(report);
                    }
                    Err(error) if error.is_failed_search() => {
                        spent += error.iterations().max(1);
                        last_error = error;
                    }
                    Err(error) => return Err(error),
                }
            }
            if strength < STRENGTHS[0] || strength > STRENGTHS[1] {
                break;
            }
        }
        Err(last_error)
    }

    /// Solves the equations, with distant sources that fit to the resulting shape.
    pub(crate) fn newton(
        &self,
        system: &mut System,
        state: &mut State,
        rates: &RateFormula,
        options: &SolveOptions,
    ) -> Result<SolveReport, Error> {
        if !self.has_moving_sources() {
            return self.newton_for_sources(system, state, rates, options);
        }
        const MOST_ROUNDS: usize = 30;
        // Movements that do not matter, compared to the size of facets.
        let is_in_time = rates.factors.iter().any(|&factor| factor != 0.0);
        let tolerance = if is_in_time { 1e-3 } else { 1e-5 };
        self.update_distant_sources(state, tolerance)?;
        let mut moved = None;
        let (mut newton_iterations, mut linear_iterations) = (0, 0);
        for _ in 0..MOST_ROUNDS {
            let report = self.newton_for_sources(system, state, rates, options)?;
            newton_iterations += report.newton_iterations;
            linear_iterations += report.linear_iterations;
            moved = self.update_distant_sources(state, tolerance)?;
            if moved.is_none() {
                return Ok(SolveReport {
                    newton_iterations,
                    linear_iterations,
                    ..report
                });
            }
        }
        Err(Error::NotConverged {
            iterations: newton_iterations,
            field: String::new(),
            residual: moved.unwrap_or(0.0),
        })
    }

    fn newton_for_sources(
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
        if system.factors.as_ref().is_some_and(|f| f.is_similar(rates)) && system.trust.is_due() {
            let start = state.clone();
            state.values.clone_from(&target.values);
            let outcome = self.reuse_factors(system, state, rates, options, Known::default())?;
            let has_converged = matches!(outcome, Reuse::Converged(_));
            system.trust.record(has_converged);
            match outcome {
                Reuse::Converged(report) => return Ok(report),
                Reuse::Slow => {}
                Reuse::Failed => *state = start,
            }
        }
        system.factors = None;
        // Large problems are solved in another way, which depends on the unknowns that remain.
        let rest = system.locals.as_ref().map(|locals| locals.rest.clone());
        let core = rest.as_deref().unwrap_or(self);
        let mut target = target.values;
        let gap_to_target = |state: &State, target: &[f64], fixed: &[bool]| -> Vec<f64> {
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
        let mut gap = gap_to_target(state, &target, &fixed);
        system.settle(self, state, rates);
        let mut linear_iterations = 0;
        // Size of the terms `J x` before they cancel, from the previous iteration.
        // Contributions can cancel almost completely, for example in stress-free
        // thermal expansion, which leaves only rounding errors to compare with.
        // The second number counts only the sizes that equations add to values.
        let mut cancelling = vec![[0.0; 2]; self.dof_count()];
        // Largest contributions to each field in any iteration so far.
        let mut peaks = vec![0.0; self.fields.len()];
        let mut residual = self.residual(system, state, &rates.factors, &fixed);
        // Relative size of the last step if its linear system was solved accurately.
        let mut last_step = f64::INFINITY;
        let mut last_growth = self.unknown_growth();
        // Changes in time are mostly local, so few iterations are needed for them.
        let changes_locally = (core.is_discontinuous() || core.has_carried_part())
            && rates.factors.iter().any(|&factor| factor != 0.0)
            && core.unknown_count() > LOCAL_LIMIT;
        let is_automatic = options.linear_solver == LinearSolver::Automatic;
        let mut is_direct = match options.linear_solver {
            LinearSolver::Direct => true,
            LinearSolver::Iterative => false,
            LinearSolver::Automatic if system.lacks_room => false,
            LinearSolver::Automatic if changes_locally => system.needs_direct,
            LinearSolver::Automatic if core.has_swept() && self.mesh.dimension() > 1 => {
                core.unknown_count() < SWEPT_DIRECT_LIMIT
            }
            LinearSolver::Automatic => {
                // Without rates, changes spread over all cells, which takes many
                // iterations for discontinuous fields.
                let direct_limit = if core.is_discontinuous() {
                    DIRECT_BLOCKS / core.unknown_count().div_ceil(self.mesh.cell_count().max(1))
                } else if core.is_linear() {
                    LINEAR_DIRECT_LIMIT
                } else {
                    DIRECT_LIMIT
                };
                self.mesh.dimension() < 3 || core.unknown_count() < direct_limit
            }
        };
        // Whether iterations have not found a step.
        let mut has_iterated = false;
        // The multigrid for linear elements also copes with a pressure.
        let has_grids = core.is_linear();
        let mut is_open = is_automatic
            && !is_direct
            && !changes_locally
            && !core.is_discontinuous()
            && !core.has_swept()
            && !has_grids;
        let reference = self.reference_values();
        // Number of short steps in a row.
        let mut shortened = 0;
        let mut first_step = None;
        // Size of the shortest step so far relative to the solution, and the iterations since.
        let mut closest = f64::INFINITY;
        let mut without_progress = 0;
        let mut delays = Delays::default();
        for iteration in 0.. {
            if options
                .signal
                .is_some_and(|signal| signal.load(Ordering::Relaxed))
            {
                return Err(Error::Stopped);
            }
            let (field, size) = self.worst_field(&residual, &cancelling, &mut peaks);
            let is_constrained = gap.iter().all(|&gap| gap == 0.0);
            let is_small = size <= options.tolerance || last_step <= NEGLIGIBLE_STEP;
            if is_constrained && is_small && last_growth <= SMALL_GROWTH {
                return Ok(SolveReport {
                    newton_iterations: iteration,
                    linear_iterations,
                    residual: size.min(last_step),
                    fluctuation: None,
                });
            }
            let is_far = options.patience.is_some_and(|patience| {
                shortened >= patience || without_progress > 2 * patience + 1
            });
            let is_long = linear_iterations > options.most_linear_iterations;
            if iteration >= options.max_iterations || !size.is_finite() || is_far || is_long {
                return Err(Error::NotConverged {
                    iterations: iteration,
                    field,
                    residual: size,
                });
            }

            system.fit(self, state);
            // Usually no copy is needed, as nothing else refers to the matrix any more.
            let matrix = Arc::make_mut(&mut system.matrix);
            matrix.set_zero();
            let mut inactive = Vec::new();
            let assembled = timed(Phase::Assembly, || {
                self.assemble(&system.kernels, state, &rates.factors, Some(matrix))
            });
            system.remote = assembled.remote;
            let is_defined =
                matrix.map_rows(|_, _, values| values.iter().all(|value| value.is_finite()));
            self.check_defined(iteration, |row| is_defined[row])?;
            if let Some(hold) = &system.hold {
                for (row, diagonal) in hold.diagonal.iter().enumerate() {
                    if *diagonal > 0.0 {
                        matrix.add(row, row, hold.strength * diagonal);
                    }
                }
            }
            // The sizes of the terms for each row, or nothing without an equation.
            let sizes = matrix.map_rows(|_, columns, values| {
                let mut size = [0.0; 2];
                for (&column, value) in columns.iter().zip(values) {
                    let column = column as usize;
                    let own = state.values[column].abs().max(reference[column]);
                    size[0] += value.abs() * (own + gap[column].abs());
                    size[1] += value.abs() * reference[column];
                }
                values.iter().any(|&value| value != 0.0).then_some(size)
            });
            let diagonal = matrix.diagonal();
            for (row, size) in sizes.into_iter().enumerate() {
                if size.is_none() {
                    // No equation refers to this unknown, for instance because
                    // its field exists only in another domain.
                    fixed[row] = true;
                    inactive.push(row);
                }
                cancelling[row] = size.unwrap_or_default();
                let diagonal = diagonal[row].abs();
                system.rounding[row] = if diagonal > 0.0 {
                    ROUNDING * cancelling[row][1] / diagonal
                } else {
                    0.0
                };
            }
            for row in inactive {
                gap[row] = 0.0;
            }
            let mut lifting = vec![0.0; gap.len()];
            matrix.multiply(&gap, &mut lifting);
            for part in &system.remote {
                part.add_product(&gap, &mut lifting);
            }
            eliminate(matrix, &fixed);
            let is_stationary = rates.factors.iter().all(|&factor| factor == 0.0);
            let is_guided = system.has_delay && is_stationary && !state.is_approaching;
            let mut guide = (is_guided && !is_direct && !is_open)
                .then(|| system.guide.take().unwrap_or_else(|| system.matrix.clone()));
            let matrix = Arc::make_mut(&mut system.matrix);
            if let Some(guide) = &mut guide {
                let guide = Arc::make_mut(guide);
                self.assemble_guide(&system.kernels, state, guide);
                eliminate(guide, &fixed);
            }
            // Fields may differ by many orders of magnitude. Scaling the diagonal
            // to one makes their residuals comparable.
            let scale = self.scaling(guide.as_deref().unwrap_or(matrix));
            matrix.scale_symmetrically(&scale);
            if let Some(guide) = &mut guide {
                Arc::make_mut(guide).scale_symmetrically(&scale);
            }
            system.guide = guide;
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
            let whole = &system.matrix;
            let mut condensed = None;
            let mut core_matrix = whole.clone();
            let mut core_fixed = Cow::Borrowed(&fixed);
            let mut core_scale = Cow::Borrowed(&scale);
            if let Some(locals) = &system.locals {
                let Some((matrix, rest)) = locals.condense(system.guide.as_ref().unwrap_or(whole))
                else {
                    // They stay part of the system from now on.
                    system.locals = None;
                    return self.newton_for_sources(system, state, rates, options);
                };
                let kept = rest.kept().iter().map(|&unknown| unknown as usize);
                core_fixed = Cow::Owned(kept.clone().map(|i| fixed[i]).collect());
                core_scale = Cow::Owned(kept.map(|i| scale[i]).collect());
                core_matrix = Arc::new(matrix);
                condensed = Some(rest);
            }
            let matrix = &core_matrix;
            let has_corners = !system.has_slow_corners && core.has_corner_space(matrix);
            let is_large = core.has_edges() && has_corners && core.unknown_count() > DIRECT_EDGES;
            if std::mem::take(&mut is_open)
                && !is_large
                && (0..matrix.size()).any(|row| matrix.get(row, row) <= 0.0)
            {
                let analysis = core.analyze(matrix).with_corrections();
                let largest = if has_corners {
                    DIRECT_NESTED_VALUES
                } else {
                    DIRECT_VALUES
                };
                is_direct = analysis.value_count() <= largest && analysis.has_room();
            }
            // Without a special solver, fields on edges need far too many iterations.
            let mut edges = None;
            if !is_direct && core.has_edges() {
                if has_corners {
                    edges = timed(Phase::Factorization, || {
                        core.edge_solver(matrix, &core_fixed, &core_scale)
                    });
                }
                is_direct = is_automatic && edges.is_none();
            }
            let uses_corners = has_corners && !is_direct && (edges.is_some() || !core.has_edges());
            // There, factors of the whole matrix would need too much memory.
            let is_unlimited = is_large && uses_corners;
            let old = state.values.clone();
            // Size of the solution in the same scaling as the step.
            // Fields that are known already say nothing about it.
            let position = self.solved_fields().flat_map(|field| self.dof_range(field));
            let position = position.map(|i| (old[i] / scale[i]).powi(2));
            let position = position.sum::<f64>().sqrt();
            let mut damping = 1.0;
            let jacobian = Jacobian {
                matrix: whole,
                remote: &system.remote,
                fixed: &fixed,
                scale: &scale,
            };
            let has_remote = !system.remote.is_empty();
            let mut complete = None;
            let entries: usize = system.remote.iter().map(|part| part.dense_count()).sum();
            if entries > DENSE_VALUES {
                system.completes = Completes::Never;
            }
            if is_direct && has_remote && system.completes == Completes::Yes {
                let matrix = jacobian.complete();
                let analysis = timed(Phase::Analysis, || {
                    Analysis::new(&matrix, system.complete_analysis.as_ref()).with_corrections()
                });
                if analysis.value_count() <= DIRECT_VALUES && analysis.has_room() {
                    complete = Some(timed(Phase::Factorization, || {
                        SparseLu::with_analysis(&matrix, &analysis)
                    }));
                    system.complete_analysis = Some(analysis);
                } else {
                    system.completes = Completes::Never;
                }
            }
            let may_complete = is_direct && has_remote && system.completes == Completes::NotYet;
            let solver = if let Some(factors) = complete {
                condensed = None;
                Solver::Direct(Exact { factors, condensed })
            } else if is_direct {
                let analysis = core.analyze(matrix).with_corrections();
                // Later on, earlier factors make room for new ones.
                if !std::mem::replace(&mut system.has_room, true) && !analysis.has_room() {
                    system.has_room = false;
                    if is_automatic && !has_iterated && !core.has_edges() {
                        // Many iterations are better than no solution.
                        system.lacks_room = true;
                        is_direct = false;
                        continue;
                    }
                    let needed = analysis.memory();
                    return Err(Error::Memory { needed });
                }
                Solver::Direct(Exact {
                    factors: timed(Phase::Factorization, || {
                        SparseLu::with_analysis(matrix, &analysis)
                    }),
                    condensed,
                })
            } else {
                let solver = timed(Phase::Factorization, || {
                    // The guide itself has lost its inner unknowns above.
                    let guide = system.guide.as_ref().filter(|_| condensed.is_none());
                    let matrix = guide.unwrap_or(matrix);
                    edges.unwrap_or_else(|| {
                        core.divided_solver(matrix, &core_fixed, &core_scale, uses_corners)
                    })
                });
                Solver::Iterative(match condensed {
                    Some(condensed) => condensed.with(solver),
                    None => solver,
                })
            };
            let preconditioner = solver.preconditioner();
            // Iterations also correct for rounding errors of the direct solver.
            let is_exact = is_direct && system.remote.is_empty();
            // The step of the preconditioner alone, which is the start of the iterations if
            // it should be right already.
            let mut start = rhs.clone();
            timed(Phase::Solution, || preconditioner.apply(&mut start));
            let current = norm(&start);
            if is_exact && current.is_finite() {
                step = start;
            }
            let linear = if is_exact {
                GmresOptions {
                    max_iterations: 60,
                    restart: 30,
                    ..options.linear
                }
            } else if options.reuse {
                // Further steps with the same Jacobian take care of the rest.
                GmresOptions {
                    tolerance: options.linear.tolerance.max(ITERATIVE_TOLERANCE),
                    max_iterations: if uses_corners && !is_unlimited {
                        MOST_CORNER_STEPS
                    } else if changes_locally && is_automatic && !system.lacks_room {
                        LOCAL_ITERATIONS
                    } else {
                        options.linear.max_iterations
                    },
                    ..options.linear
                }
            } else if uses_corners && !is_unlimited {
                GmresOptions {
                    max_iterations: MOST_CORNER_STEPS,
                    ..options.linear
                }
            } else {
                options.linear
            };
            // A step with this accuracy is good enough to go on.
            let largest = (3.0 * options.linear.tolerance).max(1e-2);
            let mut solve = |max_iterations: usize| {
                let linear = GmresOptions {
                    max_iterations,
                    ..linear
                };
                timed(Phase::Solution, || {
                    gmres(&jacobian, preconditioner, &rhs, &mut step, &linear)
                })
            };
            let enough = match options.reuse {
                _ if may_complete => MOST_FOR_REMOTE.min(linear.max_iterations),
                true => ENOUGH_ITERATIONS.min(linear.max_iterations),
                false => linear.max_iterations,
            };
            let mut outcome = solve(enough);
            if may_complete && !outcome.converged {
                // Repeats this iteration with other factors.
                linear_iterations += outcome.iterations;
                system.completes = Completes::Yes;
                continue;
            }
            if !outcome.converged && outcome.relative_residual > largest {
                let first = outcome.iterations;
                if first < linear.max_iterations {
                    outcome = solve(linear.max_iterations - first);
                    outcome.iterations += first;
                }
            }
            linear_iterations += outcome.iterations;
            if let Solver::Direct(exact) = &solver
                && !outcome.is_within(NEEDED_ACCURACY)
                && exact.factors.need_precision()
            {
                // Repeats this iteration with more accurate factors.
                continue;
            }
            if uses_corners && !is_unlimited && !outcome.converged {
                // Repeats this iteration with another solver.
                system.has_slow_corners = true;
                is_open = is_automatic;
                continue;
            }
            let is_slow = changes_locally
                && is_automatic
                && !system.lacks_room
                && !is_direct
                && !outcome.converged;
            system.needs_direct |= is_slow;
            if is_slow || outcome.relative_residual.is_nan() || outcome.relative_residual > largest
            {
                let is_large = self.mesh.dimension() == 3 && core.unknown_count() > DIRECT_LIMIT;
                let gives_up = is_unlimited || options.patience.is_some() && is_large;
                if is_direct || gives_up || options.linear_solver == LinearSolver::Iterative {
                    return Err(Error::Singular);
                }
                // Repeats this iteration.
                has_iterated = !is_slow;
                is_direct = true;
                continue;
            }
            // Of a step that is mostly rounding errors, only the size matters.
            let is_reliable = outcome.relative_residual <= 1e-4;
            // Where nothing is left out, steps already are as good as they can be.
            if is_guided && is_constrained && system.leaves_out {
                delays.improve(&mut step, &scale, &old);
            }
            let is_limited = self.limit_changes(&mut step, &scale);
            last_growth = self.largest_growth(&step, &scale);
            if self.loses_bodies(state, &step, &scale) {
                return Err(Error::Unsupported);
            }
            last_step = relative_step(&step, position, is_reliable && !is_limited);
            // The forces of a symmetric Jacobian belong to an energy. Its slope along the step
            // tells where it is lowest, which also leads to solutions that are far away.
            // This is only looked at if the whole step is not good enough.
            let slope = dot(&rhs, &step);
            let mut has_energy = None;
            let mut search = Search::default();
            let mut best: Option<(f64, f64)> = None;
            let mut is_far_off = false;
            let mut trials = 0;
            let most_trials = if system.leaves_out {
                MOST_TRIALS_OF_INCOMPLETE
            } else {
                MOST_TRIALS
            };
            let next_step = loop {
                advance(state, &old, &step, &scale, damping);
                system.settle(self, state, rates);
                residual = self.residual(system, state, &rates.factors, &fixed);
                let mut next_step = right_hand_side(&residual, 1.0 - damping);
                let is_last = trials >= most_trials;
                trials += 1;
                if has_energy == Some(true) && !is_last {
                    let rest = dot(&next_step, &step) / slope;
                    if rest < -LARGEST_REVERSAL {
                        damping = search.next(damping, rest);
                        continue;
                    }
                    if (-LARGEST_REVERSAL..=1.0).contains(&rest) {
                        timed(Phase::Solution, || preconditioner.apply(&mut next_step));
                        break next_step;
                    }
                }
                // The next step with the same Jacobian shows whether this one
                // comes closer to the solution, independent of any scaling (the natural
                // monotonicity test).
                timed(Phase::Solution, || preconditioner.apply(&mut next_step));
                let next = norm(&next_step);
                let rest = dot(&next_step, &step) / dot(&step, &step);
                let is_negligible = current <= 1e-8 * position;
                // A limited step may come closer by less.
                let progress = if is_limited { 0.0 } else { damping / 4.0 };
                let is_closer = is_negligible || next <= (1.0 - progress) * current;
                if is_last || is_closer && (!search.has_turned() || next <= current / 2.0) {
                    break next_step;
                }
                if has_energy.is_none() {
                    let is_symmetric = || matrix.is_symmetric(0..matrix.size(), ROUNDED_ASYMMETRY);
                    let is_likely = is_constrained && slope > 0.0 && system.remote.is_empty();
                    if *has_energy.insert(is_likely && is_symmetric()) {
                        // The same step is judged again.
                        continue;
                    }
                }
                if is_closer && best.is_none_or(|(smallest, _)| next < smallest) {
                    best = Some((next, damping));
                }
                if rest > 0.0 {
                    is_far_off = next > FAR_OFF * current;
                }
                damping = search.next(damping, rest);
                let is_lost = !search.has_turned() && damping < SMALLEST_DAMPING;
                if is_lost || trials == most_trials || search.is_narrow() {
                    trials = most_trials;
                    // The end of the range is better than the closest point if equations change
                    // in many places, where others would keep the steps short.
                    damping = if search.range[0].0 > 0.0 && !is_lost && !is_far_off {
                        search.range[0].0
                    } else {
                        best.map_or(SMALLEST_DAMPING, |(_, damping)| damping)
                    };
                }
            };
            let remaining = norm(&next_step);
            // Slopes outside have no equation either, but follow from the solution.
            for range in self.outer_slope_unknowns() {
                target[range.clone()].copy_from_slice(&state.values[range]);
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
            shortened = if damping < LARGE_DAMPING {
                shortened + 1
            } else {
                0
            };
            if options.patience.is_some() && damping < LARGE_DAMPING && remaining > LOST * current {
                return Err(Error::NotConverged {
                    iterations: iteration + 1,
                    field,
                    residual: size,
                });
            }
            gap = gap_to_target(state, &target, &fixed);
            let first = *first_step.get_or_insert(current);
            let is_constrained = gap.iter().all(|&gap| gap == 0.0);
            if is_constrained && damping == 1.0 && remaining < options.roughness * first {
                return Ok(SolveReport {
                    newton_iterations: iteration + 1,
                    linear_iterations,
                    residual: size,
                    fluctuation: None,
                });
            }
            // Where equations switch between cases, steps may stay tiny without an end.
            let relative = remaining / position;
            if relative < 0.5 * closest {
                closest = relative;
                without_progress = 0;
            } else {
                without_progress += 1;
            }
            let is_stuck = without_progress >= MOST_WITHOUT_PROGRESS && relative < TINY_STEP;
            if is_constrained && is_stuck && last_growth <= SMALL_GROWTH {
                return Ok(SolveReport {
                    newton_iterations: iteration + 1,
                    linear_iterations,
                    residual: relative,
                    fluctuation: None,
                });
            }
            if options.reuse && gap.iter().all(|&gap| gap == 0.0) {
                let last = match solver {
                    Solver::Direct(_) if is_exact => current,
                    _ => norm(&step),
                };
                system.factors = Some(Factors {
                    solver,
                    scale,
                    fixed: fixed.clone(),
                    cancelling: cancelling.clone(),
                    rates: rates.factors.clone(),
                    tolerance: options.linear.tolerance.max(REUSED_TOLERANCE),
                });
                // Only a whole step leaves nothing of the gap in the equations.
                let known = Known {
                    last: Some(last),
                    step: (is_exact && damping == 1.0).then_some(next_step),
                    residual: (damping == 1.0).then(|| residual.numbers()),
                    taken: (damping == 1.0 && !is_limited).then_some(step),
                    growth: Some(last_growth),
                };
                match self.reuse_factors(system, state, rates, options, known)? {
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

    /// Assembles the Jacobian of a long step in [`Problem::solve_gradually`].
    ///
    /// Newton's method can describe that a flow speeds itself up where it changes within
    /// a cell. No grid removes errors from such a system. Without these parts, they do,
    /// and few iterations take care of the rest.
    fn assemble_guide(&self, kernels: &[Kernel], state: &State, matrix: &mut CsrMatrix) {
        const LENGTH: f64 = 1e6;
        let mut state = state.clone();
        state.is_approaching = true;
        state.time_step = LENGTH;
        let factors = vec![LENGTH.recip(); self.fields.len()];
        matrix.set_zero();
        timed(Phase::Assembly, || {
            self.assemble(kernels, &state, &factors, Some(matrix))
        });
    }

    /// Improves a state with the factors of an earlier Jacobian as long as this converges
    /// quickly (simplified Newton steps). Prescribed values must be in place.
    ///
    fn reuse_factors(
        &self,
        system: &System,
        state: &mut State,
        rates: &RateFormula,
        options: &SolveOptions,
        known: Known,
    ) -> Result<Reuse, Error> {
        let factors = system.factors.as_ref().expect("checked by the caller");
        let mut peaks = vec![0.0; self.fields.len()];
        let start = state.clone();
        if known.residual.is_none() {
            system.settle(self, state, rates);
        }
        let Known {
            mut last,
            step: mut known_step,
            residual,
            taken,
            growth,
        } = known;
        let mut growth = growth.unwrap_or_else(|| self.unknown_growth());
        let slow_convergence = match factors.solver {
            Solver::Direct(_) => SLOW_CONVERGENCE,
            Solver::Iterative(_) => SLOW_ITERATIVE_CONVERGENCE,
        };
        let mut mixing = Mixing {
            last: taken.map(|step| (step.clone(), step)),
            ..Mixing::default()
        };
        let mut residual = residual
            .unwrap_or_else(|| self.residual(system, state, &rates.factors, &factors.fixed));
        for iteration in 0.. {
            let (_, size) = self.worst_field(&residual, &factors.cancelling, &mut peaks);
            if size <= options.tolerance && growth <= SMALL_GROWTH {
                return Ok(Reuse::Converged(SolveReport {
                    newton_iterations: 0,
                    linear_iterations: 0,
                    residual: size,
                    fluctuation: None,
                }));
            }
            if !size.is_finite() {
                // The last step went where the equations have no value.
                *state = start;
                return Ok(Reuse::Failed);
            }
            let step = known_step.take();
            let Some(mut step) = step.or_else(|| factors.step(system, &residual)) else {
                return Ok(Reuse::Slow);
            };
            let current = norm(&step);
            let is_worse = !current.is_finite() || last.is_some_and(|last| current >= last);
            if is_worse && iteration > 0 {
                *state = start;
                return Ok(Reuse::Failed);
            }
            mixing.improve(&mut step);
            let is_slow = last.is_some_and(|last| current > slow_convergence * last)
                || self.limit_changes(&mut step, &factors.scale);
            if is_worse || is_slow || iteration == LARGEST_REUSE {
                return Ok(Reuse::Slow);
            }
            // Further steps would become shorter by this factor each time.
            let convergence = last.map_or(slow_convergence, |last| current / last);
            let rest = convergence / (1.0 - convergence);
            last = Some(current);
            growth = self.largest_growth(&step, &factors.scale);
            let old = state.values.clone();
            advance(state, &old, &step, &factors.scale, 1.0);
            system.settle(self, state, rates);
            let is_accepted = self.is_accepted(&step, &factors.scale, rest, &rates.accepted);
            if is_accepted && rest * growth <= SMALL_GROWTH {
                return Ok(Reuse::Converged(SolveReport {
                    newton_iterations: 0,
                    linear_iterations: 0,
                    residual: size,
                    fluctuation: None,
                }));
            }
            residual = self.residual(system, state, &rates.factors, &factors.fixed);
        }
        unreachable!("the iteration only ends by returning")
    }

    /// Whether this fraction of a scaled step does not matter for any field.
    fn is_accepted(&self, step: &[f64], scale: &[f64], fraction: f64, accepted: &[f64]) -> bool {
        let mut fields = self.fields.iter().zip(accepted);
        !accepted.is_empty()
            && fields.all(|(field, accepted)| {
                let range = self.dof_range(field);
                let changes = step[range.clone()].iter().zip(&scale[range]);
                let size = local_size(changes.map(|(step, scale)| step * scale));
                fraction * size <= *accepted
            })
    }

    /// Shortens a scaled step where fields must not change that much at once.
    fn limit_changes(&self, step: &mut [f64], scale: &[f64]) -> bool {
        let mut is_limited = false;
        for field in self.fields.iter().filter(|f| f.largest_change.is_finite()) {
            for i in self.dof_range(field) {
                let limit = field.largest_change / scale[i];
                is_limited |= step[i].abs() > limit;
                step[i] = step[i].clamp(-limit, limit);
            }
        }
        // The densities would grow by these factors if they were the unknowns. The part that is
        // too much is left out of both fields as far as they have caused it, the base first.
        let excess = |growth: f64| match growth > 1.0 {
            true => growth - 1.0 - growth.ln(),
            false => 0.0,
        };
        for is_for_base in [true, false] {
            for field in &self.fields {
                let Some((base, unit)) = field.exponent else {
                    continue;
                };
                let base = &self.fields[base.0];
                for (own, base) in self.dof_range(field).zip(self.dof_range(base)) {
                    let by_own = -step[own] * scale[own] / unit;
                    let by_base = step[base] * scale[base] / unit;
                    let excess = excess(by_own + by_base);
                    let part = match is_for_base {
                        true => (excess - by_own.max(0.0)).max(0.0),
                        false => excess.min(by_own.max(0.0)),
                    };
                    is_limited |= part > 0.0;
                    if is_for_base {
                        step[base] -= part * unit / scale[base];
                    } else {
                        step[own] += part * unit / scale[own];
                    }
                }
            }
        }
        is_limited
    }

    /// The largest relative change of a density in a scaled step, see
    /// [`Problem::set_exponent`].
    fn largest_growth(&self, step: &[f64], scale: &[f64]) -> f64 {
        let mut largest: f64 = 0.0;
        for field in &self.fields {
            let Some((base, unit)) = field.exponent else {
                continue;
            };
            let base = self.dof_range(&self.fields[base.0]);
            for (own, base) in self.dof_range(field).zip(base) {
                let change = step[base] * scale[base] - step[own] * scale[own];
                largest = largest.max((change / unit).abs());
            }
        }
        largest
    }

    /// The same before the first step.
    fn unknown_growth(&self) -> f64 {
        match self.fields.iter().any(|field| field.exponent.is_some()) {
            true => f64::INFINITY,
            false => 0.0,
        }
    }

    /// Whether a scaled step moves bodies that may touch others by more than the size of the
    /// whole model. Nothing holds them then, and they would never return.
    fn loses_bodies(&self, state: &State, step: &[f64], scale: &[f64]) -> bool {
        /// Sizes of the model within which bodies stay, also if they roll or slide.
        const LARGEST_WAY: f64 = 10.0;
        if self.meetings.is_empty() {
            return false;
        }
        let vertices = self.mesh.vertices();
        let extent = |axis: usize| {
            let places = vertices.iter().map(|vertex| vertex[axis]);
            let ends = places.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], x| {
                [low.min(x), high.max(x)]
            });
            ends[1] - ends[0]
        };
        let size = (0..self.mesh.dimension()).map(extent).fold(0.0, f64::hypot);
        self.meetings.iter().any(|meeting| {
            let Way::Displacement(displacement) = meeting.way else {
                return false;
            };
            let mut range = self.dof_range(self.data(displacement));
            range.any(|dof| {
                let change = step[dof] * scale[dof];
                change.abs() > size || (state.values[dof] + change).abs() > LARGEST_WAY * size
            })
        })
    }

    /// Whether all unknowns belong to single cells.
    fn is_discontinuous(&self) -> bool {
        self.solved_fields().all(|field| {
            field.element.is_cellwise() && field.united.is_empty() && field.copies.is_empty()
        })
    }

    /// Whether a discontinuous field is carried through the facets between cells, such as
    /// the density of a gas, instead of depending only on other fields in the same cell.
    fn is_carried(&self, field: &FieldData) -> bool {
        let is_tested = |term: &Term| {
            term.region.is_inner() && std::ptr::eq(&self.fields[term.test.field.0], field)
        };
        field.element.is_cellwise()
            && field.united.is_empty()
            && field.copies.is_empty()
            && self.terms.iter().any(is_tested)
    }

    fn has_swept(&self) -> bool {
        self.solved_fields().any(|field| field.is_swept)
    }

    /// The unknowns of each cell for each group of components of all swept fields, numbered without
    /// those of other fields.
    fn lines(&self) -> Vec<Vec<Vec<u32>>> {
        let mut lines = Vec::new();
        let mut first = 0;
        for field in self.fields.iter().filter(|field| field.is_swept) {
            let single = || (0..field.stride).map(|component| vec![vec![component]]);
            let groups = match field.groups.is_empty() {
                true => single().collect(),
                false => field.groups.clone(),
            };
            let mut all = vec![Vec::new(); groups.len()];
            for cell in 0..self.mesh.cell_count() {
                let mut dofs = Vec::new();
                self.cell_dofs(field, cell, &mut dofs);
                for (groups, line) in groups.iter().zip(&mut all) {
                    line.extend(groups.iter().map(|group| -> Vec<u32> {
                        let own = group.iter().flat_map(|&component| {
                            let own = dofs.iter().skip(component);
                            own.step_by(field.stride)
                        });
                        own.map(|dof| (dof - field.offset + first) as u32).collect()
                    }));
                }
            }
            lines.extend(all);
            first += self.dof_range(field).len();
        }
        lines
    }

    /// Whether only some of the fields are carried from cell to cell.
    fn has_carried_part(&self) -> bool {
        let mut fields = self.solved_fields();
        let is_first = fields.next().is_some_and(|field| self.is_carried(field));
        fields.any(|field| self.is_carried(field) != is_first)
    }

    /// Whether all fields are linear in each cell and continuous.
    fn is_linear(&self) -> bool {
        self.solved_fields().all(|f| f.element == Element::Linear)
    }

    /// Whether a multigrid finds suitable coarse grids from the matrix alone: for linear
    /// elements, and for quadratic ones without unknowns such as a pressure that keeps a volume.
    fn has_smooth_errors(&self, matrix: &CsrMatrix) -> bool {
        let is_positive = || (0..matrix.size()).all(|row| matrix.get(row, row) > 0.0);
        self.is_linear() || self.solved_fields().all(|f| f.element.is_nodal()) && is_positive()
    }

    /// Whether there are unknowns that are the same everywhere, besides others.
    pub(crate) fn has_single_unknowns(&self) -> bool {
        let is_single = |field: &FieldData| field.element == Element::Uniform;
        self.solved_fields().any(is_single) && !self.solved_fields().all(is_single)
    }

    /// Combines a solver for all fields that depend on the place with the elimination of
    /// the others.
    pub(crate) fn border(
        &self,
        matrix: &CsrMatrix,
        fixed: &[bool],
        scale: &[f64],
        solve: impl FnOnce(
            &Problem,
            &Arc<CsrMatrix>,
            &[bool],
            &[f64],
        ) -> Option<Box<dyn Preconditioner>>,
    ) -> Option<Box<dyn Preconditioner>> {
        let (part, unknowns) = self.part(|field| field.element != Element::Uniform);
        let fixed: Vec<bool> = unknowns.iter().map(|&i| fixed[i as usize]).collect();
        let scale: Vec<f64> = unknowns.iter().map(|&i| scale[i as usize]).collect();
        let solve = |matrix| solve(&part, &matrix, &fixed, &scale);
        Some(Box::new(Border::new(matrix, unknowns, solve)?))
    }

    /// Combines solutions on small parts, exact or not, with those for smooth changes.
    pub(crate) fn divided_solver(
        &self,
        matrix: &Arc<CsrMatrix>,
        fixed: &[bool],
        scale: &[f64],
        uses_corners: bool,
    ) -> Box<dyn Preconditioner> {
        if self.has_single_unknowns() {
            let solve = |part: &Problem, matrix: &_, fixed: &[bool], scale: &[f64]| {
                Some(part.divided_solver(matrix, fixed, scale, uses_corners))
            };
            let solver = self.border(matrix, fixed, scale, solve);
            return solver.expect("it always applies");
        }
        let solve_part = |part: &Problem, unknowns: &[u32], matrix: CsrMatrix| {
            let pick = |values: &[f64]| -> Vec<f64> {
                unknowns.iter().map(|&i| values[i as usize]).collect()
            };
            let fixed: Vec<bool> = unknowns.iter().map(|&i| fixed[i as usize]).collect();
            part.divided_solver(&Arc::new(matrix), &fixed, &pick(scale), uses_corners)
        };
        let solve_exactly = |matrix: CsrMatrix| -> Box<dyn Preconditioner> {
            Box::new(SparseLu::for_iterations(&matrix))
        };
        if self.has_swept() {
            let (_, swept) = self.part(|field| field.is_swept);
            let (rest, first) = self.part(|field| !field.is_swept);
            let failed = std::cell::Cell::new(false);
            let sweep = |matrix: CsrMatrix| -> Box<dyn Preconditioner> {
                match Sweep::new(&matrix, &self.lines()) {
                    Ok(sweep) => Box::new(sweep),
                    Err(_) => {
                        failed.set(true);
                        Box::new(Unchanged)
                    }
                }
            };
            let solver: Box<dyn Preconditioner> = if first.is_empty() {
                sweep(CsrMatrix::clone(matrix))
            } else {
                let solve_first = |matrix: CsrMatrix| {
                    if rest.mesh.dimension() < 3 || rest.unknown_count() < DIRECT_LIMIT {
                        solve_exactly(matrix)
                    } else {
                        solve_part(&rest, &first, matrix)
                    }
                };
                let groups = ((first.clone(), solve_first), (swept, sweep));
                Box::new(Overlay::new(matrix.clone(), groups.0, groups.1))
            };
            if !failed.get() {
                return solver;
            }
        }
        if self.has_carried_part() {
            let (carried, second) = self.part(|field| self.is_carried(field));
            let (rest, first) = self.part(|field| !self.is_carried(field));
            let solve_first = |matrix: CsrMatrix| {
                if rest.mesh.dimension() < 3 || rest.unknown_count() < DIRECT_LIMIT {
                    solve_exactly(matrix)
                } else {
                    solve_part(&rest, &first, matrix)
                }
            };
            // The gas hardly moves what is around it within a step, but not the reverse.
            let solver = Overlay::new(
                matrix.clone(),
                (first.clone(), solve_first),
                (second.clone(), |matrix| {
                    solve_part(&carried, &second, matrix)
                }),
            );
            return Box::new(solver.once());
        }
        if self.has_surfaces() {
            let (volumes, unknowns) = self.part(|field| field.facets.is_none());
            let on_surfaces = self.unknowns_on_surfaces();
            return Box::new(Overlay::new(
                matrix.clone(),
                (on_surfaces, solve_exactly),
                (unknowns.clone(), |matrix| {
                    solve_part(&volumes, &unknowns, matrix)
                }),
            ));
        }
        if self.is_discontinuous() {
            let parts = self.compact_cells(CELLS_PER_PART);
            if let Ok(factors) = BlockIlu0::new(matrix, &parts) {
                return Box::new(factors);
            }
        }
        if self.has_smooth_errors(matrix) {
            let is_symmetric =
                |field: &FieldData| matrix.is_symmetric(self.dof_range(field), ROUNDED_ASYMMETRY);
            let turns = self.fields.iter().all(is_symmetric);
            let nodes = self.nodes(fixed, scale, turns);
            if let Ok(grids) = Multigrid::new(matrix, &nodes, &MultigridOptions::default()) {
                return Box::new(grids);
            }
        }
        if uses_corners && let Some(solver) = self.nested_solver(matrix, fixed, scale) {
            return solver;
        }
        // Often sufficient, and it needs the least memory.
        let is_simple = self.fields.iter().all(|f| f.element.is_nodal())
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
            matrix.clone(),
            smoother,
            self.aggregates(fixed, scale, None),
        ))
    }

    pub(crate) fn has_edges(&self) -> bool {
        self.solved_fields().any(|f| f.element.is_edge())
    }

    /// Whether [`Self::nested_solver`] applies: for quadratic fields of which some unknowns
    /// have no positive diagonal entry, such as a pressure that keeps a volume.
    /// Fields on edges have a solver of their own.
    fn has_corner_space(&self, matrix: &CsrMatrix) -> bool {
        if self.has_edges() {
            return self.mesh.dimension() == 3;
        }
        // Fields on boundaries are solved exactly.
        let is_single = |field: &FieldData| field.element == Element::Uniform;
        let fields = self.solved_fields().filter(|field| field.facets.is_none());
        let mut fields = fields.filter(|field| !is_single(field));
        fields.clone().all(|f| f.element.is_nodal())
            && fields.clone().any(|f| f.element == Element::Quadratic)
            && fields.any(|f| self.dof_range(f).any(|row| matrix.get(row, row) <= 0.0))
    }

    /// Combines incomplete factors with a solution for elements that are linear on the
    /// same mesh.
    fn nested_solver(
        &self,
        matrix: &Arc<CsrMatrix>,
        fixed: &[bool],
        scale: &[f64],
    ) -> Option<Box<dyn Preconditioner>> {
        let parts = self.compact_parts(INCOMPLETE_SIZE);
        let smoother = Schwarz::incomplete(matrix, &parts, 0).ok()?;
        let (interpolation, corners) = self.corner_space(fixed, scale, |_| false);
        let coarse = |matrix: CsrMatrix| -> Box<dyn Preconditioner> {
            if matrix.size() <= DIRECT_CORNERS {
                return Box::new(SparseLu::for_iterations(&matrix));
            }
            let of_corners = |part: Vec<usize>| -> Vec<usize> {
                let numbers = part.iter().filter_map(|&dof| corners[dof]);
                numbers.map(|corner| corner as usize).collect()
            };
            let count = matrix.size().div_ceil(PART_SIZE);
            let parts = self.compact_parts(self.dof_count().div_ceil(count));
            let parts: Vec<_> = parts.into_iter().map(of_corners).collect();
            let matrix = Arc::new(matrix);
            let solver = TwoLevel::new(
                matrix.clone(),
                Box::new(Schwarz::new(&matrix, &parts, 1)),
                self.aggregates(fixed, scale, Some(&corners)),
            );
            let accuracy = GmresOptions {
                tolerance: CORNER_TOLERANCE,
                max_iterations: CORNER_ITERATIONS,
                restart: CORNER_ITERATIONS,
            };
            Box::new(Inner::new(matrix, Box::new(solver), accuracy))
        };
        let smoother = Box::new(smoother);
        let nested = Nested::new(matrix.clone(), smoother, interpolation, coarse);
        Some(Box::new(nested))
    }

    /// Factors that bring the diagonal of a matrix to one.
    ///
    /// Rows without a diagonal entry, such as those of a pressure, are scaled by
    /// their largest entry after the scaling of the columns.
    pub(crate) fn scaling(&self, matrix: &CsrMatrix) -> Vec<f64> {
        let size = matrix.size();
        let mut diagonal = matrix.diagonal();
        diagonal.iter_mut().for_each(|value| *value = value.abs());
        // Fluxes through a discontinuous cell can cancel on the diagonal, such as those of
        // mass at an outlet. The other entries of the row show its true size, because
        // the parts of such a field have values of a similar size.
        for field in self.fields.iter().filter(|f| f.element.is_cellwise()) {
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
        // diagonal are rounding errors, compared to the first function of the edge
        // or triangle.
        let mut is_rounded = vec![false; size];
        for field in &self.fields {
            for [node, other] in field.element.gradients(&self.mesh) {
                let [row, other] = [node, other].map(|node| field.offset + node);
                is_rounded[row] = diagonal[row] <= ROUNDED_DIAGONAL * diagonal[other];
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
        // The small diagonal entries of a pressure in a material that is hard to compress
        // say little, so that its size follows from the other entries as well.
        let is_positive = |row: usize| matrix.get(row, row) > 0.0 && !is_rounded[row];
        for row in (0..size).filter(|&row| matrix.get(row, row) < 0.0) {
            let largest = largest(row, &scale, &is_positive);
            scale[row] = scale[row].min(largest.recip());
        }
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
                continue;
            }
            // In conductors, such functions are connected with each other, or with those of
            // the other part of an oscillation.
            let (columns, values) = matrix.row(row);
            let entries = columns.iter().zip(values);
            let others = entries.filter(|(column, _)| is_rounded[**column as usize]);
            let largest = others.map(|(_, value)| value.abs()).fold(0.0, f64::max);
            if largest > 0.0 {
                scale[row] = largest.sqrt().recip();
            }
        }
        scale
    }

    /// Refuses equations that contain something that is not a finite number.
    pub(crate) fn check_defined(
        &self,
        iterations: usize,
        is_defined: impl Fn(usize) -> bool,
    ) -> Result<(), Error> {
        let mut fields = self.fields.iter();
        match fields.find(|field| !self.dof_range(field).all(&is_defined)) {
            Some(field) => Err(Error::NotConverged {
                iterations,
                field: field.name.clone(),
                residual: f64::NAN,
            }),
            None => Ok(()),
        }
    }

    /// Name and relative residual of the field that is furthest from convergence.
    fn worst_field(
        &self,
        residual: &Residual,
        cancelling: &[[f64; 2]],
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
            let cancelling = &cancelling[range];
            let sum = |part: usize| cancelling.iter().map(|sizes| sizes[part].powi(2)).sum();
            let [cancelling, added] = [0, 1].map(|part| f64::sqrt(sum(part)));
            let reference = if value <= ROUNDING * cancelling {
                // While a field is almost zero, all of it may be rounding errors.
                if field.typical_size.max(field.reference) > 0.0 {
                    peak.max(cancelling)
                } else if value <= ROUNDING * added {
                    // The same for fields that depend on others, like a velocity on a
                    // displacement that is hardly there.
                    peak.max(added)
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

/// The factors of a matrix if there is enough memory for them.
pub(crate) fn factors(matrix: &CsrMatrix, analysis: &Analysis) -> Result<SparseLu, Error> {
    if analysis.has_room() {
        Ok(SparseLu::with_analysis(matrix, analysis))
    } else {
        let needed = analysis.memory();
        Err(Error::Memory { needed })
    }
}

/// Replaces the rows and columns of fixed unknowns by those of the identity.
///
/// Dropping the columns is valid because fixed unknowns do not change in a step.
pub(crate) fn eliminate(matrix: &mut CsrMatrix, fixed: &[bool]) {
    matrix.for_each_row_mut(|row, columns, values| {
        for (&column, value) in columns.iter().zip(values) {
            let column = column as usize;
            if fixed[row] || fixed[column] {
                *value = if row == column { 1.0 } else { 0.0 };
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use weakform_mesh::{BoundaryId, DomainId, box_mesh, interval_mesh};
    use weakform_symbolic::Expr;

    use super::*;

    #[test]
    fn strong_saturation_is_no_obstacle() {
        // Whole steps go much too far, as the material hardens by a factor of 1e6.
        let mut problem = Problem::new(interval_mesh(0.0, 1.0, 40));
        let u = problem.add_field("u", 1, Element::Quadratic);
        let everywhere = Region::Domain(DomainId(0));
        let gradient = u.derivative(0, 0);
        let flux = &gradient * (1.0 + 1e6 * gradient.pow(8.0));
        problem.add_term(everywhere, u.derivative_slot(0, 0), flux);
        problem.add_term(everywhere, u.value_slot(0), Expr::from(-1000.0));
        problem.constrain(u, 0, BoundaryId(0), 0.0);
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default());
        let report = report.unwrap();
        assert!(report.newton_iterations <= 15, "{report:?}");
        // The flux at the fixed end balances the whole source.
        let slope = (1e3_f64 / 1e6).powf(1.0 / 9.0);
        let end = state.values.iter().copied().fold(0.0, f64::max);
        assert!((end / (0.9 * slope) - 1.0).abs() < 1e-3, "{end}");
    }

    #[test]
    fn a_complete_jacobian_gives_the_same_products() {
        let mut problem = Problem::new(box_mesh([1.0, 2.0, 1.5], [3, 2, 2]));
        let u = problem.add_field("u", 1, Element::Linear);
        let v = problem.add_field("v", 2, Element::Linear);
        let faces = Region::VolumeFaces(DomainId(0));
        let first = u.ahead(0) * v.value(1) + v.neighbor_ahead(1).pow(2.0) - u.neighbor(0);
        problem.add_term(faces, u.value_slot(0), first);
        let second = Expr::normal(0) * v.ahead(0) * u.ahead(0) + v.value(1);
        problem.add_term(faces, v.value_slot(0), second);
        problem.add_term(faces, v.value_slot(1), v.neighbor(1) - v.value(1));
        let mut state = problem.zero_state();
        let varied = |i: usize| (1.7 * i as f64 + 0.3).sin();
        state.values = (0..state.values.len()).map(varied).collect();

        let mut system = System::new(&problem).unwrap();
        system.fit(&problem, &state);
        let matrix = Arc::make_mut(&mut system.matrix);
        matrix.set_zero();
        let rates = problem.no_rates();
        let assembled = problem.assemble(&system.kernels, &state, &rates, Some(matrix));
        assert!(!assembled.remote.is_empty());
        let size = matrix.size();
        let fixed: Vec<bool> = (0..size).map(|i| i % 7 == 0).collect();
        let scale: Vec<f64> = (0..size).map(|i| 1.0 + 0.1 * (i % 5) as f64).collect();
        eliminate(matrix, &fixed);
        matrix.scale_symmetrically(&scale);
        let jacobian = Jacobian {
            matrix,
            remote: &assembled.remote,
            fixed: &fixed,
            scale: &scale,
        };
        let x: Vec<f64> = (0..size).map(|i| (0.9 * i as f64).cos()).collect();
        let [mut parts, mut whole] = [vec![0.0; size], vec![0.0; size]];
        jacobian.multiply(&x, &mut parts);
        jacobian.complete().multiply(&x, &mut whole);
        for (a, b) in parts.iter().zip(&whole) {
            assert!((a - b).abs() < 1e-12 * norm(&parts), "{a} {b}");
        }
    }

    #[test]
    fn earlier_steps_improve_the_next_ones() {
        // Each unknown approaches the solution by another factor, up to 0.9 per step.
        let size = 30;
        let factor = |i: usize| 0.9 - 0.1 * (i % 6) as f64;
        let solution = |i: usize| (i as f64).sin();
        let count = |is_mixed: bool, scale_of: &dyn Fn(usize) -> f64| {
            let mut state = vec![0.0; size];
            let mut delays = Delays::default();
            for iteration in 0..1000 {
                // The scale of the steps changes each time.
                let scale: Vec<f64> = (0..size).map(|i| 1.0 + scale_of(iteration + i)).collect();
                let step = (0..size).map(|i| (1.0 - factor(i)) * (solution(i) - state[i]));
                let mut step: Vec<f64> = step.zip(&scale).map(|(x, scale)| x / scale).collect();
                if norm(&step) < 1e-10 {
                    return iteration;
                }
                if is_mixed {
                    delays.improve(&mut step, &scale, &state);
                }
                for ((value, step), scale) in state.iter_mut().zip(&step).zip(&scale) {
                    *value += step * scale;
                }
            }
            1000
        };
        assert!(count(false, &|_| 0.0) > 100);
        // As many different factors as there are, and a last step.
        assert!(count(true, &|_| 0.0) <= 8);
        assert!(count(true, &|i| 0.5 * (i % 3) as f64) <= 8);
    }
}
