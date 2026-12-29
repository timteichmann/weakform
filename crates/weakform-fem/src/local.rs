//! Fields whose equations hold in each cell on their own, such as plastic strains.
//!
//! Their unknowns are eliminated from linear systems, which then have the size of those
//! without them. Their equations are solved in each cell whenever the other fields change, so
//! that Newton's method only sees the others (nonlinear elimination).

use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use weakform_kernels::map;
use weakform_linalg::{Condensation, Condensed, CsrMatrix, Phase, invert, norm, timed};

use crate::assembly::{Kernel, Piece, Residual};
use crate::basis::Element;
use crate::problem::Constraint;
use crate::solve::RateFormula;
use crate::{Error, Problem, Region, State};

/// Residuals below this fraction of the terms that cancel in them are small enough.
const TOLERANCE: f64 = 1e-12;
/// The same if they do not become smaller by [`CONVERGENCE`] any more, because rounding errors
/// of the other fields are larger.
const ROUNDED: f64 = 1e-9;
const CONVERGENCE: f64 = 0.1;
/// Changes below this fraction of the values, or of [`Problem::set_reference`], are rounding
/// errors.
const NEGLIGIBLE: f64 = 1e-14;
/// Laws with a sudden change need a few steps more than smooth ones.
const MOST_STEPS: usize = 20;

/// The equations of all local fields.
pub(crate) struct Locals {
    /// The problem without them.
    pub rest: Arc<Problem>,
    /// Unknowns of each cell.
    cells: Vec<Vec<u32>>,
    /// The usual size of each unknown of a cell, or zero.
    references: Vec<f64>,
    /// The equations alone, with all other fields given.
    own: Problem,
    solver: Mutex<CellSolver>,
    plan: Mutex<Option<Arc<Condensation>>>,
}

/// The compiled equations with the storage for their Jacobian.
struct CellSolver {
    /// The equations without and with their derivatives.
    kernels: [Vec<Kernel>; 2],
    matrix: CsrMatrix,
}

impl Problem {
    /// Marks the fields whose equations only contain fields of the same cell.
    fn local_fields(&self) -> Vec<bool> {
        let mut is_local: Vec<bool> = self
            .fields
            .iter()
            .map(|field| {
                matches!(
                    field.element,
                    Element::Constant | Element::DiscontinuousLinear
                ) && field.united.is_empty()
                    && field.copies.is_empty()
                    && field.facets.is_none()
                    && field.beyond.is_empty()
            })
            .collect();
        let mut has_equation = vec![false; is_local.len()];
        for term in &self.terms {
            let field = term.test.field.0;
            has_equation[field] = true;
            is_local[field] &= matches!(term.region, Region::Volume | Region::Domain(_));
        }
        for constraint in &self.constraints {
            let (Constraint::Component { field, .. }
            | Constraint::Tangential { field, .. }
            | Constraint::Point { field, .. }) = constraint;
            is_local[field.id().0] = false;
        }
        for (is_local, has_equation) in is_local.iter_mut().zip(has_equation) {
            *is_local &= has_equation;
        }
        is_local
    }

    /// The equations that can be solved in each cell, if there are any besides others.
    pub(crate) fn locals(&self) -> Result<Option<Locals>, Error> {
        let is_local = self.local_fields();
        let is_kept = |field: usize| !is_local[field];
        let has_others = self.terms.iter().any(|term| is_kept(term.test.field.0));
        if !is_local.contains(&true) || !has_others || !self.distant.is_empty() {
            return Ok(None);
        }
        let own = self.with_equations_of(&is_local);
        let is_trial = |field: usize| is_local[field];
        let kernels = [
            own.compile_kernels(false)?,
            own.compile_kernels_for(true, &is_trial)?,
        ];
        let matrix = own.create_matrix(&kernels[1], &Default::default());
        let fields = self.fields.iter().zip(&is_local);
        let fields = fields.filter_map(|(field, is_local)| is_local.then_some(field));
        let cells = map(self.mesh.cell_count(), |cell| {
            let mut dofs = Vec::new();
            for field in fields.clone() {
                self.cell_dofs(field, cell, &mut dofs);
            }
            dofs.into_iter().map(|dof| dof as u32).collect()
        });
        let references = fields.clone().flat_map(|field| {
            let count = field.stride * field.element.local_count(self.mesh.dimension());
            std::iter::repeat_n(field.reference, count)
        });
        let references = references.collect();
        let (rest, _) = self.part(|field| !fields.clone().any(|own| std::ptr::eq(own, field)));
        Ok(Some(Locals {
            rest: Arc::new(rest),
            cells,
            references,
            own,
            solver: Mutex::new(CellSolver { kernels, matrix }),
            plan: Mutex::default(),
        }))
    }
}

/// Which cells the integrals of a kernel extend over.
fn pieces(problem: &Problem, kernel: &Kernel) -> Vec<Piece> {
    let find = || problem.pieces(kernel.region, false, None);
    kernel.pieces.get_or_init(find).clone()
}

impl Locals {
    /// Eliminates the unknowns from the matrix of a linear system.
    ///
    /// `None` if they have to stay.
    pub fn condense(&self, matrix: &CsrMatrix) -> Option<(CsrMatrix, Condensed)> {
        timed(Phase::Analysis, || {
            let mut plan = self.plan.lock().unwrap_or_else(PoisonError::into_inner);
            if !plan.as_ref().is_some_and(|plan| plan.fits(matrix)) {
                *plan = Condensation::new(matrix, self.cells.clone()).map(Arc::new);
            }
        });
        let plan = self.plan.lock().unwrap_or_else(PoisonError::into_inner);
        let plan = plan.clone()?;
        timed(Phase::Factorization, || plan.apply(matrix))
    }

    /// Solves the equations for given values of all other fields, starting from the state.
    ///
    /// Cells where this fails keep their values, which the following steps improve.
    pub fn settle(&self, state: &mut State, rates: &RateFormula) {
        timed(Phase::Assembly, || self.solve_cells(state, rates));
    }

    fn solve_cells(&self, state: &mut State, rates: &RateFormula) {
        let mut solver = self.solver.lock().unwrap_or_else(PoisonError::into_inner);
        let CellSolver { kernels, matrix } = &mut *solver;
        let [residuals, kernels] = kernels;
        let mut factors = vec![0.0; state.values.len()];
        for (field, &factor) in self.own.fields.iter().zip(&rates.factors) {
            factors[self.own.dof_range(field)].fill(factor);
        }
        // Most cells need nothing, so that derivatives are only computed for the others.
        let residual = self.own.assemble(residuals, state, &rates.factors, None);
        let is_active = map(self.cells.len(), |cell| {
            relative_size(&self.cells[cell], &residual) > TOLERANCE
        });
        let cells = is_active.iter().enumerate();
        let cells = cells.filter_map(|(cell, active)| active.then_some(cell as u32));
        let mut active: Vec<u32> = cells.collect();
        if active.is_empty() {
            return;
        }
        let all: Vec<Vec<Piece>> = kernels.iter().map(|k| pieces(&self.own, k)).collect();
        select(kernels, &all, &is_active);
        let mut start: Vec<(u32, Vec<f64>)> = Vec::new();
        let mut sizes = vec![f64::INFINITY; active.len()];
        for step in 0..=MOST_STEPS {
            matrix.for_each_row_mut(|_, _, values| values.fill(0.0));
            let residual = self
                .own
                .assemble(kernels, state, &rates.factors, Some(matrix));
            let changes = map(active.len(), |index| {
                let cell = &self.cells[active[index] as usize];
                let pick = |values: &[f64]| -> Vec<f64> {
                    cell.iter().map(|&dof| values[dof as usize]).collect()
                };
                let own = pick(&residual.values);
                let size = relative_size(cell, &residual);
                if size <= TOLERANCE || size <= ROUNDED && size > CONVERGENCE * sizes[index] {
                    return Change::Nothing;
                }
                let count = cell.len();
                let mut block = vec![0.0; count * count];
                for (row, &dof) in cell.iter().enumerate() {
                    let entries = block[row * count..][..count].iter_mut();
                    let mut is_empty = true;
                    for (value, &column) in entries.zip(cell) {
                        *value = matrix.get(dof as usize, column as usize);
                        is_empty &= *value == 0.0;
                    }
                    if is_empty {
                        // The field does not exist in this domain.
                        block[row * count + row] = 1.0;
                    }
                }
                let Some(inverse) = invert_scaled(block, count) else {
                    return Change::Failure;
                };
                let rows = inverse.chunks_exact(count);
                let change = rows.map(|row| -row.iter().zip(&own).map(|(a, b)| a * b).sum::<f64>());
                let change: Vec<f64> = change.collect();
                if norm(&change)
                    <= NEGLIGIBLE * norm(&pick(&state.values)).max(norm(&self.references))
                {
                    return Change::Nothing;
                }
                match change.iter().all(|value| value.is_finite()) {
                    true => Change::By(change, size),
                    false => Change::Failure,
                }
            });
            if step == 0 {
                let cells = active.iter().zip(&changes);
                let cells = cells.filter(|(_, change)| matches!(change, Change::By(..)));
                start = cells
                    .map(|(&cell, _)| {
                        let dofs = self.cells[cell as usize].iter();
                        (cell, dofs.map(|&dof| state.values[dof as usize]).collect())
                    })
                    .collect();
            }
            let mut set = |cell: u32, value: &dyn Fn(usize, f64) -> f64| {
                for (place, &dof) in self.cells[cell as usize].iter().enumerate() {
                    let dof = dof as usize;
                    state.values[dof] = value(place, state.values[dof]);
                    state.rates[dof] = factors[dof] * state.values[dof] + rates.history[dof];
                }
            };
            let mut next = Vec::new();
            sizes.clear();
            for (&cell, change) in active.iter().zip(&changes) {
                match change {
                    Change::By(change, size) if step < MOST_STEPS => {
                        set(cell, &|place, value| value + change[place]);
                        sizes.push(*size);
                        next.push(cell);
                    }
                    Change::Nothing => {}
                    _ => {
                        if let Ok(index) = start.binary_search_by_key(&cell, |(cell, _)| *cell) {
                            set(cell, &|place, _| start[index].1[place]);
                        }
                    }
                }
            }
            active = next;
            if active.is_empty() {
                break;
            }
            let mut is_active = vec![false; self.cells.len()];
            active.iter().for_each(|&c| is_active[c as usize] = true);
            select(kernels, &all, &is_active);
        }
        for (kernel, all) in kernels.iter_mut().zip(all) {
            kernel.pieces = OnceLock::from(all);
        }
    }
}

/// Lets kernels only extend over some of the cells.
fn select(kernels: &mut [Kernel], all: &[Vec<Piece>], is_active: &[bool]) {
    for (kernel, all) in kernels.iter_mut().zip(all) {
        let own = all.iter().filter(|piece| is_active[piece.cell]);
        kernel.pieces = OnceLock::from(own.cloned().collect::<Vec<_>>());
    }
}

/// What remains of the equations of a cell, compared to the terms that cancel in them.
fn relative_size(cell: &[u32], residual: &Residual) -> f64 {
    let size = |values: &[f64]| -> f64 {
        let squares = cell.iter().map(|&dof| values[dof as usize].powi(2));
        squares.sum::<f64>().sqrt()
    };
    match size(&residual.values) {
        0.0 => 0.0,
        value => value / size(&residual.magnitudes),
    }
}

/// What a step does to the values in a cell.
enum Change {
    Nothing,
    /// A step, with the relative size of the residual before it.
    By(Vec<f64>, f64),
    Failure,
}

/// The inverse of a matrix whose rows may have different units.
fn invert_scaled(mut matrix: Vec<f64>, size: usize) -> Option<Vec<f64>> {
    let scales = matrix.chunks_exact_mut(size).map(|row| {
        let largest = row.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        row.iter_mut().for_each(|value| *value /= largest);
        largest
    });
    let scales: Vec<f64> = scales.collect();
    let mut inverse = invert(matrix, size)?;
    for row in inverse.chunks_exact_mut(size) {
        row.iter_mut().zip(&scales).for_each(|(x, s)| *x /= s);
    }
    Some(inverse)
}

#[cfg(test)]
mod tests {
    use weakform_mesh::rectangle_mesh;
    use weakform_symbolic::Expr;

    use super::*;
    use crate::SolveOptions;

    /// `-div(grad u - p) = 1` with `p + p^3 = u_x` in each cell, or `p = 0` in others.
    #[test]
    fn equations_inside_of_cells_are_solved_there() {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [6; 2]));
        let u = problem.add_field("u", 1, Element::Quadratic);
        let p = problem.add_field("p", 1, Element::DiscontinuousLinear);
        for axis in 0..2 {
            let mut flux = 10.0 * u.derivative(0, axis);
            if axis == 0 {
                flux = flux - p.value(0);
            }
            problem.add_term(Region::Volume, u.derivative_slot(0, axis), flux);
        }
        problem.add_term(Region::Volume, u.value_slot(0), Expr::constant(-1000.0));
        let law = p.value(0) + p.value(0).pow(3.0) - u.derivative(0, 0);
        problem.add_term(Region::Volume, p.value_slot(0), law.clone());
        for name in ["x_min", "x_max"] {
            let boundary = problem.mesh().boundary(name).unwrap();
            problem.constrain(u, 0, boundary, Expr::constant(0.0));
        }
        let locals = problem.locals().unwrap().expect("p is local");
        assert_eq!(locals.rest.dof_count(), 13 * 13);

        let mut state = problem.zero_state();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        // The unknowns inside of cells follow from the others alone.
        let expected = state.clone();
        let range = problem.dof_range(problem.data(p));
        state.values[range].fill(0.0);
        let rates = RateFormula {
            factors: problem.no_rates(),
            history: vec![0.0; problem.dof_count()],
            accepted: Vec::new(),
        };
        locals.settle(&mut state, &rates);
        let largest = expected.values.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        assert!(largest > 1.0, "{largest}");
        for (value, expected) in state.values.iter().zip(&expected.values) {
            assert!((value - expected).abs() < 1e-8 * largest);
        }
    }

    #[test]
    fn fluxes_between_cells_are_not_local() {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [2; 2]));
        let u = problem.add_field("u", 1, Element::Linear);
        let p = problem.add_field("p", 1, Element::Constant);
        problem.add_term(Region::Volume, u.value_slot(0), u.value(0) - p.value(0));
        problem.add_term(Region::Volume, p.value_slot(0), p.value(0) - 1.0);
        assert!(problem.locals().unwrap().is_some());
        let jump = p.value(0) - p.neighbor(0);
        problem.add_term(Region::InnerFacets, p.value_slot(0), jump);
        assert!(problem.locals().unwrap().is_none());
    }
}
