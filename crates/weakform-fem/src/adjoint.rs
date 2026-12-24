//! How much a quantity depends on errors anywhere in a solution.

use std::sync::Arc;

use weakform_linalg::{GmresOptions, SparseLu, gmres};
use weakform_mesh::{BoundaryId, Point};
use weakform_symbolic::{Expr, Symbol};

use crate::problem::Term;
use crate::solve::{System, eliminate};
use crate::{Error, Field, Problem, Region, State};

/// A quantity that is computed from a solution.
#[derive(Clone, Debug)]
pub enum Goal {
    /// The sum of integrals.
    Integrals(Vec<(Region, Expr)>),
    /// The largest value in some regions, or the smallest one if the flag is set.
    Extreme(Vec<(Region, Expr)>, bool),
    /// The value at a point.
    At(Point, Expr),
    /// What the prescribed values of a component supply on boundaries, and integrals of
    /// further supplies.
    Reaction(Vec<BoundaryId>, Field, usize, Vec<(Region, Expr)>),
}

/// The influence of all unknowns on a quantity.
pub struct Influence {
    /// The solution of the adjoint problem.
    pub state: State,
    /// For each field, the size of its equations weighted with the influence.
    pub sizes: Vec<f64>,
}

/// Unknowns up to which the adjoint equations are solved directly.
const DIRECT_LIMIT: usize = 150_000;
/// Only errors in some places have to be found, which needs no accurate solution.
const TOLERANCE: f64 = 1e-4;
/// How strongly the surroundings of an extreme value count for it.
const SHARPNESS: f64 = 20.0;

impl Problem {
    /// Finds how much a goal depends on the residual of each equation.
    ///
    /// Returns `None` if the equations cannot be solved with reasonable effort.
    pub fn influence(&self, state: &State, goal: &Goal) -> Result<Option<Influence>, Error> {
        if !self.distant.is_empty() {
            // Facets that see each other have no entries in the matrix.
            return Ok(None);
        }
        let mut fixed = self.apply_constraints(&mut state.clone())?;
        let mut system = System::new(self)?;
        system.fit(self, state);
        let factors = self.no_rates();
        let matrix = Arc::make_mut(&mut system.matrix);
        matrix.set_zero();
        let residual = self.assemble(&system.kernels, state, &factors, Some(matrix));
        if !residual.extrapolations.is_empty() {
            return Ok(None);
        }
        for (row, fixed) in fixed.iter_mut().enumerate() {
            *fixed |= matrix.row(row).1.iter().all(|&value| value == 0.0);
        }
        let mut matrix = matrix.transposed();
        let mut gradient = self.gradient(state, goal)?;
        // The sum of the residuals at a boundary is a reaction. The influence of these is
        // one, as if this value was prescribed.
        let mut prescribed = vec![0.0; gradient.len()];
        if let Goal::Reaction(boundaries, field, component, _) = goal {
            let data = self.data(*field);
            for &boundary in boundaries {
                for node in self.boundary_nodes(data, boundary) {
                    prescribed[data.offset + node * data.stride + component] = -1.0;
                }
            }
            let mut lifting = vec![0.0; gradient.len()];
            matrix.multiply(&prescribed, &mut lifting);
            for (value, lifting) in gradient.iter_mut().zip(&lifting) {
                *value -= lifting;
            }
        }
        eliminate(&mut matrix, &fixed);
        let scale = self.scaling(&matrix);
        matrix.scale_symmetrically(&scale);
        let rhs: Vec<f64> = (0..gradient.len())
            .map(|i| {
                if fixed[i] {
                    0.0
                } else {
                    gradient[i] * scale[i]
                }
            })
            .collect();
        let mut values = vec![0.0; rhs.len()];
        if rhs.iter().any(|&value| value != 0.0) {
            let matrix = Arc::new(matrix);
            let is_direct = self.dimension() < 3 || matrix.size() < DIRECT_LIMIT;
            if !is_direct && self.has_edges() {
                return Ok(None);
            }
            let options = GmresOptions {
                tolerance: TOLERANCE,
                max_iterations: 200,
                ..GmresOptions::default()
            };
            let outcome = if is_direct {
                gmres(
                    &*matrix,
                    &SparseLu::new(&matrix),
                    &rhs,
                    &mut values,
                    &options,
                )
            } else {
                let solver = self.divided_solver(&matrix, &fixed, &scale, false);
                gmres(&*matrix, &*solver, &rhs, &mut values, &options)
            };
            let limit = 100.0 * TOLERANCE;
            if outcome.relative_residual.is_nan() || outcome.relative_residual > limit {
                return Ok(None);
            }
        }
        let mut influence = self.zero_state();
        influence.time = state.time;
        for (i, value) in influence.values.iter_mut().enumerate() {
            *value = values[i] * scale[i] + prescribed[i];
        }
        let sizes = self.fields.iter().map(|field| {
            let dofs = self.dof_range(field);
            dofs.map(|dof| influence.values[dof].abs() * residual.magnitudes[dof])
                .sum()
        });
        let sizes = sizes.collect();
        Ok(Some(Influence {
            state: influence,
            sizes,
        }))
    }

    /// The derivatives of a goal by all unknowns.
    fn gradient(&self, state: &State, goal: &Goal) -> Result<Vec<f64>, Error> {
        let parts = match goal {
            Goal::Integrals(parts) | Goal::Reaction(.., parts) => parts.clone(),
            Goal::Extreme(parts, is_smallest) => self.around_extreme(state, parts, *is_smallest)?,
            Goal::At(position, expr) => {
                let width = 1.5 * self.mean_cell_length();
                let distance = (0..self.mesh.axes())
                    .map(|axis| ((Expr::coordinate(axis) - position[axis]) / width).pow(2.0));
                let weight = (-distance.fold(Expr::from(0.0), |sum, part| sum + part)).exp();
                vec![(Region::Volume, weight * expr)]
            }
        };
        let mut problem = self.with_equations(Vec::new(), Vec::new());
        for (region, expr) in &parts {
            let expr = region.resolve(expr);
            let slots = std::cell::RefCell::new(Vec::new());
            expr.substitute(&|symbol| {
                if let Symbol::Field(slot) = symbol {
                    let mut slots = slots.borrow_mut();
                    if !slots.contains(&slot) && !slot.part.is_rate() {
                        slots.push(slot);
                    }
                }
                None
            });
            for slot in slots.into_inner() {
                problem.terms.push(Term {
                    region: *region,
                    test: slot,
                    coefficient: expr.derivative(Symbol::Field(slot)),
                });
            }
        }
        let kernels = problem.compile_kernels(false)?;
        let result = problem.assemble(&kernels, state, &problem.no_rates(), None);
        Ok(result.values)
    }

    /// Integrals that only depend on the surroundings of an extreme value.
    fn around_extreme(
        &self,
        state: &State,
        parts: &[(Region, Expr)],
        is_smallest: bool,
    ) -> Result<Vec<(Region, Expr)>, Error> {
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for (region, expr) in parts {
            for value in self.nodal_average(state, *region, expr)? {
                low = low.min(value);
                high = high.max(value);
            }
        }
        let range = (high - low).max(f64::MIN_POSITIVE);
        let (extreme, sign) = if is_smallest {
            (low, -1.0)
        } else {
            (high, 1.0)
        };
        let weighted = parts.iter().map(|(region, expr)| {
            let exponent = (expr - extreme) * (sign * SHARPNESS / range);
            // Fields between their nodes may exceed the largest value a little.
            (*region, exponent.min(&5.0.into()).exp())
        });
        Ok(weighted.collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Element, SolveOptions};
    use weakform_mesh::rectangle_mesh;

    /// Heat that flow carries through a rectangle with a source.
    fn heated() -> (Problem, Field) {
        let mesh = rectangle_mesh([0.0; 2], [2.0, 1.0], [8, 4]);
        let left = mesh.boundary("x_min").unwrap();
        let mut problem = Problem::new(mesh);
        let field = problem.add_field("temperature", 1, Element::Quadratic);
        let conductivity = 1.0 + 0.1 * field.value(0);
        for axis in 0..2 {
            let flux = &conductivity * field.derivative(0, axis);
            problem.add_term(Region::Volume, field.derivative_slot(0, axis), flux);
        }
        let carried = 3.0 * field.derivative(0, 0) - Expr::coordinate(1);
        problem.add_term(Region::Volume, field.value_slot(0), carried);
        problem.constrain(field, 0, left, Expr::from(0.0));
        (problem, field)
    }

    #[test]
    fn the_influence_predicts_changes() {
        let (problem, field) = heated();
        let solve = |problem: &Problem| {
            let mut state = problem.zero_state();
            problem.solve(&mut state, &SolveOptions::default()).unwrap();
            state
        };
        let state = solve(&problem);
        let left = problem.mesh().boundary("x_min").unwrap();
        let right = problem.mesh().boundary("x_max").unwrap();
        let square = vec![(Region::Boundary(right), field.value(0).pow(2.0))];
        let goals = [
            Goal::Integrals(square.clone()),
            Goal::Reaction(vec![left], field, 0, Vec::new()),
        ];
        let evaluate = |problem: &Problem, state: &State, goal: usize| {
            if goal == 0 {
                let (region, expr) = &square[0];
                problem.integrate(state, *region, expr, 5).unwrap()
            } else {
                problem.reaction(state, field, 0, left).unwrap()
            }
        };
        // A further source changes the goal by the integral of its product with the influence.
        let strength = 1e-4;
        let (mut changed, _) = heated();
        let source = -strength * Expr::coordinate(0);
        changed.add_term(Region::Volume, field.value_slot(0), source);
        let other = solve(&changed);
        for (index, goal) in goals.iter().enumerate() {
            let influence = problem.influence(&state, goal).unwrap().unwrap();
            let product = strength * Expr::coordinate(0) * field.value(0);
            let predicted = problem
                .integrate(&influence.state, Region::Volume, &product, 5)
                .unwrap();
            // Sources enter the equations with a negative sign.
            let actual = evaluate(&changed, &other, index) - evaluate(&problem, &state, index);
            assert!(
                (predicted / actual - 1.0).abs() < 1e-3,
                "{predicted} {actual}"
            );
            assert!(influence.sizes[0] > 0.0);
        }
    }
}
