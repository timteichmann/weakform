//! What passes through a body from one boundary to others.

use weakform_mesh::BoundaryId;
use weakform_symbolic::Expr;

use crate::{Error, Field, Problem, Region, SolveOptions, State};

/// A flux that nothing adds to within a body, such as that of charge.
#[derive(Clone)]
pub struct Passage {
    /// A linear field that exists where the flux does. Its values do not matter.
    pub field: Field,
    /// Terms of equations for the values of the field or, with an axis, its derivatives, which
    /// balance the flux.
    pub terms: Vec<(Region, Option<usize>, Expr)>,
    /// Tells roughly where the flux finds its way.
    pub conductivities: Vec<(Region, Expr)>,
}

impl Passage {
    /// What enters through some boundaries and leaves through the others.
    ///
    /// Any function that is one at the former and zero at the latter gives the same, as the
    /// flux is balanced everywhere. Here it only changes where little is conducted, so that
    /// rounding errors of large fluxes that cancel do not matter.
    pub fn evaluate(
        &self,
        problem: &Problem,
        state: &State,
        inside: &[BoundaryId],
        others: &[BoundaryId],
    ) -> Result<f64, Error> {
        let mut balance = problem.with_equations(Vec::new(), Vec::new());
        for (region, axis, flux) in &self.terms {
            let slot = match axis {
                Some(axis) => self.field.derivative_slot(0, *axis),
                None => self.field.value_slot(0),
            };
            balance.add_term(*region, slot, flux.clone());
        }
        let mut problem = balance.with_equations(Vec::new(), Vec::new());
        let (weight, offset) = problem.add_twin(self.field);
        for (region, conductivity) in &self.conductivities {
            for axis in 0..problem.dimension() {
                let flux = conductivity * weight.derivative(0, axis);
                problem.add_term(*region, weight.derivative_slot(0, axis), flux);
            }
        }
        for (boundaries, value) in [(inside, 1.0), (others, 0.0)] {
            for &boundary in boundaries {
                problem.constrain(weight, 0, boundary, value);
            }
        }
        let mut weights = state.clone();
        weights.values.resize(problem.dof_count(), 0.0);
        weights.rates.resize(problem.dof_count(), 0.0);
        // The problem is linear, and any weights would do.
        let options = SolveOptions {
            tolerance: 1e-6,
            ..SolveOptions::default()
        };
        problem.solve(&mut weights, &options)?;

        let kernels = balance.compile_kernels(false)?;
        let rates = balance.no_rates();
        let sums = balance.assemble(&kernels, state, &rates, None).values;
        let own = balance.data(self.field);
        let own = balance.dof_range(own);
        let pairs = sums[own].iter().zip(&weights.values[offset..]);
        Ok(pairs.map(|(sum, weight)| sum * weight).sum())
    }
}
