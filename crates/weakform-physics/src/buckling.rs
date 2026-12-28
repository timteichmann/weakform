//! Loads at which a structure buckles.

use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, Slot, Symbol, sum};

use crate::operators::{Tensor, add_tensor_flux, gradient};

/// The time derivative of a combination of the derivatives of fields.
pub fn linear_rate(value: &Expr) -> Expr {
    value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => {
            let part = slot.part.to_rate()?;
            Some(Expr::symbol(Symbol::Field(Slot { part, ..slot })))
        }
        _ => None,
    })
}

/// Adds the forces that a stress exerts on a body when parts of it turn.
///
/// They contain the rate of the displacement, so they vanish in a stationary solution. The
/// eigenvalues around it are the factors for all loads at which the body buckles.
pub fn add_buckling(problem: &mut Problem, region: Region, displacement: Field, stress: &Tensor) {
    let slopes = gradient(problem, displacement);
    let flux = std::array::from_fn(|i| {
        std::array::from_fn(|j| -sum((0..3).map(|k| linear_rate(&slopes[i][k]) * &stress[k][j])))
    });
    add_tensor_flux(problem, region, displacement, &flux);
}
