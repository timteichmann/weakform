//! Forces of electric and magnetic fields on matter.

use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::operators::{Tensor, add_tensor_flux};

/// The stress of an electric field with its displacement, or of a magnetic field
/// with its flux density, after Maxwell.
///
/// Its divergence is the force per volume. That on a body follows from the stress
/// around it, whatever the body consists of.
pub fn field_stress(strength: &[Expr], density: &[Expr]) -> Tensor {
    let component = |vector: &[Expr], i: usize| vector.get(i).cloned().unwrap_or(0.0.into());
    let energy = 0.5 * sum(strength.iter().zip(density).map(|(e, d)| e * d));
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let product = component(strength, i) * component(density, j);
            if i == j { product - &energy } else { product }
        })
    })
}

/// Lets the forces of a field act on a solid through its volume.
///
/// This leaves out the stress outside of the solid, see [`add_outer_field_forces`].
pub fn add_field_forces(
    problem: &mut Problem,
    region: Region,
    displacement: Field,
    stress: &Tensor,
) {
    add_tensor_flux(problem, region, displacement, stress);
}

/// Adds the pull of a field on the surface of a solid.
///
/// `side` is the surface as seen from outside, and `stress` that of the field there.
pub fn add_outer_field_forces(
    problem: &mut Problem,
    side: Region,
    displacement: Field,
    stress: &Tensor,
) {
    let dimension = problem.dimension();
    for (i, row) in stress.iter().enumerate().take(dimension) {
        let pull = sum((0..dimension).map(|j| &row[j] * Expr::normal(j)));
        problem.add_term(side, displacement.value_slot(i), pull);
    }
}
