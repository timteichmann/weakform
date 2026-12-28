//! Continues a field through curves that belong together after a rotation.

use weakform_fem::{DomainId, Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::contact::other_side;

/// Two curves of which the places belong together, see [`Problem::add_turning`].
#[derive(Clone, Debug)]
pub struct Joint {
    /// The number for [`Region::Meeting`].
    pub index: usize,
    /// The domains on both sides.
    pub domains: [DomainId; 2],
    /// Whether the field has the opposite sign on the other side.
    pub is_opposite: bool,
}

/// Continues a scalar field and its flux through a joint.
///
/// The equation of the field contains the product of `flux` with the gradient of the test
/// function, and the flux grows with the gradient of the field by about the `coefficient`.
/// Like in a discontinuous Galerkin method, the flux is the mean of both sides, corrected in
/// proportion to the jump that remains.
pub fn add_joint(
    problem: &mut Problem,
    joint: &Joint,
    field: Field,
    flux: &[Expr],
    coefficient: &Expr,
) {
    /// Correction of the flux, compared to the coefficient per size of the cells. Smaller
    /// values than about 4 are unstable for quadratic elements.
    const STRENGTH: f64 = 20.0;
    let sign = if joint.is_opposite { -1.0 } else { 1.0 };
    for (side, other) in [(0, joint.domains[1]), (1, joint.domains[0])] {
        let region = Region::Meeting(joint.index, side);
        let beyond = |expr: &Expr| {
            other_side(expr, other).substitute(&|symbol| match symbol {
                Symbol::Coordinate(axis) => {
                    Some(Expr::coordinate(axis) + Expr::symbol(Symbol::Offset(axis)))
                }
                _ => None,
            })
        };
        let through = flux.iter().enumerate();
        let outwards = sum(through
            .clone()
            .map(|(axis, value)| value * Expr::normal(axis)));
        let inwards =
            sum(through
                .map(|(axis, value)| beyond(value) * Expr::symbol(Symbol::SecondNormal(axis))));
        let jump = field.value(0) - sign * field.neighbor(0);
        let mean = 0.5 * (coefficient + beyond(coefficient));
        let passing = 0.5 * (outwards - sign * inwards) - STRENGTH * mean / cell_size() * &jump;
        problem.add_term(region, field.value_slot(0), -passing);
        // Keeps the equations symmetric.
        for axis in 0..flux.len() {
            let term = -0.5 * coefficient * Expr::normal(axis) * &jump;
            problem.add_term(region, field.derivative_slot(0, axis), term);
        }
    }
}
