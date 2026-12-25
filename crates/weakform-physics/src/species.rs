//! Dissolved substances that spread by diffusion and move in electric fields.

use weakform_fem::{Field, Problem};
use weakform_symbolic::Expr;

/// Charge of a mole of electrons in C/mol (CODATA).
pub const FARADAY: f64 = 96_485.332_12;

/// Gas constant in J/(mol K) (CODATA).
pub const GAS_CONSTANT: f64 = 8.314_462_618;

/// The amount that diffusion moves through a unit area per time.
pub fn diffusive_flux(problem: &Problem, concentration: Field, diffusivity: &Expr) -> Vec<Expr> {
    (0..problem.dimension())
        .map(|axis| -diffusivity * concentration.derivative(0, axis))
        .collect()
}

/// The amount of ions that an electric field moves through a unit area per time.
///
/// `charge` is the number of elementary charges. The mobility follows from the
/// diffusivity by the relation of Nernst and Einstein.
pub fn migration_flux(
    concentration: Field,
    diffusivity: &Expr,
    charge: &Expr,
    temperature: &Expr,
    electric_field: &[Expr],
) -> Vec<Expr> {
    let factor = diffusivity * charge * FARADAY / (GAS_CONSTANT * temperature);
    electric_field
        .iter()
        .map(|field| &factor * concentration.value(0) * field)
        .collect()
}
