use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::operators::add_flux;

/// Permittivity of vacuum in F/m (CODATA).
pub const VACUUM_PERMITTIVITY: f64 = 8.854_187_818_8e-12;

/// The electric field, minus the gradient of the potential.
pub fn electric_field(problem: &Problem, potential: Field) -> Vec<Expr> {
    (0..problem.dimension())
        .map(|axis| -potential.derivative(0, axis))
        .collect()
}

/// Adds the electrostatic field in a dielectric with the given permittivity.
pub fn add_electrostatics(
    problem: &mut Problem,
    region: Region,
    potential: Field,
    permittivity: &Expr,
) {
    add_conservation(problem, region, potential, permittivity);
}

/// Adds the flow of electric current in a conductor with the given conductivity.
pub fn add_electric_currents(
    problem: &mut Problem,
    region: Region,
    potential: Field,
    conductivity: &Expr,
) {
    add_conservation(problem, region, potential, conductivity);
}

fn add_conservation(problem: &mut Problem, region: Region, potential: Field, factor: &Expr) {
    let flux: Vec<Expr> = (0..problem.dimension())
        .map(|axis| factor * potential.derivative(0, axis))
        .collect();
    add_flux(problem, region, potential, 0, &flux);
}

/// Adds a source to a potential: charge per volume or surface in electrostatics,
/// current per volume or surface for electric currents.
pub fn add_charge(problem: &mut Problem, region: Region, potential: Field, density: &Expr) {
    problem.add_term(region, potential.value_slot(0), -density);
}

/// Heat generated per unit volume by an electric current.
pub fn joule_heating(problem: &Problem, potential: Field, conductivity: &Expr) -> Expr {
    let field = electric_field(problem, potential);
    conductivity * sum(field.iter().map(|e| e.pow(2.0)))
}

/// The electric field that a conductor feels because it moves through a magnetic field.
pub fn motional_field(velocity: &[Expr; 3], flux_density: &[Expr; 3]) -> [Expr; 3] {
    cross(velocity, flux_density)
}

/// The force of a magnetic field on a current, per volume.
///
/// With the heat that the current generates, its work is all that the electric field does.
pub fn lorentz_force(current: &[Expr; 3], flux_density: &[Expr; 3]) -> [Expr; 3] {
    cross(current, flux_density)
}

fn cross(a: &[Expr; 3], b: &[Expr; 3]) -> [Expr; 3] {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &a[j] * &b[k] - &a[k] * &b[j]
    })
}
