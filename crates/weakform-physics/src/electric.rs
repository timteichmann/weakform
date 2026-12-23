use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::operators::add_flux;

/// Permittivity of vacuum in F/m.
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

/// Adds the displacement current of a changing electric field to a conductor.
pub fn add_displacement_current(
    problem: &mut Problem,
    region: Region,
    potential: Field,
    potential_rate: Field,
    permittivity: &Expr,
) {
    // The rate is a separate field because rates of derivatives are not available.
    problem.add_term(
        region,
        potential_rate.value_slot(0),
        potential_rate.value(0) - potential.rate(0),
    );
    let flux: Vec<Expr> = (0..problem.dimension())
        .map(|axis| permittivity * potential_rate.derivative(0, axis))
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
