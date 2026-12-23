use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::Expr;

use crate::operators::{add_flux, add_source, add_storage};

/// Adds heat conduction with an isotropic conductivity.
pub fn add_heat_conduction(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    conductivity: &Expr,
) {
    let flux: Vec<Expr> = (0..problem.dimension())
        .map(|axis| conductivity * temperature.derivative(0, axis))
        .collect();
    add_flux(problem, region, temperature, 0, &flux);
}

/// Adds the heat stored by a change of temperature.
///
/// `heat_capacity` is the density times the specific heat capacity.
pub fn add_heat_storage(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    heat_capacity: &Expr,
) {
    add_storage(problem, region, temperature, heat_capacity);
}

/// Adds heat generated per unit volume, or flowing in per unit area of a boundary.
pub fn add_heat_source(problem: &mut Problem, region: Region, temperature: Field, power: &Expr) {
    add_source(problem, region, temperature, power);
}

/// Adds heat exchange of a boundary with surroundings at a given temperature.
pub fn add_convection(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    coefficient: &Expr,
    ambient: &Expr,
) {
    let inflow = coefficient * (ambient - temperature.value(0));
    add_heat_source(problem, region, temperature, &inflow);
}

/// Stefan-Boltzmann constant in W/(m² K⁴).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Adds thermal radiation between a boundary and distant surroundings.
///
/// Temperatures must be absolute.
pub fn add_radiation(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    emissivity: &Expr,
    ambient: &Expr,
) {
    let difference = ambient.pow(4.0) - temperature.value(0).pow(4.0);
    let inflow = STEFAN_BOLTZMANN * emissivity * difference;
    add_heat_source(problem, region, temperature, &inflow);
}
