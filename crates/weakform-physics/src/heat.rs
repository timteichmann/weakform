use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::Expr;

/// Adds stationary heat conduction with an isotropic conductivity.
pub fn add_heat_conduction(problem: &mut Problem, temperature: Field, conductivity: &Expr) {
    for axis in 0..3 {
        problem.add_term(
            Region::Volume,
            temperature.derivative_slot(0, axis),
            conductivity * temperature.derivative(0, axis),
        );
    }
}

/// Adds heat generated per unit volume.
pub fn add_heat_source(problem: &mut Problem, temperature: Field, power_density: &Expr) {
    problem.add_term(Region::Volume, temperature.value_slot(0), -power_density);
}

/// Adds heat flowing into the body per unit area of `region`.
pub fn add_heat_flux(problem: &mut Problem, temperature: Field, region: Region, inflow: &Expr) {
    problem.add_term(region, temperature.value_slot(0), -inflow);
}

/// Adds heat exchange with surroundings at a given temperature.
pub fn add_convection(
    problem: &mut Problem,
    temperature: Field,
    region: Region,
    coefficient: &Expr,
    ambient: &Expr,
) {
    let inflow = coefficient * (ambient - temperature.value(0));
    add_heat_flux(problem, temperature, region, &inflow);
}
