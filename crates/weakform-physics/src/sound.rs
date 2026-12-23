//! Sound: small changes of the pressure in a fluid at rest.

use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::motion::Motion;
use crate::operators::add_flux;

/// Adds the propagation of sound, given by a scalar pressure.
///
/// Boundaries without a condition are hard walls.
pub fn add_sound(
    problem: &mut Problem,
    region: Region,
    pressure: Field,
    motion: Motion,
    density: &Expr,
    speed: &Expr,
) {
    let flux: Vec<Expr> = (0..problem.dimension())
        .map(|axis| pressure.derivative(0, axis) / density)
        .collect();
    add_flux(problem, region, pressure, 0, &flux);
    let compressibility = 1.0 / (density * speed.pow(2.0));
    motion.add_inertia(problem, region, pressure, &compressibility);
}

/// Adds a boundary that absorbs sound.
///
/// The impedance is the ratio of pressure and velocity. With that of the fluid,
/// its density times the speed of sound, waves leave without a reflection if they
/// hit the boundary at a right angle.
pub fn add_sound_absorption(
    problem: &mut Problem,
    region: Region,
    pressure: Field,
    impedance: &Expr,
) {
    problem.add_term(region, pressure.value_slot(0), pressure.rate(0) / impedance);
}

/// Adds a vibrating wall with the given acceleration towards the fluid.
pub fn add_sound_source(
    problem: &mut Problem,
    region: Region,
    pressure: Field,
    acceleration: &Expr,
) {
    problem.add_term(region, pressure.value_slot(0), -acceleration);
}

/// Lets sound and a solid act on each other at their interface.
///
/// `side` is the interface as seen from the fluid.
pub fn add_sound_contact(
    problem: &mut Problem,
    side: Region,
    pressure: Field,
    displacement: Field,
    motion_of_solid: Motion,
) {
    let axes = 0..problem.dimension();
    let outward =
        sum(axes.map(|axis| Expr::normal(axis) * motion_of_solid.acceleration(displacement, axis)));
    add_sound_source(problem, side, pressure, &-outward);
    for axis in 0..problem.dimension() {
        let force = pressure.value(0) * Expr::normal(axis);
        problem.add_term(side, displacement.value_slot(axis), -force);
    }
}
