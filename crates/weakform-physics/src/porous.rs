//! Slow flow through the pores of soil, rock, filters and similar materials.

use weakform_fem::{Coordinates, Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::operators::add_flux;

/// The volume that flows through a unit area per time, following Darcy's law.
///
/// `mobility` is the permeability divided by the viscosity, and `weight` the
/// force of gravity on the fluid per volume.
pub fn seepage_velocity(
    problem: &Problem,
    pressure: Field,
    mobility: &Expr,
    weight: &[Expr],
) -> Vec<Expr> {
    (0..problem.dimension())
        .map(|axis| match weight.get(axis) {
            Some(weight) => mobility * (weight - pressure.derivative(0, axis)),
            None => -mobility * pressure.derivative(0, axis),
        })
        .collect()
}

/// Adds the balance of the fluid volume in the pores, or that of its mass if `velocity` is
/// multiplied by the density.
pub fn add_porous_flow(problem: &mut Problem, region: Region, pressure: Field, velocity: &[Expr]) {
    let flux: Vec<Expr> = velocity.iter().map(|v| -v).collect();
    add_flux(problem, region, pressure, 0, &flux);
}

/// Adds the fluid that a solid soaks up when it expands.
///
/// `coefficient` is the one of Biot, which is close to 1 for soft materials.
pub fn add_consolidation(
    problem: &mut Problem,
    region: Region,
    pressure: Field,
    displacement: Field,
    coefficient: &Expr,
) {
    let dimension = problem.dimension();
    let mut expansion = sum((0..dimension).map(|i| displacement.derivative_rate(i, i)));
    if problem.coordinates() == Coordinates::Axisymmetric {
        expansion = expansion + displacement.rate(0) / Expr::coordinate(0);
    }
    problem.add_term(region, pressure.value_slot(0), coefficient * expansion);
}

/// Lets a free flow enter a porous material and leave it. Returns the force on the material
/// per area.
///
/// `side` is the boundary seen from the free flow. `resistance` is the viscosity
/// divided by the square root of the permeability, the friction that Beavers and
/// Joseph found for flow along the surface of a porous material, in the form of Saffman and with a
/// coefficient of 1. `density` is 1 unless the balance in the pores is that of the mass. `motion`
/// is the velocity of the material.
pub fn add_seepage_contact(
    problem: &mut Problem,
    side: Region,
    (velocity, pore_pressure): (Field, Field),
    motion: &[Expr],
    resistance: &Expr,
    density: &Expr,
) -> Vec<Expr> {
    let dimension = problem.dimension();
    let relative = |i: usize| velocity.value(i) - &motion[i];
    let through = sum((0..dimension).map(|i| relative(i) * Expr::normal(i)));
    let force: Vec<Expr> = (0..dimension)
        .map(|i| {
            let along = relative(i) - &through * Expr::normal(i);
            pore_pressure.value(0) * Expr::normal(i) + resistance * along
        })
        .collect();
    for (i, force) in force.iter().enumerate() {
        problem.add_term(side, velocity.value_slot(i), force.clone());
    }
    problem.add_term(side, pore_pressure.value_slot(0), -through * density);
    force
}
