use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::operators::{Tensor, add_tensor_flux, divergence, gradient};

/// The derivative of a component of a field along the flow, `u · ∇f`.
pub fn material_rate(problem: &Problem, velocity: Field, field: Field, component: usize) -> Expr {
    sum((0..problem.dimension())
        .map(|axis| velocity.value(axis) * field.derivative(component, axis)))
}

/// Stress in an incompressible fluid.
///
/// The viscosity may depend on the gradient of the velocity.
pub fn flow_stress(
    problem: &Problem,
    velocity: Field,
    pressure: Field,
    viscosity: &Expr,
) -> Tensor {
    let gradient = gradient(problem, velocity);
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let viscous = viscosity * (&gradient[i][j] + &gradient[j][i]);
            if i == j {
                viscous - pressure.value(0)
            } else {
                viscous
            }
        })
    })
}

/// Adds incompressible flow, described by the Navier-Stokes equations.
///
/// The velocity should be quadratic and the pressure linear, which gives a
/// stable discretization. Boundaries without a constraint are open and free of
/// stress. If the velocity is prescribed everywhere, the pressure must be fixed
/// at one point.
pub fn add_incompressible_flow(
    problem: &mut Problem,
    region: Region,
    velocity: Field,
    pressure: Field,
    density: &Expr,
    viscosity: &Expr,
) {
    let stress = flow_stress(problem, velocity, pressure, viscosity);
    add_tensor_flux(problem, region, velocity, &stress);
    for i in 0..problem.dimension() {
        let inertia = density * material_rate(problem, velocity, velocity, i);
        problem.add_term(region, velocity.value_slot(i), inertia);
    }
    let continuity = -divergence(problem, velocity);
    problem.add_term(region, pressure.value_slot(0), continuity);
}

/// Adds the momentum stored by a change of velocity.
pub fn add_momentum_storage(
    problem: &mut Problem,
    region: Region,
    velocity: Field,
    density: &Expr,
) {
    for i in 0..velocity.components() {
        let stored = density * velocity.rate(i);
        problem.add_term(region, velocity.value_slot(i), stored);
    }
}

/// Adds the transport of a scalar quantity with an incompressible flow.
///
/// For a temperature, `capacity` is the density times the specific heat capacity.
pub fn add_advection(
    problem: &mut Problem,
    region: Region,
    velocity: Field,
    scalar: Field,
    capacity: &Expr,
) {
    let transport = capacity * material_rate(problem, velocity, scalar, 0);
    problem.add_term(region, scalar.value_slot(0), transport);
}
