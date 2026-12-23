use weakform_fem::{DomainId, Field, Problem, Region, cell_size};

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
    velocity: &[Expr],
    scalar: Field,
    capacity: &Expr,
) {
    let along = velocity.iter().enumerate();
    let change = sum(along.map(|(axis, v)| v * scalar.derivative(0, axis)));
    problem.add_term(region, scalar.value_slot(0), capacity * change);
}

/// Keeps a field that a flow carries along from oscillating.
///
/// This is needed where a cell is too large for diffusion to smooth the field
/// within it. The added term penalizes kinks between cells. It vanishes for smooth
/// solutions, so the results are as accurate as without it.
///
/// `capacity` is the factor in front of the transport: the density for the
/// velocity itself, and the density times the heat capacity for a temperature.
pub fn add_transport_stabilization(
    problem: &mut Problem,
    domain: DomainId,
    velocity: &[Expr],
    field: Field,
    capacity: &Expr,
) {
    // Found by experiments; five times more or less has little effect.
    const STRENGTH: f64 = 0.02;
    let dimension = problem.dimension();
    let through = sum((0..dimension).map(|axis| &velocity[axis] * Expr::normal(axis)));
    let factor = STRENGTH * cell_size().pow(2.0) * capacity * through.abs();
    for component in 0..field.components() {
        let kink = sum((0..dimension).map(|axis| {
            let inside = field.derivative(component, axis);
            (inside - field.neighbor_derivative(component, axis)) * Expr::normal(axis)
        }));
        for axis in 0..dimension {
            let term = &factor * &kink * Expr::normal(axis);
            let slot = field.derivative_slot(component, axis);
            problem.add_term(Region::InnerFacetsOf(domain), slot, term);
        }
    }
}

/// A flow around the axis of an axisymmetric problem.
#[derive(Clone, Copy, Debug)]
pub struct Swirl {
    /// The velocity around the axis, a scalar field with the element of the velocity.
    pub field: Field,
}

impl Swirl {
    /// How fast circles around the axis slide on each other, along both axes.
    pub fn slopes(&self) -> [Expr; 2] {
        let rigid = self.field.value(0) / Expr::coordinate(0);
        [
            self.field.derivative(0, 0) - rigid,
            self.field.derivative(0, 1),
        ]
    }

    /// Adds the balance of momentum around the axis, and the force outwards that acts on
    /// the rest of the flow.
    pub fn add(
        &self,
        problem: &mut Problem,
        region: Region,
        velocity: Field,
        density: &Expr,
        viscosity: &Expr,
    ) {
        let radius = Expr::coordinate(0);
        let [across, along] = self.slopes().map(|slope| viscosity * slope);
        let test = self.field.value_slot(0);
        problem.add_term(region, test, -&across / &radius);
        problem.add_term(region, self.field.derivative_slot(0, 0), across);
        problem.add_term(region, self.field.derivative_slot(0, 1), along);
        let value = self.field.value(0);
        // Fluid that moves inwards turns faster.
        let inertia = self.field.rate(0)
            + material_rate(problem, velocity, self.field, 0)
            + velocity.value(0) * &value / &radius;
        problem.add_term(region, test, density * inertia);
        let outwards = density * value.pow(2.0) / radius;
        problem.add_term(region, velocity.value_slot(0), -outwards);
    }
}
