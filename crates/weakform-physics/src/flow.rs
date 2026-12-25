use weakform_fem::{DomainId, Field, Problem, Region, approaching, cell_size, delayed, time_step};

use weakform_symbolic::{Expr, sum};

use crate::operators::{Tensor, add_tensor_flux, divergence, gradient};
use crate::stabilized::{LinearFlow, delayed_relative};
use crate::volumes::{TINY, VolumeFlow};

/// The derivative of a component of a field along the flow, `u · ∇f`.
pub fn material_rate(problem: &Problem, velocity: Field, field: Field, component: usize) -> Expr {
    sum((0..problem.dimension())
        .map(|axis| velocity.value(axis) * field.derivative(component, axis)))
}

/// The change of a component of the velocity along the flow itself.
///
/// On the way to a stationary solution, the flow at the beginning of a step carries it.
pub(crate) fn own_transport(problem: &Problem, velocity: Field, component: usize) -> Expr {
    let along = (0..problem.dimension())
        .map(|axis| delayed(&velocity.value(axis)) * velocity.derivative(component, axis));
    sum(along) + restraint(problem, velocity, component)
}

/// Keeps steps towards a stationary solution from going too far, by an own method.
///
/// A flow that is carried along by its own former velocity overshoots where it slows down
/// or speeds up within a short distance. The part that this leaves out is `R = δu · ∇u`. With
/// its size along the flow as a resistance to changes, errors shrink by `(|R| - R) / (A + |R|)`
/// in each step, where `A` contains everything else.
pub(crate) fn restraint(problem: &Problem, velocity: Field, component: usize) -> Expr {
    let axes = 0..problem.dimension();
    let square = sum(axes.clone().map(|axis| velocity.value(axis).pow(2.0)));
    let changes = (axes.clone()).map(|i| material_rate(problem, velocity, velocity, i).pow(2.0));
    let rate = ((sum(changes) + TINY) / (square + TINY)).sqrt();
    let change = time_step() * velocity.rate(component);
    approaching() * delayed(&rate) * change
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
/// stable discretization. Boundaries without a constraint are open and free of stress. If the
/// velocity is prescribed everywhere, the pressure must be fixed at one point.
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
        let inertia = density * own_transport(problem, velocity, i);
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
/// solutions, so the results are as accurate as without it. Its strength was chosen by own
/// experiments.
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

/// The gradient of a velocity, which includes that around the axis if there is a `swirl`.
pub(crate) fn flow_gradient(problem: &Problem, velocity: Field, swirl: Option<Field>) -> Tensor {
    let mut gradient = gradient(problem, velocity);
    if let Some(swirl) = swirl {
        gradient[2][0] = swirl.derivative(0, 0);
        gradient[2][1] = swirl.derivative(0, 1);
        gradient[0][2] = -swirl.value(0) / Expr::coordinate(0);
    }
    gradient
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
        method: FlowMethod<'_>,
        (density, viscosity): (&Expr, &Expr),
    ) {
        let radius = Expr::coordinate(0);
        let [across, along] = self.slopes().map(|slope| viscosity * slope);
        let test = self.field.value_slot(0);
        problem.add_term(region, test, -&across / &radius);
        problem.add_term(region, self.field.derivative_slot(0, 0), across);
        problem.add_term(region, self.field.derivative_slot(0, 1), along);
        let value = self.field.value(0);
        // Fluid that moves inwards turns faster. With the same factor from the beginning of
        // a step towards a stationary solution, this and the force outwards only exchange
        // energy, so that such steps are stable whatever their length.
        let exchange = density * delayed(&value) / radius;
        let turning = &exchange * velocity.value(0);
        problem.add_term(region, test, turning.clone());
        let outwards = exchange * &value;
        let along = (0..problem.dimension())
            .map(|axis| delayed(&velocity.value(axis)) * self.field.derivative(0, axis));
        let transport = density * sum(along);
        let storage = density * self.field.rate(0);
        match method {
            FlowMethod::Quadratic => {
                problem.add_term(region, velocity.value_slot(0), -outwards);
                problem.add_term(region, test, transport + storage);
            }
            FlowMethod::Linear(flow) => {
                flow.add_force(problem, region, &[outwards, 0.0.into()]);
                let excess = transport + storage;
                problem.add_term(region, test, excess.clone());
                let excess = excess + turning;
                flow.stabilize(problem, region, self.field, (density, viscosity), &excess);
            }
            FlowMethod::Volumes(flow) => {
                flow.add_force(problem, region, &[outwards, 0.0.into()]);
                let excess = transport + storage;
                problem.add_term(region, test, excess.clone());
                let excess = excess + turning;
                flow.stabilize(problem, region, self.field, (density, viscosity), &excess);
            }
        }
    }
}

/// Lets fluid from still surroundings enter through an opening.
///
/// Outside, it speeds up on its way to the opening, so that its pressure there is lower
/// by `½ρu²`. With the outer pressure instead, entering fluid would bring along energy from
/// nowhere, and could speed up without a limit. Where fluid leaves, there is no effect.
///
/// `velocity` has the component around the axis last if there is one, and `motion` is the
/// velocity of the mesh, or empty.
pub fn add_opening(
    problem: &mut Problem,
    side: Region,
    velocity: &[(Field, usize)],
    motion: &[Expr],
    density: &Expr,
) {
    let values: Vec<Expr> = (velocity.iter())
        .map(|(field, component)| field.value(*component))
        .collect();
    let seen = delayed_relative(&values[..problem.dimension()], motion);
    let through = sum((seen.iter().enumerate()).map(|(axis, value)| value * Expr::normal(axis)));
    let entering = (-through).max(&Expr::constant(0.0));
    let factor = 0.5 * density * entering;
    for ((field, component), value) in velocity.iter().zip(values) {
        problem.add_term(side, field.value_slot(*component), &factor * value);
    }
}

/// How a flow is described.
#[derive(Clone, Copy)]
pub enum FlowMethod<'a> {
    /// By elements with a quadratic velocity.
    Quadratic,
    /// By elements with a linear velocity.
    Linear(&'a LinearFlow),
    /// By control volumes.
    Volumes(&'a VolumeFlow),
}
