//! Flow with linear elements for all unknowns.
//!
//! Such elements need additional terms, which contain the error of the balance of
//! momentum. They vanish for exact solutions.

use weakform_fem::{Field, Problem, Region, approaching, cell_metric, time_step};
use weakform_symbolic::{Expr, sum};

use crate::flow::{add_incompressible_flow, material_rate};
use crate::operators::divergence;

/// Found for meshes of triangles and tetrahedra, together with the size of the metric.
const DIFFUSION: f64 = 9.0;

/// The time in which transport and diffusion pass a cell, divided by `capacity`.
///
/// Flat cells are passed quickly only in the direction in which they are thin.
fn passing_time(
    problem: &Problem,
    velocity: &[Expr],
    capacity: &Expr,
    diffusivity: &Expr,
    is_transient: bool,
) -> Expr {
    let axes = 0..problem.dimension();
    let pairs = axes.clone().flat_map(|i| axes.clone().map(move |j| (i, j)));
    let along = sum(pairs
        .clone()
        .map(|(i, j)| &velocity[i] * cell_metric(i, j) * &velocity[j]));
    let size = sum(pairs.map(|(i, j)| cell_metric(i, j).pow(2.0)));
    let transport = capacity.pow(2.0) * along;
    // Short steps are only stable with this. If nothing depends on time, there are such
    // steps only on the way to the solution.
    let has_steps = if is_transient {
        Expr::constant(1.0)
    } else {
        approaching()
    };
    let step = has_steps * (2.0 * capacity / time_step()).pow(2.0);
    let diffusion = DIFFUSION * diffusivity.pow(2.0) * size;
    (transport + diffusion + step).pow(-0.5)
}

/// Incompressible flow whose velocity and pressure are both linear in each cell.
///
/// It has far fewer couplings than one with a quadratic velocity, which matters most for
/// large volumes, but needs smaller cells for the same accuracy.
pub struct LinearFlow {
    velocity: Field,
    pressure: Field,
    density: Expr,
    time: Expr,
}

impl LinearFlow {
    /// Adds the flow. `is_transient` is whether it changes in time. Forces per volume must be added with [`LinearFlow::add_force`].
    pub fn add(
        problem: &mut Problem,
        region: Region,
        velocity: Field,
        pressure: Field,
        density: &Expr,
        viscosity: &Expr,
        is_transient: bool,
    ) -> Self {
        let components: Vec<Expr> = (0..problem.dimension())
            .map(|i| velocity.value(i))
            .collect();
        let flow = LinearFlow {
            velocity,
            pressure,
            density: density.clone(),
            time: passing_time(problem, &components, density, viscosity, is_transient),
        };
        add_incompressible_flow(problem, region, velocity, pressure, density, viscosity);
        let excess: Vec<Expr> = (0..problem.dimension())
            .map(|i| {
                let rate = velocity.rate(i) + material_rate(problem, velocity, velocity, i);
                density * rate + pressure.derivative(0, i)
            })
            .collect();
        flow.add_excess(problem, region, &excess);
        // Without this, too much fluid is lost where the flow is fast.
        let size = sum((0..problem.dimension()).map(|i| cell_metric(i, i)));
        let loss = divergence(problem, velocity) / (size * &flow.time);
        for i in 0..problem.dimension() {
            problem.add_term(region, velocity.derivative_slot(i, i), loss.clone());
        }
        flow
    }

    pub fn velocity(&self) -> Field {
        self.velocity
    }

    /// Adds a force per volume.
    pub fn add_force(&self, problem: &mut Problem, region: Region, force: &[Expr]) {
        crate::elasticity::add_force(problem, region, self.velocity, force);
        let excess: Vec<Expr> = force.iter().map(|force| -force).collect();
        self.add_excess(problem, region, &excess);
    }

    /// Adds the terms that belong to a part of the balance of momentum.
    fn add_excess(&self, problem: &mut Problem, region: Region, excess: &[Expr]) {
        for (i, excess) in excess.iter().enumerate() {
            let change = &self.time * excess;
            for axis in 0..problem.dimension() {
                let along = &self.density * self.velocity.value(axis);
                let slot = self.velocity.derivative_slot(i, axis);
                problem.add_term(region, slot, along * &change);
            }
            problem.add_term(region, self.pressure.derivative_slot(0, i), -change);
        }
    }
}

/// Keeps a linear field that a flow carries along from oscillating.
///
/// `excess` is a part of its balance, without the diffusion: what it stores and what the
/// flow carries away, minus the sources. The parts can be added one by one. `capacity` is
/// the factor in front of the transport and `diffusivity` that of the diffusion.
/// `is_transient` is whether anything changes in time.
pub fn add_streamline_stabilization(
    problem: &mut Problem,
    region: Region,
    velocity: &[Expr],
    field: Field,
    (capacity, diffusivity): (&Expr, &Expr),
    excess: &Expr,
    is_transient: bool,
) {
    let change = passing_time(problem, velocity, capacity, diffusivity, is_transient) * excess;
    for (axis, along) in velocity.iter().enumerate() {
        let slot = field.derivative_slot(0, axis);
        problem.add_term(region, slot, capacity * along * &change);
    }
}
