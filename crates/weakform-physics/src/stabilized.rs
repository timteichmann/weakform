//! Flow with linear elements for all unknowns.
//!
//! Such elements need additional terms, which contain the error of the balance of
//! momentum. They vanish for exact solutions.

use weakform_fem::{
    Coordinates, Field, Problem, Region, approaching, cell_metric, delayed, time_step,
};
use weakform_symbolic::{Expr, sum};

use crate::flow::{add_incompressible_flow, own_transport};
use crate::operators::divergence;
use crate::volumes::TINY;

/// Found by own experiments for meshes of triangles and tetrahedra, together with the size of
/// the metric.
const DIFFUSION: f64 = 9.0;

/// How long transport and diffusion take to pass a cell, divided by `capacity`.
pub(crate) struct Passing {
    pub time: Expr,
    /// The same for a flow in the direction in which the cell is thinnest.
    shortest_time: Expr,
    /// One divided by the same without the length of the time steps, on the way to a
    /// stationary solution with the values at the beginning of a step.
    speed: Expr,
}

impl Passing {
    /// Flat cells are passed quickly only in the direction in which they are thin.
    ///
    /// `velocity` is already [`delayed`].
    pub fn new(
        problem: &Problem,
        velocity: &[Expr],
        capacity: &Expr,
        diffusivity: &Expr,
        is_transient: bool,
    ) -> Self {
        let [capacity, diffusivity] = [capacity, diffusivity].map(delayed);
        let axes = 0..problem.dimension();
        let pairs = axes.clone().flat_map(|i| axes.clone().map(move |j| (i, j)));
        let along = sum(pairs
            .clone()
            .map(|(i, j)| &velocity[i] * cell_metric(i, j) * &velocity[j]));
        let across = squared(velocity) * sum((0..problem.dimension()).map(|i| cell_metric(i, i)));
        let size = sum(pairs.map(|(i, j)| cell_metric(i, j).pow(2.0)));
        let diffusion = DIFFUSION * diffusivity.pow(2.0) * size;
        let [square, largest] =
            [along, across].map(|transport| capacity.pow(2.0) * transport + &diffusion);
        let speed = square.sqrt();
        // Short steps are only stable with their length. If nothing depends on time, there
        // are such steps only on the way to the solution, together with the delay.
        let inertia = if is_transient {
            capacity
        } else {
            approaching() * (capacity + &speed)
        };
        let step = (2.0 * inertia / time_step()).pow(2.0);
        Passing {
            time: (square + &step).pow(-0.5),
            shortest_time: (largest + step).pow(-0.5),
            speed,
        }
    }

    /// What slows down changes on the way to a stationary solution, where cells are small.
    ///
    /// With this, the length of a step is about the number of cells that the flow passes in
    /// it, everywhere at once. Small cells would need very short steps otherwise. The method
    /// is known as pseudo-transient continuation, the choice of the local steps is an own one.
    pub fn delay(&self, rate: &Expr) -> Expr {
        approaching() * rate * &self.speed
    }
}

/// The square of the magnitude.
fn squared(vector: &[Expr]) -> Expr {
    sum(vector.iter().map(|component| component.pow(2.0)))
}

/// What keeps a linear velocity and pressure from oscillating.
///
/// It acts along the flow and on the gradient of the pressure, in proportion to the error of
/// the balance of momentum.
pub(crate) struct Damping {
    velocity: Field,
    pressure: Field,
    density: Expr,
    pub passing: Passing,
    /// The velocity compared to that of the mesh. On the way to a stationary solution, it is
    /// that at the beginning of the step.
    along: Vec<Expr>,
    /// Velocity of the mesh, or empty if it does not move.
    motion: Vec<Expr>,
    is_transient: bool,
}

impl Damping {
    /// `motion` is the velocity of the mesh, or empty if it does not move. `is_transient` and
    /// `depends_on_steps` are whether the flow and the damping change with the time steps.
    pub fn new(
        problem: &Problem,
        (velocity, pressure, motion): (Field, Field, &[Expr]),
        (density, viscosity): (&Expr, &Expr),
        (is_transient, depends_on_steps): (bool, bool),
    ) -> Self {
        let components = (0..problem.dimension()).map(|i| velocity.value(i));
        let components: Vec<Expr> = components.collect();
        let along = delayed_relative(&components, motion);
        Damping {
            velocity,
            pressure,
            density: density.clone(),
            passing: Passing::new(problem, &along, density, viscosity, depends_on_steps),
            along,
            motion: motion.to_vec(),
            is_transient,
        }
    }

    /// Adds the terms for a flow without forces.
    pub fn add_flow(&self, problem: &mut Problem, region: Region) {
        let excess = self.excess(problem);
        self.add(problem, region, &excess);
        // Without this, fluid can be lost where the flow is fast.
        self.resist(problem, region, &divergence(problem, self.velocity));
    }

    /// Adds what the flow has to grow, as volume per volume and time.
    pub fn add_growth(&self, problem: &mut Problem, region: Region, growth: &Expr) {
        self.resist(problem, region, &-growth);
    }

    /// Resists a wrong divergence of the velocity.
    fn resist(&self, problem: &mut Problem, region: Region, divergence: &Expr) {
        /// More takes energy from a flow around a bend, while no less fluid is lost. Found for
        /// a cylinder with flat cells and a channel with a narrow place.
        const RESISTANCE: f64 = 0.1;
        let size = sum((0..problem.dimension()).map(|i| cell_metric(i, i)));
        let loss = RESISTANCE * divergence / (size * &self.passing.time);
        for i in 0..problem.dimension() {
            problem.add_term(region, self.velocity.derivative_slot(i, i), loss.clone());
        }
        if problem.coordinates() == Coordinates::Axisymmetric {
            let hoop = loss / Expr::coordinate(0);
            problem.add_term(region, self.velocity.value_slot(0), hoop);
        }
    }

    /// Adds a force per volume.
    pub fn add_force(&self, problem: &mut Problem, region: Region, force: &[Expr]) {
        crate::elasticity::add_force(problem, region, self.velocity, force);
        let excess: Vec<Expr> = force.iter().map(|force| -force).collect();
        self.add(problem, region, &excess);
    }

    /// Keeps a linear field that the flow carries along from oscillating, like
    /// [`add_streamline_stabilization`].
    pub fn stabilize(
        &self,
        problem: &mut Problem,
        region: Region,
        field: Field,
        factors: (&Expr, &Expr),
        excess: &Expr,
    ) {
        let axes = 0..problem.dimension();
        let velocity: Vec<Expr> = axes.map(|i| self.velocity.value(i)).collect();
        let velocity = (&velocity[..], &self.motion[..]);
        let transient = self.is_transient;
        add_streamline_stabilization(problem, region, velocity, field, factors, excess, transient);
    }

    /// The balance of momentum without viscous stresses and forces.
    fn excess(&self, problem: &Problem) -> Vec<Expr> {
        let excess = |i: usize| {
            let rate = self.velocity.rate(i);
            let transport = own_transport(problem, self.velocity, i);
            let delay = self.passing.delay(&rate);
            &self.density * (rate + transport) + delay + self.pressure.derivative(0, i)
        };
        (0..problem.dimension()).map(excess).collect()
    }

    /// Adds the damping that belongs to a part of the balance of momentum.
    ///
    /// The error along the flow acts for as long as the flow stays in a cell. That across it
    /// only acts for the time to pass the cell where it is thinnest. Otherwise, fluid would leak
    /// through flat cells along bent walls, and take energy from the flow around them.
    fn add(&self, problem: &mut Problem, region: Region, excess: &[Expr]) {
        let Passing {
            time,
            shortest_time,
            ..
        } = &self.passing;
        let work = sum(self.along.iter().zip(excess).map(|(u, excess)| u * excess));
        let forward = (time - shortest_time) * work / (squared(&self.along) + TINY);
        for (i, excess) in excess.iter().enumerate() {
            let change = shortest_time * excess + &forward * &self.along[i];
            for (axis, along) in self.along.iter().enumerate() {
                let slot = self.velocity.derivative_slot(i, axis);
                problem.add_term(region, slot, &self.density * along * &change);
            }
            problem.add_term(region, self.pressure.derivative_slot(0, i), -change);
        }
    }
}

/// Incompressible flow whose velocity and pressure are both linear in each cell.
///
/// It has far fewer couplings than one with a quadratic velocity, which matters most for
/// large volumes, but needs smaller cells for the same accuracy.
pub struct LinearFlow {
    velocity: Field,
    damping: Damping,
}

impl LinearFlow {
    /// Adds what the flow has to grow besides the term in the balance of mass.
    pub(crate) fn add_growth(&self, problem: &mut Problem, region: Region, growth: &Expr) {
        self.damping.add_growth(problem, region, growth);
    }

    /// Adds the flow. Forces per volume must be added with [`LinearFlow::add_force`].
    ///
    /// `is_transient` is whether the flow changes in time. `motion` is the velocity of the
    /// mesh, or empty if it does not move. [`crate::MovingDomains`] takes care of the rest.
    pub fn add(
        problem: &mut Problem,
        place: (Region, &[Expr]),
        velocity: Field,
        pressure: Field,
        density: &Expr,
        viscosity: &Expr,
        is_transient: bool,
    ) -> Self {
        let (fields, factors) = ((velocity, pressure), (density, viscosity));
        Self::create(
            problem,
            place,
            fields,
            factors,
            (is_transient, is_transient),
        )
    }

    /// Adds a flow that changes in time and will grow somewhere.
    ///
    /// Its elements cannot follow what grows from point to point. If the damping depended on
    /// the length of the time steps, every change of it would let the velocity jump, and the
    /// steps would become far too short.
    pub fn add_growing(
        problem: &mut Problem,
        place: (Region, &[Expr]),
        fields: (Field, Field),
        factors: (&Expr, &Expr),
    ) -> Self {
        Self::create(problem, place, fields, factors, (true, false))
    }

    fn create(
        problem: &mut Problem,
        (region, motion): (Region, &[Expr]),
        (velocity, pressure): (Field, Field),
        (density, viscosity): (&Expr, &Expr),
        steps: (bool, bool),
    ) -> Self {
        let place = (velocity, pressure, motion);
        let flow = LinearFlow {
            velocity,
            damping: Damping::new(problem, place, (density, viscosity), steps),
        };
        add_incompressible_flow(problem, region, velocity, pressure, density, viscosity);
        flow.damping.add_flow(problem, region);
        for i in 0..problem.dimension() {
            let delay = flow.damping.passing.delay(&velocity.rate(i));
            problem.add_term(region, velocity.value_slot(i), delay);
        }
        flow
    }

    pub fn velocity(&self) -> Field {
        self.velocity
    }

    /// Adds a force per volume.
    pub fn add_force(&self, problem: &mut Problem, region: Region, force: &[Expr]) {
        self.damping.add_force(problem, region, force);
    }

    /// Keeps a linear field that this flow carries along from oscillating, like
    /// [`add_streamline_stabilization`].
    pub(crate) fn stabilize(
        &self,
        problem: &mut Problem,
        region: Region,
        field: Field,
        factors: (&Expr, &Expr),
        excess: &Expr,
    ) {
        self.damping
            .stabilize(problem, region, field, factors, excess);
    }
}

/// Keeps a linear field that a flow carries along from oscillating.
///
/// `excess` is a part of its balance, without the diffusion: what it stores and what the
/// flow carries away, minus the sources. `capacity` is
/// the factor in front of the transport and `diffusivity` that of the diffusion.
/// `is_transient` is whether anything changes in time. `motion` is the velocity of the
/// mesh, or empty if it does not move.
pub fn add_streamline_stabilization(
    problem: &mut Problem,
    region: Region,
    (velocity, motion): (&[Expr], &[Expr]),
    field: Field,
    (capacity, diffusivity): (&Expr, &Expr),
    excess: &Expr,
    is_transient: bool,
) {
    let velocity = delayed_relative(velocity, motion);
    let passing = Passing::new(problem, &velocity, capacity, diffusivity, is_transient);
    let delay = passing.delay(&field.rate(0));
    let change = &passing.time * (excess + &delay);
    problem.add_term(region, field.value_slot(0), delay);
    for (axis, along) in velocity.iter().enumerate() {
        let slot = field.derivative_slot(0, axis);
        problem.add_term(region, slot, capacity * along * &change);
    }
}

/// The [`delayed`] velocity of a fluid as seen from a mesh with a certain `motion`, which is
/// empty if it does not move.
pub(crate) fn delayed_relative(velocity: &[Expr], motion: &[Expr]) -> Vec<Expr> {
    let relative = velocity.iter().enumerate();
    let relative = relative.map(|(axis, velocity)| match motion.get(axis) {
        // Steps towards a stationary solution do not describe a movement.
        Some(motion) => delayed(velocity) - (1.0 - approaching()) * motion,
        None => delayed(velocity),
    });
    relative.collect()
}
