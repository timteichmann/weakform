//! Flow described by balances of control volumes.
//!
//! Whatever leaves one volume enters its neighbor, so that mass and momentum are conserved
//! exactly. The volumes surround the vertices of the mesh and share their unknowns with
//! linear elements. Stresses, sources and everything that is coupled to the flow can
//! therefore use the same terms as with elements, and all are solved together.
//!
//! The flow carries its own momentum according to the elements as well. Along curved walls
//! with flat cells and in vortices, values at the faces between volumes are far less accurate.

use weakform_fem::{DomainId, Field, Problem, Region, delayed, offset};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::elasticity::add_force;
use crate::flow::{flow_stress, restraint};
use crate::operators::{add_tensor_flux, divergence};
use crate::stabilized::{Damping, Passing, delayed_relative};

/// Prevents divisions by zero where nothing moves.
pub(crate) const TINY: f64 = 1e-60;

/// Incompressible flow whose velocity and pressure are both linear between vertices.
///
pub struct VolumeFlow {
    domain: DomainId,
    velocity: Field,
    damping: Damping,
    /// Velocity of the mesh, or empty if it does not move.
    motion: Vec<Expr>,
    is_transient: bool,
    /// Volume that passes a face per area and time, from the current side. On the way to a
    /// stationary solution, it is that at the beginning of the step.
    flux: Expr,
    /// The same for faces that do not move along with the mesh.
    resting_flux: Expr,
}

impl VolumeFlow {
    /// Adds the balances of mass and momentum in a domain. Forces per volume must be added
    /// with [`VolumeFlow::add_force`].
    ///
    /// `is_transient` is whether the flow changes in time. `motion` is the velocity of the
    /// mesh, or empty if it does not move. [`crate::MovingDomains`] takes care of the rest.
    pub fn add(
        problem: &mut Problem,
        (domain, motion): (DomainId, &[Expr]),
        velocity: Field,
        pressure: Field,
        density: &Expr,
        viscosity: &Expr,
        is_transient: bool,
    ) -> Self {
        let region = Region::Domain(domain);
        let faces = Region::VolumeFaces(domain);
        let axes = 0..problem.dimension();
        let stress = flow_stress(problem, velocity, pressure, viscosity);
        add_tensor_flux(problem, region, velocity, &stress);
        let continuity = -divergence(problem, velocity);
        problem.add_term(region, pressure.value_slot(0), continuity);

        let mean = |i: usize| (velocity.value(i) + velocity.neighbor(i)) / 2.0;
        let mean: Vec<Expr> = axes.clone().map(mean).collect();
        // Only what passes the faces matters, which move along with the mesh.
        let face_motion: Vec<Expr> = motion.iter().map(between).collect();
        let along = delayed_relative(&mean, &face_motion);
        let factors = [density, viscosity].map(between);
        let passing = Passing::new(problem, &along, &factors[0], &factors[1], is_transient);
        // The difference of the pressures without its smooth part. Without this, the
        // pressure could alternate between neighbors unnoticed.
        let slope = delayed(&((pressure.ahead(0) + pressure.neighbor_ahead(0)) / 2.0));
        let difference = pressure.neighbor(0) - pressure.value(0);
        let through = sum(axes.clone().map(|axis| offset(axis) * Expr::normal(axis)));
        let square = sum(axes.clone().map(|axis| offset(axis).pow(2.0)));
        let factor = &passing.time * through / square;
        let leak = &factor * (&difference - &slope);
        problem.add_term(faces, pressure.value_slot(0), leak);
        let last_leak = factor * (delayed(&difference) - slope);
        let through = |velocity: &[Expr]| {
            let velocity = velocity.iter().enumerate();
            sum(velocity.map(|(axis, value)| value * Expr::normal(axis))) - &last_leak
        };

        let place = (velocity, motion);
        let flow = VolumeFlow {
            domain,
            velocity,
            damping: Damping::new(problem, place, density, viscosity, is_transient),
            motion: motion.to_vec(),
            is_transient,
            flux: through(&along),
            resting_flux: through(&mean.iter().map(delayed).collect::<Vec<_>>()),
        };
        let components: Vec<Expr> = axes.clone().map(|i| velocity.value(i)).collect();
        let seen = delayed_relative(&components, motion);
        for i in axes {
            let slopes =
                sum((seen.iter().enumerate())
                    .map(|(axis, along)| along * velocity.derivative(i, axis)));
            problem.add_term(region, velocity.value_slot(i), density * slopes);
            // What passes between two volumes only because of their pressures takes its
            // momentum along.
            let difference = velocity.neighbor(i) - velocity.value(i);
            let carried = -&factors[0] * &last_leak * difference / 2.0;
            problem.add_term(faces, velocity.value_slot(i), carried);
            let resistance = density * restraint(problem, velocity, i)
                + flow.damping.passing.delay(&velocity.rate(i));
            problem.add_term(flow.stores(), velocity.value_slot(i), resistance);
        }
        let excess = flow.damping.excess(problem, pressure);
        flow.damping.add(problem, region, &excess);
        flow
    }

    pub fn velocity(&self) -> Field {
        self.velocity
    }

    /// Adds a force per volume.
    pub fn add_force(&self, problem: &mut Problem, region: Region, force: &[Expr]) {
        add_force(problem, region, self.velocity, force);
        let excess: Vec<Expr> = force.iter().map(|force| -force).collect();
        self.damping.add(problem, region, &excess);
    }

    /// Where everything that the flow carries has to be stored.
    ///
    /// Each volume then contains as much as its own value says. With the integrals of
    /// elements, sudden changes would cause values beyond those of the neighbors.
    pub fn stores(&self) -> Region {
        Region::Volumes(self.domain)
    }

    /// Adds the transport of a component of a field with the flow.
    ///
    /// `capacity` is what the fluid contains per volume and unit of the field. The
    /// diffusion is not part of this; `diffusivity` only tells how fast it is. Differences
    /// far below `negligible`, which must not be zero, may cause slight oscillations.
    pub fn add_transport(
        &self,
        problem: &mut Problem,
        (field, component): (Field, usize),
        capacity: &Expr,
        diffusivity: &Expr,
        negligible: &Expr,
    ) {
        let components = 0..self.velocity.components();
        let components: Vec<Expr> = components.map(|i| self.velocity.value(i)).collect();
        let components = delayed_relative(&components, &self.motion);
        let transient = self.is_transient;
        let passing = Passing::new(problem, &components, capacity, diffusivity, transient);
        problem.add_term(
            Region::Volumes(self.domain),
            field.value_slot(component),
            passing.delay(&field.rate(component)),
        );
        let zero = Expr::constant(0.0);
        let difference = field.neighbor(component) - field.value(component);
        let small = between(&negligible.pow(2.0));
        let to_face = |ahead: Expr| delayed(&change_to_face(&difference, &ahead, &small));
        let from_here = to_face(field.ahead(component));
        let from_there = &difference - to_face(field.neighbor_ahead(component));
        // The balance of mass times the value in the volume is left out.
        let leaving = self.flux.max(&zero) * from_here;
        let entering = self.flux.min(&zero) * from_there;
        problem.add_term(
            Region::VolumeFaces(self.domain),
            field.value_slot(component),
            between(capacity) * (leaving + entering),
        );
    }

    /// Adds the transport of a scalar with little smearing of its changes.
    ///
    /// The values at the faces are the means of both sides, which has to be stabilized along
    /// the flow as with elements. Diffusion between two volumes only sets in where one of
    /// them holds more or less than all others around it, so that hardly any new extremes
    /// arise. It vanishes along walls, which nothing passes. Differences far below
    /// `negligible`, which must not be zero, do not count.
    pub fn carry(&self, problem: &mut Problem, field: Field, capacity: &Expr, negligible: &Expr) {
        /// Found for fronts in several directions, on regular and irregular meshes.
        const STRENGTH: f64 = 3.0;
        /// Smooth changes are affected less with a larger one, and sharp ones as well.
        const POWER: f64 = 2.5;
        let difference = field.neighbor(0) - field.value(0);
        let small = between(&negligible.pow(2.0));
        // Zero where the gradient continues, 0.5 where a change begins or ends, and one at
        // an extreme.
        let bend = |ahead: Expr| {
            let behind = 2.0 * &ahead - &difference;
            let squares = behind.pow(2.0) + difference.pow(2.0);
            2.0 * (&difference - ahead).pow(2.0) / (squares + &small)
        };
        let bend = bend(field.ahead(0)).max(&bend(field.neighbor_ahead(0)));
        let extreme = delayed(&bend.min(&Expr::constant(1.0)).pow(POWER));
        let spreading = STRENGTH * self.resting_flux.abs() * extreme;
        problem.add_term(
            Region::VolumeFaces(self.domain),
            field.value_slot(0),
            between(capacity) * (&self.resting_flux - spreading) * difference / 2.0,
        );
    }
}

/// The change of a scalar from the center of a volume to the face between it and a neighbor.
///
/// `difference` is that to the center of the neighbor, and `ahead` the same according to
/// the gradient in the volume. Errors are of second order. No new extremes arise, except
/// for differences whose square is below `small`. With a sharp limit, tiny changes would
/// always switch it on and off.
///
/// Along curved walls with flat cells, gradients say little about the way to the neighbor
/// and `ahead` can be a thousand times too large. The mean of both volumes remains then.
fn change_to_face(difference: &Expr, ahead: &Expr, small: &Expr) -> Expr {
    let behind = 2.0 * ahead - difference;
    let squares = behind.pow(2.0) + difference.pow(2.0);
    ahead * (behind * difference + small) / (squares + 2.0 * small)
}

/// The mean of a quantity in two neighboring volumes.
fn between(value: &Expr) -> Expr {
    (value + other_side(value)) / 2.0
}

/// A quantity in the neighboring volume.
pub(crate) fn other_side(value: &Expr) -> Expr {
    value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        _ => None,
    })
}
