//! Flow described by balances of control volumes.
//!
//! Whatever leaves one volume enters its neighbor, so that mass and all that the flow carries
//! are conserved exactly. The volumes surround the vertices of the mesh and share their
//! unknowns with linear elements. Stresses, sources and everything that is coupled to the flow can
//! therefore use the same terms as with elements, and all are solved together.
//!
//! The flow and its turbulence follow the same equations as with elements, which are far more
//! accurate than values at faces along curved walls with flat cells and in vortices. Elements
//! conserve mass as well, if what passes the faces is taken from their own equations.

use weakform_fem::{DomainId, Field, Problem, Region, cell_size, delayed};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::flow::{flow_stress, restraint};
use crate::operators::{add_tensor_flux, divergence};
use crate::stabilized::{Damping, Passing, delayed_relative};

/// Prevents divisions by zero where nothing moves.
pub(crate) const TINY: f64 = 1e-60;

/// Incompressible flow whose velocity and pressure are both linear between vertices.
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
        // Without the last part, the pressure could alternate between neighbors unnoticed. The
        // cells know it from their own balances of momentum, also in flat cells along walls.
        let leak = problem.exchange(pressure, 0);
        let through = |velocity: &[Expr]| {
            let velocity = velocity.iter().enumerate();
            sum(velocity.map(|(axis, value)| value * Expr::normal(axis))) - &leak
        };

        let place = (velocity, pressure, motion);
        let flow = VolumeFlow {
            domain,
            velocity,
            damping: Damping::new(
                problem,
                place,
                (density, viscosity),
                (is_transient, is_transient),
            ),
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
            let resistance = density * restraint(problem, velocity, i)
                + flow.damping.passing.delay(&velocity.rate(i));
            problem.add_term(flow.stores(), velocity.value_slot(i), resistance);
        }
        flow.damping.add_flow(problem, region);
        flow
    }

    pub fn velocity(&self) -> Field {
        self.velocity
    }

    /// Adds a force per volume.
    pub fn add_force(&self, problem: &mut Problem, region: Region, force: &[Expr]) {
        self.damping.add_force(problem, region, force);
    }

    /// Adds what the flow has to grow besides the term in the balance of mass.
    pub(crate) fn add_growth(&self, problem: &mut Problem, region: Region, growth: &Expr) {
        self.damping.add_growth(problem, region, growth);
    }

    /// Keeps a linear field that this flow carries along from oscillating, like
    /// [`crate::add_streamline_stabilization`].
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
    ///
    /// Volumes in which the fluid rests, such as those at walls, have neighbors on one side
    /// only and cannot tell an extreme from a change that continues. They take the value from
    /// upstream. So little passes them that this hardly smears anything.
    ///
    /// Only what the diffusion by `diffusivity` does not even out already is added.
    pub fn carry(
        &self,
        problem: &mut Problem,
        field: Field,
        (capacity, diffusivity): (&Expr, &Expr),
        negligible: &Expr,
    ) {
        /// Found for fronts in several directions, on regular and irregular meshes.
        const STRENGTH: f64 = 3.0;
        /// Smooth changes are affected less with a larger one, and sharp ones as well.
        const POWER: f64 = 2.5;
        /// Large enough to tell slow fluid from resting one.
        const REST: f64 = 16.0;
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
        let speed = |velocity: &dyn Fn(usize) -> Expr| {
            let components = 0..self.velocity.components();
            sum(components.map(|i| delayed(&velocity(i)).pow(2.0)))
        };
        let here = speed(&|i| self.velocity.value(i));
        let there = speed(&|i| self.velocity.neighbor(i));
        let rests = (1.0 - here.min(&there) / (here.max(&there) + TINY)).pow(REST);
        let flux = self.resting_flux.abs();
        let even = 2.0 * between(diffusivity) / between(capacity) / cell_size();
        let excess = &flux * (STRENGTH * extreme).max(&rests) - delayed(&even);
        let spreading = excess.max(&Expr::constant(0.0));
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

/// The same without any new extremes, for quantities that must stay positive next to much
/// larger values.
///
/// The function above can exceed the range by a tenth of the difference where the change
/// turns around. It also takes away a part of any curvature, which acts like more friction in
/// thin layers. With a `sharpness` of one instead of zero, hardly anything is taken away: with
/// the ratio `r` of both slopes, the change without limits is multiplied by
/// `1 - (1 - r)^4 / (1 + r^2)^2`, which stays within the bounds for second order. Where differences
/// are far below `small`, those between the centers count for a third, which makes errors in
/// regular meshes third order.
pub(crate) fn bounded_change_to_face(
    difference: &Expr,
    ahead: &Expr,
    small: &Expr,
    sharpness: &Expr,
) -> Expr {
    let behind = 2.0 * ahead - difference;
    let squares = behind.pow(2.0) + difference.pow(2.0);
    let common = (&behind * difference).max(&Expr::constant(0.0));
    let share = 2.0 * (common + small) / (&squares + 2.0 * small);
    let smoothness = small / (squares / 2.0 + small);
    let change = ahead + smoothness / 3.0 * (difference - ahead);
    0.5 * change * &share * (1.0 + sharpness * (1.0 - &share))
}

/// The mean of a quantity in two neighboring volumes or cells.
pub(crate) fn between(value: &Expr) -> Expr {
    (value + other_side(value)) / 2.0
}

/// A quantity in the neighboring volume or cell.
pub(crate) fn other_side(value: &Expr) -> Expr {
    value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        Symbol::Domain(index) => Some(Expr::symbol(Symbol::NeighborDomain(index))),
        _ => None,
    })
}
