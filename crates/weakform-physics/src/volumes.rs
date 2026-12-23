//! Flow described by balances of control volumes.
//!
//! Whatever leaves one volume enters its neighbor, so that mass and momentum are conserved
//! exactly. The volumes surround the vertices of the mesh and share their unknowns with
//! linear elements. Stresses, sources and everything that is coupled to the flow can
//! therefore use the same terms as with elements, and all are solved together.

use weakform_fem::{DomainId, Field, Problem, Region, offset};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::flow::flow_stress;
use crate::operators::{add_tensor_flux, divergence};
use crate::stabilized::Passing;

/// How values at the face between two volumes follow from those in both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Upwind {
    /// The value from which the flow comes. It is never outside of the range of the
    /// neighbors, but smooths everything.
    Value,
    /// Also takes the gradient there into account, which is much more accurate.
    Gradient,
}

/// Incompressible flow whose velocity and pressure are both linear between vertices.
///
/// Upwind values keep a fast flow stable even where the cells are too large for it.
pub struct VolumeFlow {
    domain: DomainId,
    velocity: Field,
    is_transient: bool,
    /// Volume that passes a face per area and time, from the current side.
    flux: Expr,
}

impl VolumeFlow {
    /// Adds the balances of mass and momentum in a domain.
    ///
    /// `is_transient` is whether the flow changes in time.
    pub fn add(
        problem: &mut Problem,
        domain: DomainId,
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

        let mean: Vec<Expr> = axes
            .clone()
            .map(|i| (velocity.value(i) + velocity.neighbor(i)) / 2.0)
            .collect();
        let factors = [density, viscosity].map(between);
        let passing = Passing::new(problem, &mean, &factors[0], &factors[1], is_transient);
        // The difference of the pressures without its smooth part. Without this, the
        // pressure could alternate between neighbors unnoticed.
        let slope = (pressure.ahead(0) + pressure.neighbor_ahead(0)) / 2.0;
        let difference = pressure.neighbor(0) - pressure.value(0);
        let through = sum(axes.clone().map(|axis| offset(axis) * Expr::normal(axis)));
        let square = sum(axes.clone().map(|axis| offset(axis).pow(2.0)));
        let leak = &passing.time * through / square * (difference - slope);
        problem.add_term(faces, pressure.value_slot(0), leak.clone());
        let along = mean.iter().enumerate();
        let along = sum(along.map(|(axis, value)| value * Expr::normal(axis)));

        let flow = VolumeFlow {
            domain,
            velocity,
            is_transient,
            flux: along - leak,
        };
        for i in axes {
            flow.add_transport(problem, (velocity, i), density, viscosity, Upwind::Gradient);
        }
        flow
    }

    /// Adds the transport of a component of a field with the flow.
    ///
    /// `capacity` is what the fluid contains per volume and unit of the field. The
    /// diffusion is not part of this; `diffusivity` only tells how fast it is.
    pub fn add_transport(
        &self,
        problem: &mut Problem,
        (field, component): (Field, usize),
        capacity: &Expr,
        diffusivity: &Expr,
        upwind: Upwind,
    ) {
        let components = 0..self.velocity.components();
        let components: Vec<Expr> = components.map(|i| self.velocity.value(i)).collect();
        let transient = self.is_transient;
        let passing = Passing::new(problem, &components, capacity, diffusivity, transient);
        problem.add_term(
            Region::Volumes(self.domain),
            field.value_slot(component),
            passing.delay(&field.rate(component)),
        );
        /// Share of the gradient on the side from which the flow comes, for which errors
        /// are of third order in regular meshes.
        const SHARE: f64 = 1.0 / 3.0;
        let zero = Expr::constant(0.0);
        let difference = field.neighbor(component) - field.value(component);
        let (from_here, from_there) = match upwind {
            Upwind::Value => (zero.clone(), difference),
            Upwind::Gradient => {
                let half = |slope: Expr| (0.5 - SHARE) * &difference + SHARE * slope;
                (
                    half(field.ahead(component)),
                    &difference - half(field.neighbor_ahead(component)),
                )
            }
        };
        // The balance of mass times the value in the volume is left out.
        let leaving = self.flux.max(&zero) * from_here;
        let entering = self.flux.min(&zero) * from_there;
        problem.add_term(
            Region::VolumeFaces(self.domain),
            field.value_slot(component),
            between(capacity) * (leaving + entering),
        );
    }
}

/// The mean of a quantity in two neighboring volumes.
fn between(value: &Expr) -> Expr {
    let other = value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        _ => None,
    });
    (value + other) / 2.0
}
