//! Substances that a gas carries along.

use weakform_fem::{Field, Problem, Region, cell_size};
use weakform_symbolic::Expr;

use crate::compressible::{Gas, GasRegions, MeshMotion, through};

/// A substance in a gas, given by its concentration on the same elements as the gas.
///
/// It moves with the mass, so the fraction of the substance in the mass, in any units,
/// never leaves the range between the values around it.
#[derive(Clone, Copy, Debug)]
pub struct Substance<'a> {
    pub flow: Field,
    pub gas: &'a Gas,
    pub concentration: Field,
}

/// What a facet sees on one side.
struct Side {
    /// Amount per mass.
    fraction: Expr,
    /// Flux by diffusion for a diffusivity of 1, through the facet.
    spreading: Expr,
    density: Expr,
}

/// What flows over from a side with one fraction to another one.
fn carried(mass: &Expr, inside: &Expr, outside: &Expr) -> Expr {
    0.5 * (mass * (inside + outside) + mass.abs() * (inside - outside))
}

impl Substance<'_> {
    fn density_unit(&self) -> f64 {
        self.gas.typical_density
    }

    fn inside(&self) -> Side {
        let density = self.density_unit() * self.flow.value(0);
        let fraction = self.concentration.value(0) / &density;
        Side {
            spreading: through(&self.diffusion()),
            fraction,
            density,
        }
    }

    fn outside(&self) -> Side {
        let unit = self.density_unit();
        let density = unit * self.flow.neighbor(0);
        let fraction = self.concentration.neighbor(0) / &density;
        let axes = 0..self.flow.components() - 2;
        let spreading: Vec<Expr> = axes
            .map(|j| {
                let dilution = unit * &fraction * self.flow.neighbor_derivative(0, j);
                dilution - self.concentration.neighbor_derivative(0, j)
            })
            .collect();
        Side {
            spreading: through(&spreading),
            fraction,
            density,
        }
    }

    /// The flux by diffusion along each axis for a diffusivity of 1.
    pub fn diffusion(&self) -> Vec<Expr> {
        let fraction = self.concentration.value(0) / self.flow.value(0);
        let axes = 0..self.flow.components() - 2;
        axes.map(|j| &fraction * self.flow.derivative(0, j) - self.concentration.derivative(0, j))
            .collect()
    }

    /// Adds the transport with the gas inside the regions.
    pub fn add_transport(&self, problem: &mut Problem, place: &GasRegions) {
        let motion = place.motion.as_ref();
        let (_, mut velocity, _) = self.gas.primitive(self.flow);
        if let Some(motion) = motion {
            for (u, w) in velocity.iter_mut().zip(&motion.velocity) {
                *u = &*u - w;
            }
        }
        for &region in &place.cells {
            for (axis, u) in velocity.iter().enumerate() {
                let test = self.concentration.derivative_slot(0, axis);
                problem.add_term(region, test, -(u * self.concentration.value(0)));
            }
        }
        let mass = self.gas.mass_flux(self.flow, motion);
        let flux = carried(&mass, &self.inside().fraction, &self.outside().fraction);
        for &region in &place.facets {
            problem.add_term(region, self.concentration.value_slot(0), flux.clone());
        }
    }

    /// Adds the change in time.
    pub fn add_storage(&self, problem: &mut Problem, place: &GasRegions) {
        let slot = self.concentration.value_slot(0);
        let change = MeshMotion::change(place.motion.as_ref(), self.concentration, 0);
        for &region in &place.cells {
            problem.add_term(region, slot, change.clone());
        }
    }

    /// Adds diffusion, which needs linear elements.
    pub fn add_diffusion(&self, problem: &mut Problem, place: &GasRegions, diffusivity: &Expr) {
        for &region in &place.cells {
            for (axis, flux) in self.diffusion().iter().enumerate() {
                let test = self.concentration.derivative_slot(0, axis);
                problem.add_term(region, test, -(diffusivity * flux));
            }
        }
        let (inside, outside) = (self.inside(), self.outside());
        let density = 0.5 * (&inside.density + &outside.density);
        let jump = density * (&inside.fraction - &outside.fraction);
        let mean = 0.5 * (&inside.spreading + &outside.spreading);
        let flux = diffusivity * (mean + STRENGTH / cell_size() * jump);
        for &region in &place.facets {
            problem.add_term(region, self.concentration.value_slot(0), flux.clone());
        }
    }

    /// Adds a boundary through which a mass per area and time leaves.
    ///
    /// What enters with the gas has the given fraction, or that inside.
    pub fn add_opening(
        &self,
        problem: &mut Problem,
        region: Region,
        mass: &Expr,
        fraction: Option<&Expr>,
    ) {
        let inside = self.inside().fraction;
        let flux = match fraction {
            Some(fraction) => carried(mass, &inside, fraction),
            None => mass * inside,
        };
        problem.add_term(region, self.concentration.value_slot(0), flux);
    }

    /// Adds a wall where diffusion keeps a given concentration.
    pub fn add_wall(
        &self,
        problem: &mut Problem,
        region: Region,
        diffusivity: &Expr,
        concentration: &Expr,
    ) {
        let jump = self.concentration.value(0) - concentration;
        let spreading = self.inside().spreading;
        let flux = diffusivity * (spreading + 2.0 * STRENGTH / cell_size() * jump);
        problem.add_term(region, self.concentration.value_slot(0), flux);
    }
}

/// Penalty for jumps, large enough for linear elements in any dimension.
const STRENGTH: f64 = 20.0;

/// Adds heat generated in a gas, per volume and time.
pub fn add_gas_heating(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    power: &Expr,
) {
    let last = flow.components() - 1;
    let unit = gas.typical_density * gas.typical_speed.powi(2);
    problem.add_term(region, flow.value_slot(last), -power / unit);
}
