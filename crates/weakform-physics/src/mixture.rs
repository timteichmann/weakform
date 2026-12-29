//! Substances that a gas carries along.

use weakform_fem::{Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, sum};

use crate::compressible::{Gas, GasRegions, PENALTY, through};
use crate::volumes::{between, bounded_change_to_face, other_side};

/// A substance in a gas, given by its concentration on the same elements as the gas.
///
/// It moves with the mass, so the fraction of the substance in the mass, in any units,
/// never leaves the range between the values around it.
#[derive(Clone, Debug)]
pub struct Substance<'a> {
    pub flow: Field,
    pub gas: &'a Gas,
    pub concentration: Field,
    /// Differences of the amount per volume below this may lead to new extremes, if there are
    /// any that do not matter.
    pub negligible: Option<Expr>,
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
        // Balances of volumes only consist of what passes their faces.
        let cells = place.cells.iter().filter(|_| !place.has_volumes());
        for &region in cells {
            for (axis, u) in velocity.iter().enumerate() {
                let test = self.concentration.derivative_slot(0, axis);
                problem.add_term(region, test, -(u * self.concentration.value(0)));
            }
        }
        let mass = self.gas.mass_flux(self.flow, place);
        let [near, far] = match place.has_volumes() {
            true => self.fractions_at_face(),
            false => [self.inside().fraction, self.outside().fraction],
        };
        let flux = carried(&mass, &near, &far);
        for &region in &place.facets {
            problem.add_term(region, self.concentration.value_slot(0), flux.clone());
        }
    }

    /// The amounts per mass on both sides of a face between control volumes, which change
    /// linearly up to there as far as this leads to no new extremes.
    pub(crate) fn fractions_at_face(&self) -> [Expr; 2] {
        /// Differences below this part of the larger fraction may lead to new extremes that are
        /// even smaller.
        const NEGLIGIBLE: f64 = 1e-6;
        /// Keeps derivatives finite where there is nothing of the substance.
        const TINY: f64 = 1e-60;
        let (here, there) = (self.inside(), self.outside());
        let unit = self.density_unit();
        let change = |side: &Side, amount: Expr, density: Expr| {
            (amount - unit * density * &side.fraction) / &side.density
        };
        let ahead = [
            change(&here, self.concentration.ahead(0), self.flow.ahead(0)),
            change(
                &there,
                self.concentration.neighbor_ahead(0),
                self.flow.neighbor_ahead(0),
            ),
        ];
        let difference = &there.fraction - &here.fraction;
        let largest = here.fraction.pow(2.0).max(&there.fraction.pow(2.0));
        let harmless = self.negligible.as_ref().map_or(TINY.into(), |amount| {
            let least = here.density.min(&there.density);
            (between(amount) / least).pow(2.0)
        });
        let small = NEGLIGIBLE.powi(2) * largest + harmless;
        let sharpness = Expr::constant(0.0);
        let change = |ahead: &Expr| bounded_change_to_face(&difference, ahead, &small, &sharpness);
        [
            &here.fraction + change(&ahead[0]),
            &there.fraction - change(&ahead[1]),
        ]
    }

    /// Adds the change in time.
    pub fn add_storage(&self, problem: &mut Problem, place: &GasRegions) {
        let slot = self.concentration.value_slot(0);
        let change = place.change(self.concentration, 0);
        for &region in &place.stores {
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
        if place.has_volumes() {
            return;
        }
        let (inside, outside) = (self.inside(), self.outside());
        let density = 0.5 * (&inside.density + &outside.density);
        let jump = density * (&inside.fraction - &outside.fraction);
        // What leaves a cell has to enter the next one, where the material may be another one.
        let far = other_side(diffusivity) * &outside.spreading;
        let mean = 0.5 * (diffusivity * &inside.spreading + far);
        let flux = mean + between(diffusivity) * PENALTY / cell_size() * jump;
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
        let flux = diffusivity * (spreading + 2.0 * PENALTY / cell_size() * jump);
        problem.add_term(region, self.concentration.value_slot(0), flux);
    }
}

/// Adds the enthalpy that substances with properties of their own carry along when they spread.
///
/// The main gas takes their place, so that no mass moves on the whole. `fluxes` are those of
/// their masses along each axis.
pub fn add_enthalpy_of_diffusion(
    problem: &mut Problem,
    place: &GasRegions,
    (flow, gas): (Field, &Gas),
    fluxes: &[Vec<Expr>],
) {
    let last = flow.components() - 1;
    let unit = gas.typical_density * gas.typical_speed.powi(2);
    let enthalpies = gas.enthalpies(&gas.temperature(flow));
    for axis in 0..problem.dimension() {
        let parts = enthalpies.iter().zip(fluxes);
        let carried = sum(parts.map(|(enthalpy, flux)| enthalpy * &flux[axis]));
        for &region in &place.cells {
            let test = flow.derivative_slot(last, axis);
            problem.add_term(region, test, -(&carried / unit));
        }
    }
}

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
