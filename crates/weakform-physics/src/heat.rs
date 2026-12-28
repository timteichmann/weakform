use weakform_fem::{Field, Problem, Region, time_step};
use weakform_symbolic::{Expr, sum};

use crate::operators::{add_flux, add_source, add_storage};

/// Adds heat conduction with an isotropic conductivity.
pub fn add_heat_conduction(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    conductivity: &Expr,
) {
    let flux: Vec<Expr> = (0..problem.dimension())
        .map(|axis| conductivity * temperature.derivative(0, axis))
        .collect();
    add_flux(problem, region, temperature, 0, &flux);
}

/// Adds the heat stored by a change of temperature.
///
/// `heat_capacity` is the density times the specific heat capacity.
pub fn add_heat_storage(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    heat_capacity: &Expr,
) {
    add_storage(problem, region, temperature, heat_capacity);
}

/// Adds heat generated per unit volume, or flowing in per unit area of a boundary.
pub fn add_heat_source(problem: &mut Problem, region: Region, temperature: Field, power: &Expr) {
    add_source(problem, region, temperature, power);
}

/// Adds heat exchange of a boundary with surroundings at a given temperature.
pub fn add_convection(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    coefficient: &Expr,
    ambient: &Expr,
) {
    let inflow = coefficient * (ambient - temperature.value(0));
    add_heat_source(problem, region, temperature, &inflow);
}

/// Stefan-Boltzmann constant in W/(m² K⁴) (CODATA).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Adds thermal radiation between a boundary and distant surroundings.
///
/// Temperatures must be absolute.
pub fn add_radiation(
    problem: &mut Problem,
    region: Region,
    temperature: Field,
    emissivity: &Expr,
    ambient: &Expr,
) {
    let difference = ambient.pow(4.0) - temperature.value(0).pow(4.0);
    let inflow = STEFAN_BOLTZMANN * emissivity * difference;
    add_heat_source(problem, region, temperature, &inflow);
}

/// What a wall gains from outside per area, next to a fluid with a different temperature.
#[derive(Clone, Debug, Default)]
pub struct WallHeat {
    pub fluxes: Vec<Expr>,
    /// Coefficients and temperatures of the surroundings.
    pub convection: Vec<[Expr; 2]>,
    /// Emissivities and temperatures of the surroundings.
    pub radiation: Vec<[Expr; 2]>,
}

impl WallHeat {
    /// The heat per area that passes the wall. The fluid takes up `transfer` times the
    /// difference of the temperatures.
    ///
    /// Temperatures must be absolute if there is radiation.
    pub fn passing(&self, transfer: &Expr, fluid: &Expr) -> Expr {
        let mut gain = sum(self.fluxes.iter().cloned());
        let mut loss = Expr::from(0.0);
        for [coefficient, ambient] in &self.convection {
            gain = gain + coefficient * ambient;
            loss = loss + coefficient;
        }
        let mut emission = Expr::from(0.0);
        for [emissivity, ambient] in &self.radiation {
            let factor = STEFAN_BOLTZMANN * emissivity;
            gain = gain + &factor * ambient.pow(4.0);
            emission = emission + factor;
        }
        // The temperature of the wall solves (transfer + loss) T + emission T^4 = supply.
        let total = transfer + &loss;
        let without = (transfer * fluid + &gain) / &total;
        if self.radiation.is_empty() {
            return gain - loss * without;
        }
        // In units of the temperature without emission, x + c x^4 = 1.
        let c = &emission * without.pow(3.0) / total;
        // This start is always above the solution by less than a fifth, and five steps of
        // Newton's method from there reach the accuracy of numbers.
        let mut x = (1.0 + &c).pow(-0.25);
        for _ in 0..5 {
            x = (1.0 + 3.0 * &c * x.pow(4.0)) / (1.0 + 4.0 * &c * x.pow(3.0));
        }
        let wall = without * x;
        gain - loss * &wall - emission * wall.pow(4.0)
    }
}

/// Heat that a material takes up while it melts.
#[derive(Clone, Debug)]
pub struct Melting {
    /// The melted fraction, a scalar field.
    pub fraction: Field,
    /// Temperatures at which melting begins and ends.
    pub range: [Expr; 2],
    /// Heat per volume.
    pub heat: Expr,
}

impl Melting {
    /// The melted fraction at a temperature.
    pub fn fraction_at(&self, temperature: &Expr) -> Expr {
        let [low, high] = &self.range;
        let part = (temperature - low) / (high - low);
        let part = part.max(&0.0.into()).min(&1.0.into());
        part.pow(2.0) * (3.0 - 2.0 * &part)
    }

    /// Adds the equation of the fraction, and the heat it takes up when it changes or
    /// moves with a velocity.
    ///
    /// The fraction is a field, so all heat is accounted for even if a step in time
    /// skips the range of temperatures.
    pub fn add(
        &self,
        problem: &mut Problem,
        region: Region,
        temperature: Field,
        velocity: Option<&[Expr]>,
    ) {
        let difference = self.fraction.value(0) - self.fraction_at(&temperature.value(0));
        // Both equations then have coefficients of a similar size.
        let [low, high] = &self.range;
        let weight = &self.heat / ((high - low) * time_step());
        problem.add_term(region, self.fraction.value_slot(0), weight * difference);
        let mut change = self.fraction.rate(0);
        for (axis, speed) in velocity.into_iter().flatten().enumerate() {
            change = change + speed * self.fraction.derivative(0, axis);
        }
        problem.add_term(region, temperature.value_slot(0), &self.heat * change);
    }
}
