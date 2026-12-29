//! Electrons and holes in semiconductors.
//!
//! The unknowns are the electric potential and the potentials of the electrons and holes, the
//! quasi-Fermi potentials. All three are linear between vertices. The current between two
//! vertices is that of a constant field between them, with the weights of linear elements, so that
//! densities may change by many orders of magnitude from one vertex to the next. It is written in a
//! form that vanishes exactly in equilibrium, also where the material changes and with the
//! statistics of Fermi and Dirac.

use weakform_fem::{DomainId, Field, Problem, Region, edge_conductance, offset};
use weakform_symbolic::{Expr, Symbol};

use crate::electric::VACUUM_PERMITTIVITY;
use crate::motion::rate_of;
use crate::species::{FARADAY, GAS_CONSTANT};

/// Charge of an electron without its sign in C (CODATA).
pub const ELEMENTARY_CHARGE: f64 = 1.602_176_634e-19;
/// Charges of electrons and holes. The equations are balances of charge, so that the sum of what
/// arrives at a contact is the current.
const CHARGES: [f64; 2] = [-ELEMENTARY_CHARGE, ELEMENTARY_CHARGE];
/// Constant of Boltzmann in J/K (CODATA).
const BOLTZMANN: f64 = 1.380_649e-23;
/// Constant of Planck in J s (CODATA).
const PLANCK: f64 = 6.626_070_15e-34;

/// Energy per charge of thermal motion in V.
pub fn thermal_voltage(temperature: &Expr) -> Expr {
    GAS_CONSTANT / FARADAY * temperature
}

/// Properties of a semiconductor. Energies are given in V, densities per m³.
#[derive(Clone)]
pub struct Semiconductor {
    pub temperature: Expr,
    /// From the conduction band to the vacuum.
    pub affinity: Expr,
    pub band_gap: Expr,
    /// Effective densities of states of the conduction and the valence band.
    pub states: [Expr; 2],
    /// Mobilities of electrons and holes in m²/(V s).
    pub mobilities: [Expr; 2],
    /// Donors without acceptors.
    pub doping: Expr,
    /// Whether densities may come close to those of states.
    pub is_degenerate: bool,
}

/// Potentials of the electric field and of electrons and holes.
#[derive(Clone, Copy)]
pub struct Potentials {
    pub electric: Field,
    pub carriers: [Field; 2],
    /// What has to be added to the electric potential for that of the vacuum.
    pub reference: f64,
}

/// What makes electrons and holes disappear in pairs.
pub struct Recombination {
    /// Lifetimes of electrons and holes with traps in the middle of the band gap, if there are any.
    pub lifetimes: Option<[Expr; 2]>,
    /// Rate per product of the densities.
    pub radiative: Expr,
    /// The same per density of electrons and of holes in addition.
    pub auger: [Expr; 2],
}

/// `sinh(x)`, which is accurate for very small values as well.
fn sinh(x: &Expr) -> Expr {
    // The quotient sinh(s)/s hardly depends on s if it is small.
    const SMALL: f64 = 1e-4;
    let size = (x.pow(2.0) + SMALL * SMALL).sqrt();
    x * ((size.exp() - (-&size).exp()) / (2.0 * size))
}

/// The logarithm of `x / sinh(x)`.
fn log_ratio(x: &Expr) -> Expr {
    const SMALL: f64 = 1e-4;
    let size = (x.pow(2.0) + SMALL * SMALL).sqrt();
    (2.0 * &size / (1.0 - (-2.0 * &size).exp())).ln() - size
}

/// The logarithm of the integral of Fermi and Dirac of order 1/2, with an error of 0.4 %.
fn log_fermi(level: &Expr) -> Expr {
    let bend = 1.0 - 0.68 * (-0.17 * (level + 1.0).pow(2.0)).exp();
    let below = level.pow(4.0) + 50.0 + 33.6 * level * bend;
    let part = 0.75 * std::f64::consts::PI.sqrt() * below.pow(-0.375);
    // The larger one of both terms decides.
    level - soft_log(&(level + part.ln()))
}

/// `ln(1 + exp(x))` without large numbers.
fn soft_log(x: &Expr) -> Expr {
    x.max(&0.0.into()) + (1.0 + (-x.abs()).exp()).ln()
}

/// How far the level of electrons is from the band, in thermal voltages, minus the logarithm
/// of the ratio `u` of their density to that of states.
fn excess_level(ratio: &Expr) -> Expr {
    const FACTORS: [f64; 4] = [3.535_53e-1, -4.950_09e-3, 1.483_86e-4, -4.425_63e-6];
    let ratio = ratio.min(&8.0.into());
    let mut sum = Expr::from(0.0);
    for factor in FACTORS.iter().rev() {
        sum = (sum + *factor) * &ratio;
    }
    // Two corrections make this fit the integral above.
    let level = ratio.max(&1e-30.into()).ln();
    for _ in 0..2 {
        let own = log_fermi(&(&level + &sum));
        sum = sum + &level - own;
    }
    sum
}

impl Semiconductor {
    /// The logarithm of the density of carriers in units of 1/m³ and their energy level in
    /// thermal voltages, which rises with their density.
    fn log_density(&self, potentials: &Potentials, carrier: usize) -> [Expr; 2] {
        let thermal = thermal_voltage(&self.temperature);
        let band = potentials.electric.value(0) + potentials.reference + &self.affinity;
        let own = potentials.carriers[carrier].value(0);
        let sign = [-1.0, 1.0][carrier];
        let level = sign * own.clone() / &thermal;
        let band = match carrier {
            0 => band,
            _ => band + &self.band_gap,
        };
        let filling = sign * (own - band) / &thermal;
        let filling = match self.is_degenerate {
            true => log_fermi(&filling),
            false => filling,
        };
        [self.states[carrier].ln() + filling, level]
    }

    /// The density of electrons or holes.
    pub fn density(&self, potentials: &Potentials, carrier: usize) -> Expr {
        self.log_density(potentials, carrier)[0].exp()
    }

    /// The density of electrons and of holes without doping.
    pub fn intrinsic_density(&self) -> Expr {
        let [electrons, holes] = &self.states;
        let thermal = thermal_voltage(&self.temperature);
        (electrons * holes).sqrt() * (-&self.band_gap / (2.0 * thermal)).exp()
    }

    /// The electric potential where nothing is charged and both kinds of carriers have the
    /// potential zero.
    pub fn neutral_potential(&self, potentials: &Potentials) -> Expr {
        let [electrons, holes] = &self.states;
        let thermal = thermal_voltage(&self.temperature);
        let middle = &thermal * (holes / electrons).ln() / 2.0
            - &self.affinity
            - &self.band_gap / 2.0
            - potentials.reference;
        let ratio = &self.doping / (2.0 * self.intrinsic_density());
        // asinh, whose sign is that of the doping
        let square = ratio.pow(2.0);
        let sign = &ratio / (&square + 1e-30).sqrt();
        let mut level = sign * (square.sqrt() + (&square + 1.0).sqrt()).ln();
        if self.is_degenerate {
            let zero = Expr::from(0.0);
            level = level + excess_level(&(self.doping.max(&zero) / electrons))
                - excess_level(&((-&self.doping).max(&zero) / holes));
        }
        middle + thermal * level
    }

    /// The current density of electrons or holes in the cells, for results.
    pub fn current(&self, problem: &Problem, potentials: &Potentials, carrier: usize) -> Vec<Expr> {
        let conductivity =
            ELEMENTARY_CHARGE * &self.mobilities[carrier] * self.density(potentials, carrier);
        let field = potentials.carriers[carrier];
        let axes = 0..problem.dimension();
        axes.map(|axis| -&conductivity * field.derivative(0, axis))
            .collect()
    }

    /// Pairs that disappear per volume and time.
    pub fn recombination(&self, potentials: &Potentials, rates: &Recombination) -> Expr {
        let densities = [0, 1].map(|carrier| self.density(potentials, carrier));
        let [electrons, holes] = &densities;
        let mut factor = &rates.radiative + &rates.auger[0] * electrons + &rates.auger[1] * holes;
        if let Some([of_electrons, of_holes]) = &rates.lifetimes {
            let intrinsic = self.intrinsic_density();
            factor = factor
                + 1.0 / (of_holes * (electrons + &intrinsic) + of_electrons * (holes + &intrinsic));
        }
        self.excess(potentials) * factor
    }

    /// The product of both densities without that in equilibrium.
    fn excess(&self, potentials: &Potentials) -> Expr {
        let logs = [0, 1].map(|carrier| self.log_density(potentials, carrier)[0].clone());
        let [electrons, holes] = potentials.carriers.map(|field| field.value(0));
        let split = (holes - electrons) / thermal_voltage(&self.temperature);
        let product = &logs[0] + &logs[1];
        product.exp() - (product - split).exp()
    }

    /// Adds the equations in a domain. `generation` are pairs that light creates per volume
    /// and time, for example.
    pub fn add(
        &self,
        problem: &mut Problem,
        domain: DomainId,
        potentials: &Potentials,
        permittivity: &Expr,
        rates: &Recombination,
        generation: &Expr,
    ) {
        add_dielectric(problem, domain, potentials.electric, permittivity);
        let volumes = Region::Volumes(domain);
        let densities = [0, 1].map(|carrier| self.density(potentials, carrier));
        // One by one, as errors are relative to the size of terms.
        for part in [densities[0].clone(), -&densities[1], -&self.doping] {
            let slot = potentials.electric.value_slot(0);
            problem.add_term(volumes, slot, ELEMENTARY_CHARGE * part);
        }
        let lost = self.recombination(potentials, rates) - generation;
        for (carrier, density) in densities.iter().enumerate() {
            let field = potentials.carriers[carrier];
            let slot = field.value_slot(0);
            let fields = [potentials.electric, field];
            let stored = fields.map(|field| rate_of(density, field, 0));
            let [first, second] = stored;
            let charge = CHARGES[carrier];
            let change = charge * (first + second + &lost);
            problem.add_term(volumes, slot, change);
            let flux = self.flux(potentials, carrier);
            problem.add_term(Region::VolumeFaces(domain), slot, charge * flux);
        }
    }

    /// The current that passes a face between control volumes per area.
    pub fn current_between(&self, potentials: &Potentials) -> Expr {
        let [electrons, holes] = [0, 1].map(|carrier| self.flux(potentials, carrier));
        ELEMENTARY_CHARGE * (holes - electrons)
    }

    /// The heat of the current through a face between control volumes per area, half of which
    /// remains on either side.
    pub fn heat_between(&self, potentials: &Potentials) -> Expr {
        let parts = [0, 1].map(|carrier| {
            let own = potentials.carriers[carrier].value(0);
            let difference = &own - to_neighbor(&own);
            CHARGES[carrier] * self.flux(potentials, carrier) * difference / 2.0
        });
        let [electrons, holes] = parts;
        electrons + holes
    }

    /// The conductivity of electrons and holes together.
    pub fn conductivity(&self, potentials: &Potentials) -> Expr {
        let [electrons, holes] =
            [0, 1].map(|carrier| &self.mobilities[carrier] * self.density(potentials, carrier));
        ELEMENTARY_CHARGE * (electrons + holes)
    }

    /// What passes a face to the neighbor per area and time.
    fn flux(&self, potentials: &Potentials, carrier: usize) -> Expr {
        let [here, there] = [-0.5, 0.5].map(|share| self.shifted(share));
        let [density, level] = here.log_density(potentials, carrier);
        let far = there.log_density(potentials, carrier);
        let [far_density, far_level] = far.map(|value| to_neighbor(&value));
        let diffusivity =
            |of: &Semiconductor| thermal_voltage(&of.temperature) * &of.mobilities[carrier];
        let diffusivity = (diffusivity(&here) + to_neighbor(&diffusivity(&there))) / 2.0;
        // Half of the change of the band along the way.
        let drift = ((&density - &level) - (&far_density - &far_level)) / 2.0;
        let mean = (density + far_density) / 2.0 + log_ratio(&drift);
        let difference = 2.0 * sinh(&((level - far_level) / 2.0));
        diffusivity * edge_conductance() * mean.exp() * difference
    }

    /// The properties at a part of the way to the neighbor from the middle of a face.
    fn shifted(&self, share: f64) -> Self {
        let shift = |expr: &Expr| {
            expr.substitute(&|symbol| match symbol {
                Symbol::Coordinate(axis) => Some(Expr::coordinate(axis) + share * offset(axis)),
                _ => None,
            })
        };
        Semiconductor {
            temperature: shift(&self.temperature),
            affinity: shift(&self.affinity),
            band_gap: shift(&self.band_gap),
            states: self.states.each_ref().map(shift),
            mobilities: self.mobilities.each_ref().map(shift),
            doping: shift(&self.doping),
            is_degenerate: self.is_degenerate,
        }
    }

    /// Adds a contact with a metal at some voltage through which carriers pass as fast as they
    /// arrive with their thermal velocity.
    pub fn add_emission(
        &self,
        problem: &mut Problem,
        region: Region,
        potentials: &Potentials,
        voltage: &Expr,
    ) {
        let thermal = thermal_voltage(&self.temperature);
        for carrier in [0, 1] {
            // The effective mass follows from the density of states.
            let states = (&self.states[carrier] / 2.0).pow(2.0 / 3.0);
            let energy = BOLTZMANN * &self.temperature;
            let mass = PLANCK * PLANCK * states / (2.0 * std::f64::consts::PI * &energy);
            let velocity = (energy / (2.0 * std::f64::consts::PI * mass)).sqrt();
            let field = potentials.carriers[carrier];
            let sign = [-1.0, 1.0][carrier];
            let half = sign * (field.value(0) - voltage) / (2.0 * &thermal);
            let [density, _] = self.log_density(potentials, carrier);
            // The difference to the density with the potential of the metal.
            let excess = 2.0 * sinh(&half) * (density - half).exp();
            let leaving = CHARGES[carrier] * velocity * excess;
            problem.add_term(region, field.value_slot(0), leaving);
        }
    }

    /// Adds a surface where pairs disappear, with the velocities of electrons and holes.
    pub fn add_surface_recombination(
        &self,
        problem: &mut Problem,
        region: Region,
        potentials: &Potentials,
        velocities: &[Expr; 2],
    ) {
        let intrinsic = self.intrinsic_density();
        let densities = [0, 1].map(|carrier| self.density(potentials, carrier));
        let slowness = (&densities[0] + &intrinsic) / &velocities[1]
            + (&densities[1] + &intrinsic) / &velocities[0];
        let lost = self.excess(potentials) / slowness;
        for (field, charge) in potentials.carriers.into_iter().zip(CHARGES) {
            problem.add_term(region, field.value_slot(0), charge * &lost);
        }
    }
}

/// Adds the electric field in a domain, whose charges have to be added.
pub fn add_dielectric(
    problem: &mut Problem,
    domain: DomainId,
    potential: Field,
    permittivity: &Expr,
) {
    for axis in 0..problem.dimension() {
        let flux = VACUUM_PERMITTIVITY * permittivity * potential.derivative(0, axis);
        let slot = potential.derivative_slot(0, axis);
        problem.add_term(Region::Domain(domain), slot, flux);
    }
}

/// An expression with the values at the neighbor.
fn to_neighbor(expr: &Expr) -> Expr {
    expr.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        _ => None,
    })
}
