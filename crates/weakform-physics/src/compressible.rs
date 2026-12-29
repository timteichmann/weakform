//! Compressible flow with a discontinuous Galerkin method.
//!
//! One discontinuous field holds the conserved quantities per volume: density,
//! momentum along each axis, and total energy. Shocks are captured without
//! oscillations by [`Element::Constant`](weakform_fem::Element::Constant);
//! [`Element::DiscontinuousLinear`](weakform_fem::Element::DiscontinuousLinear)
//! is more accurate, but needs [`add_shock_capturing`] at strong shocks.
//!
//! With [`Element::Linear`](weakform_fem::Element::Linear), balances of the control volumes
//! around the vertices describe the flow instead, see [`GasRegions::volumes`]. They capture
//! shocks of any strength.

use weakform_fem::{
    BoundaryId, Coordinates, DomainId, Field, Problem, Region, cell_metric, cell_size, offset,
};
use weakform_symbolic::{Expr, sum};

use crate::caloric::{PureGas, power};
use crate::mixture::Substance;
use crate::turbulence::steepest_slope;
use crate::volumes::{between, bounded_change_to_face, other_side};

/// An ideal gas, or a mixture of them.
#[derive(Clone, Debug)]
pub struct Gas {
    /// All that is not one of the others.
    pub main: PureGas,
    /// Substances with properties of their own, given by their mass per volume. The gas then
    /// needs control volumes, and [`Substance`] describes the transport of each.
    pub parts: Vec<(Field, PureGas)>,
    /// Typical density, which should be close to that of the flow.
    ///
    /// The unknowns are stored relative to this and the typical speed. Otherwise,
    /// their size would depend on the units, and the equations could not be solved
    /// accurately.
    pub typical_density: f64,
    /// Typical speed, such as the speed of sound.
    pub typical_speed: f64,
}

/// Conserved quantities at a point with those derived from them.
struct FlowState {
    conserved: Vec<Expr>,
    velocity: Vec<Expr>,
    /// Velocity relative to the mesh.
    relative: Vec<Expr>,
    pressure: Expr,
    temperature: Expr,
    /// The mass of each substance compared to that of the mixture.
    shares: Vec<Expr>,
    /// Ratio of the heat capacities at constant pressure and volume.
    ratio: Expr,
}

/// Small changes of the conserved quantities, and of the mass of each substance per volume.
struct Change {
    conserved: Vec<Expr>,
    parts: Vec<Expr>,
}

/// Which change of the fields is meant.
#[derive(Clone, Copy)]
enum Slope {
    /// On the way to the other volume at a face.
    Ahead,
    /// Per length along an axis.
    Along(usize),
}

impl FlowState {
    /// What changes linearly between control volumes: density, velocity and pressure.
    ///
    /// In mixtures, the temperature replaces the density. Where different gases with the same
    /// temperature and pressure meet, both then stay the same.
    fn variables(&self) -> Vec<Expr> {
        let first = match self.shares.is_empty() {
            true => &self.conserved[0],
            false => &self.temperature,
        };
        let mut values = vec![first.clone()];
        values.extend(self.velocity.iter().cloned());
        values.push(self.pressure.clone());
        values
    }

    /// The change of the velocity.
    fn change_of_velocity(&self, change: &Change) -> Vec<Expr> {
        let change = &change.conserved;
        let momentum = self.velocity.iter().zip(&change[1..]);
        momentum
            .map(|(u, m)| (m - u * &change[0]) / &self.conserved[0])
            .collect()
    }

    /// The change of the internal energy per volume.
    fn change_of_energy(&self, change: &Change) -> Expr {
        let change = &change.conserved;
        let momentum = self.velocity.iter().zip(&change[1..]);
        let kinetic = sum(momentum.map(|(u, m)| u * (m - 0.5 * u * &change[0])));
        &change[change.len() - 1] - kinetic
    }

    fn change_of_temperature(&self, gas: &Gas, change: &Change) -> Expr {
        // More gas with the same temperature contains more energy.
        let energy = gas.change_by_mass(change, &|pure| pure.energy(&self.temperature));
        let capacity = &self.conserved[0] * gas.heat_capacity(&self.temperature, &self.shares);
        (self.change_of_energy(change) - energy) / capacity
    }

    fn change_of_pressure(&self, gas: &Gas, change: &Change) -> Expr {
        if gas.is_simple() {
            return (&self.ratio - 1.0) * self.change_of_energy(change);
        }
        let denser = gas.change_by_mass(change, &|pure| pure.gas_constant.into());
        let constant = gas.gas_constant(&self.shares);
        &self.temperature * denser
            + &self.conserved[0] * constant * self.change_of_temperature(gas, change)
    }

    /// The square of the speed of sound.
    fn squared_sound(&self) -> Expr {
        &self.ratio * &self.pressure / &self.conserved[0]
    }

    /// The internal energy per volume.
    fn energy(&self) -> Expr {
        let last = self.conserved.len() - 1;
        let momentum = self.conserved[1..last].iter().zip(&self.velocity);
        &self.conserved[last] - 0.5 * sum(momentum.map(|(m, u)| m * u))
    }
}

/// A gas in a control volume next to a face.
struct VolumeState {
    state: FlowState,
    /// The changes on the way to the other volume, if the gradients were the same everywhere.
    ahead: Change,
    /// That of the pressure.
    gradient: Vec<Expr>,
}

impl VolumeState {
    /// The change of the pressure over the size of the volume along the gradient, compared to
    /// the pressure.
    ///
    /// Over the length of thin cells, the slightest gradient across them would look like a
    /// shock.
    fn jump(&self) -> Expr {
        jump(&self.state.pressure, &self.gradient)
    }
}

/// The change of a pressure over the size of the current cell along its gradient, compared to
/// the pressure.
fn jump(pressure: &Expr, gradient: &[Expr]) -> Expr {
    /// Avoids a root without a slope.
    const TINY: f64 = 1e-12;
    let squares = inverse_metric(gradient.len());
    let rows = squares.iter().zip(gradient);
    let square = sum(rows.map(|(row, slope)| {
        let along = row.iter().zip(gradient);
        slope * sum(along.map(|(square, slope)| square * slope))
    }));
    // Edges have a length of two by this metric.
    (4.0 * square / pressure.pow(2.0) + TINY).sqrt()
}

/// Changes of the pressure per volume, compared to its size, at which a shock begins to count
/// as one and at which it does so completely.
const SHOCK: [f64; 2] = [0.1, 0.4];

/// The movement of a mesh through which a gas flows.
#[derive(Clone, Debug)]
pub struct MeshMotion {
    pub velocity: Vec<Expr>,
    /// How fast volumes grow, relative to their size.
    pub expansion: Expr,
    /// The same for control volumes.
    pub growth: Expr,
    /// The velocity of the faces of control volumes along their normal, beyond the mean of
    /// those of the vertices on both sides.
    pub swept: Expr,
}

impl MeshMotion {
    /// The movement of the faces of control volumes, or of the boundary of cells. It has the
    /// same value on both sides.
    fn of_faces(&self, region: Region) -> Self {
        let velocity = self.velocity.iter().enumerate();
        let velocity = velocity.map(|(axis, w)| {
            let mean = match region {
                Region::VolumeFaces(_) => (w + other_side(w)) / 2.0,
                Region::VolumeSides(..) => w.clone(),
                _ => return w.clone(),
            };
            mean + &self.swept * Expr::normal(axis)
        });
        MeshMotion {
            velocity: velocity.collect(),
            ..self.clone()
        }
    }

    /// The change in time of what a moving control volume contains, per volume.
    pub(crate) fn change_in_volumes(motion: Option<&Self>, field: Field, component: usize) -> Expr {
        // The rate is that at the vertex, which moves.
        let rate = field.rate(component);
        match motion {
            Some(motion) => rate + &motion.growth * field.value(component),
            None => rate,
        }
    }

    /// The change in time of what a moving volume contains, per volume, for a field that
    /// belongs to a volume.
    pub(crate) fn change(motion: Option<&Self>, field: Field, component: usize) -> Expr {
        let rate = field.rate(component);
        let Some(motion) = motion else {
            return rate;
        };
        // The rate is that at a fixed place.
        let along = motion.velocity.iter().enumerate();
        let along = sum(along.map(|(axis, w)| w * field.derivative(component, axis)));
        rate + along + &motion.expansion * field.value(component)
    }
}

impl Gas {
    /// The unit in which a conserved quantity of a flow is stored.
    fn unit(&self, flow: Field, quantity: usize) -> f64 {
        self.typical_density
            * match quantity {
                0 => 1.0,
                _ if quantity + 1 == flow.components() => self.typical_speed.powi(2),
                _ => self.typical_speed,
            }
    }

    /// A conserved quantity of a flow.
    pub fn value(&self, flow: Field, quantity: usize) -> Expr {
        self.unit(flow, quantity) * flow.value(quantity)
    }

    /// The derivative of the density along an axis.
    pub(crate) fn slope_of_density(&self, flow: Field, axis: usize) -> Expr {
        self.unit(flow, 0) * flow.derivative(0, axis)
    }

    /// The values of the field for given conserved quantities.
    pub fn stored(&self, flow: Field, conserved: &[Expr]) -> Vec<Expr> {
        let quantities = conserved.iter().enumerate();
        quantities
            .map(|(i, value)| value / self.unit(flow, i))
            .collect()
    }

    /// Whether nothing depends on the temperature or the composition.
    fn is_simple(&self) -> bool {
        self.parts.is_empty() && self.main.is_constant()
    }

    /// The mean of something that all substances have per mass.
    fn mean(&self, shares: &[Expr], of: &dyn Fn(&PureGas) -> Expr) -> Expr {
        let main = of(&self.main);
        let parts = self.parts.iter().zip(shares);
        let others = sum(parts.map(|((_, part), share)| share * (of(part) - &main)));
        main + others
    }

    /// The change of something that all substances have per mass by that of their masses.
    fn change_by_mass(&self, change: &Change, of: &dyn Fn(&PureGas) -> Expr) -> Expr {
        let main = of(&self.main);
        let parts = self.parts.iter().zip(&change.parts);
        let others = sum(parts.map(|((_, part), mass)| mass * (of(part) - &main)));
        &change.conserved[0] * main + others
    }

    /// The gas constant of a mixture with given shares of the substances in the mass.
    pub fn gas_constant(&self, shares: &[Expr]) -> Expr {
        self.mean(shares, &|pure| pure.gas_constant.into())
    }

    /// The heat capacity per mass at constant volume.
    fn heat_capacity(&self, temperature: &Expr, shares: &[Expr]) -> Expr {
        self.mean(shares, &|pure| pure.heat_capacity(temperature))
    }

    /// Internal energy per mass.
    fn energy(&self, temperature: &Expr, shares: &[Expr]) -> Expr {
        self.mean(shares, &|pure| pure.energy(temperature))
    }

    /// Internal energy and the work to make room for the gas, per mass.
    fn enthalpy(&self, temperature: &Expr, shares: &[Expr]) -> Expr {
        self.energy(temperature, shares) + self.gas_constant(shares) * temperature
    }

    /// The enthalpy per mass of each substance beyond that of the main gas.
    pub(crate) fn enthalpies(&self, temperature: &Expr) -> Vec<Expr> {
        let of = |pure: &PureGas| pure.energy(temperature) + pure.gas_constant * temperature;
        let parts = self.parts.iter();
        parts.map(|(_, part)| of(part) - of(&self.main)).collect()
    }

    /// The temperature at which a gas has some internal energy per mass.
    fn temperature_with(&self, energy: &Expr, shares: &[Expr]) -> Expr {
        /// Newton's method doubles the number of digits with each iteration. The first value
        /// is less than twice as large or small as the last one, and capacities change much
        /// less than the temperature.
        const ITERATIONS: usize = 4;
        let typical = self.mean(shares, &|pure| pure.typical_capacity().into());
        let mut temperature = energy / typical;
        let is_constant = |pure: &PureGas| pure.is_constant();
        if is_constant(&self.main) && self.parts.iter().all(|(_, part)| is_constant(part)) {
            return temperature;
        }
        for _ in 0..ITERATIONS {
            let missing = energy - self.energy(&temperature, shares);
            temperature = &temperature + missing / self.heat_capacity(&temperature, shares);
        }
        temperature
    }

    /// The ratio of the heat capacities at constant pressure and volume.
    fn ratio(&self, temperature: &Expr, shares: &[Expr]) -> Expr {
        match self.constant_ratio() {
            Some(ratio) => ratio.into(),
            None => 1.0 + self.gas_constant(shares) / self.heat_capacity(temperature, shares),
        }
    }

    /// The same if it does not depend on anything.
    fn constant_ratio(&self) -> Option<f64> {
        self.is_simple().then(|| self.main.ratio(0.0))
    }

    /// Conserved quantities for a given density, velocity and pressure, and the shares of the
    /// substances with properties of their own in the mass.
    pub fn conserved(
        &self,
        density: &Expr,
        velocity: &[Expr],
        pressure: &Expr,
        shares: &[Expr],
    ) -> Vec<Expr> {
        let mut result = vec![density.clone()];
        result.extend(velocity.iter().map(|u| density * u));
        let kinetic = 0.5 * density * sum(velocity.iter().map(|u| u.pow(2.0)));
        let energy = match self.constant_ratio() {
            Some(ratio) => pressure / (ratio - 1.0),
            None => {
                let temperature = pressure / (density * self.gas_constant(shares));
                density * self.energy(&temperature, shares)
            }
        };
        result.push(energy + kinetic);
        result
    }

    /// Density, velocity and pressure of a flow.
    pub fn primitive(&self, flow: Field) -> (Expr, Vec<Expr>, Expr) {
        let state = self.inside(flow, None);
        (state.conserved[0].clone(), state.velocity, state.pressure)
    }

    pub fn temperature(&self, flow: Field) -> Expr {
        self.inside(flow, None).temperature
    }

    /// The speed of sound.
    pub fn sound(&self, flow: Field) -> Expr {
        self.inside(flow, None).squared_sound().sqrt()
    }

    /// The heat capacity per mass at constant pressure.
    pub fn heat_capacity_at_pressure(&self, flow: Field) -> Expr {
        let state = self.inside(flow, None);
        self.heat_capacity(&state.temperature, &state.shares) + self.gas_constant(&state.shares)
    }

    /// The shares of the substances with properties of their own in the mass.
    pub fn shares(&self, flow: Field) -> Vec<Expr> {
        self.inside(flow, None).shares
    }

    fn state(
        &self,
        conserved: Vec<Expr>,
        shares: Vec<Expr>,
        motion: Option<&MeshMotion>,
    ) -> FlowState {
        let last = conserved.len() - 1;
        let density = &conserved[0];
        let velocity: Vec<Expr> = conserved[1..last].iter().map(|m| m / density).collect();
        let momentum = conserved[1..last].iter();
        let kinetic = 0.5 * sum(momentum.zip(&velocity).map(|(m, u)| m * u));
        let energy = &conserved[last] - kinetic;
        let constant = self.gas_constant(&shares);
        let (pressure, temperature) = match self.constant_ratio() {
            Some(ratio) => {
                let pressure = (ratio - 1.0) * energy;
                let temperature = &pressure / (density * constant);
                (pressure, temperature)
            }
            None => {
                let temperature = self.temperature_with(&(energy / density), &shares);
                (density * constant * &temperature, temperature)
            }
        };
        FlowState {
            relative: relative(&velocity, motion),
            ratio: self.ratio(&temperature, &shares),
            conserved,
            velocity,
            pressure,
            temperature,
            shares,
        }
    }

    /// The state with a given density, velocity and pressure.
    fn known_state(
        &self,
        (density, velocity, pressure): (&Expr, Vec<Expr>, Expr),
        shares: Vec<Expr>,
        motion: Option<&MeshMotion>,
    ) -> FlowState {
        let temperature = &pressure / (density * self.gas_constant(&shares));
        FlowState {
            conserved: self.conserved(density, &velocity, &pressure, &shares),
            relative: relative(&velocity, motion),
            ratio: self.ratio(&temperature, &shares),
            velocity,
            pressure,
            temperature,
            shares,
        }
    }

    /// Flux of all conserved quantities along each axis, relative to the mesh.
    fn flux(&self, state: &FlowState) -> Vec<Vec<Expr>> {
        let last = state.conserved.len() - 1;
        (0..=last)
            .map(|quantity| {
                state
                    .velocity
                    .iter()
                    .enumerate()
                    .map(|(axis, u)| {
                        let transported = &state.conserved[quantity] * &state.relative[axis];
                        if quantity == axis + 1 {
                            transported + &state.pressure
                        } else if quantity == last {
                            transported + &state.pressure * u
                        } else {
                            transported
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// Speed of the fastest wave through a facet.
    fn wave_speed(&self, state: &FlowState) -> Expr {
        through(&state.relative).abs() + state.squared_sound().sqrt()
    }

    /// Flux through a facet between two different states (Rusanov).
    fn facet_flux(&self, inside: &FlowState, outside: &FlowState) -> Vec<Expr> {
        let speed = self.wave_speed(inside).max(&self.wave_speed(outside));
        let (left, right) = (self.flux(inside), self.flux(outside));
        (0..left.len())
            .map(|i| {
                let jump = &inside.conserved[i] - &outside.conserved[i];
                0.5 * (through(&left[i]) + through(&right[i]) + &speed * jump)
            })
            .collect()
    }

    /// How much slopes on both sides of a facet are flattened, compared to the square of the
    /// size of the cell along them, see [`add_shock_capturing`].
    pub(crate) fn shock_strength(&self, flow: Field, motion: Option<&MeshMotion>) -> Expr {
        /// Jumps of the pressure, compared to its size, below which less and less is flattened.
        const WEAK: f64 = 0.1;
        let (inside, outside) = (self.inside(flow, motion), self.outside(flow, motion));
        let speed = self.wave_speed(&inside).max(&self.wave_speed(&outside));
        let jump = (&inside.pressure - &outside.pressure).abs();
        let lower = inside.pressure.min(&outside.pressure);
        let jump = jump / lower;
        speed * jump.pow(2.0) / (&jump + WEAK)
    }

    /// The mass that flows through a facet inside the gas, per area and time.
    pub(crate) fn mass_flux(&self, flow: Field, place: &GasRegions) -> Expr {
        let motion = place.motion_of_faces();
        let motion = motion.as_ref();
        let flux = match place.has_volumes() {
            true => self.face_flux(flow, motion),
            false => self.facet_flux(&self.inside(flow, motion), &self.outside(flow, motion)),
        };
        flux[0].clone()
    }

    /// Flux through the face between two control volumes.
    ///
    /// Density, velocity and pressure change linearly up to the face, as far as this leads
    /// to no values beyond those of both volumes.
    fn face_flux(&self, flow: Field, motion: Option<&MeshMotion>) -> Vec<Expr> {
        let inside = VolumeState {
            state: self.inside(flow, motion),
            ahead: self.change(flow, false, Slope::Ahead),
            gradient: self.slopes_of_pressure(flow, false),
        };
        let outside = VolumeState {
            state: self.outside(flow, motion),
            ahead: self.change(flow, true, Slope::Ahead),
            gradient: self.slopes_of_pressure(flow, true),
        };
        // The state as far behind each volume as the other one is ahead of it. Slopes are known
        // for what is conserved, and to linearize the pressure and the velocity would make them
        // several times too large at shocks, which would then disturb what flows towards them.
        let here = inside.state.variables();
        let there = outside.state.variables();
        let before = self.beyond(&inside, &outside.state, -2.0).variables();
        let after = self.beyond(&outside, &inside.state, 2.0).variables();
        let half = |low: &[Expr], high: &[Expr]| -> Vec<Expr> {
            let pairs = low.iter().zip(high);
            pairs.map(|(low, high)| 0.5 * (high - low)).collect()
        };
        let (mut ahead, mut other_ahead) = (half(&before, &there), half(&here, &after));
        let last = here.len() - 1;
        // Where the velocity changes a lot across layers, the energy of its change would pass for
        // a change of the pressure, which the linear one does not contain.
        for (change, volume) in [(&mut ahead, &inside), (&mut other_ahead, &outside)] {
            let linear = volume.state.change_of_pressure(self, &volume.ahead);
            change[last] = smaller(&change[last], &linear);
        }
        /// The same as [`SHOCK`] for changes through this face alone, which leave no slopes.
        const STEEP: [f64; 2] = [0.05, 0.2];
        // Halfway through a shock or a strong expansion, the gradient can vanish.
        let (pressure, other) = (&here[last], &there[last]);
        let jump = (other - pressure).abs() / pressure.min(other);
        let shock = inside.jump().max(&outside.jump()).max(&(0.4 * jump));
        // The pressure hardly changes across thin layers along walls, which need this most.
        let sharpness = (1.0 - &shock / SHOCK[0]).max(&Expr::constant(0.0));
        /// Differences below this part of the smaller value may cause slight oscillations, at
        /// shocks and far from them. Layers would become thicker with less, as their curvature
        /// would count as an extreme.
        const NEGLIGIBLE: [f64; 2] = [0.01, 0.1];
        let negligible = NEGLIGIBLE[0] + (NEGLIGIBLE[1] - NEGLIGIBLE[0]) * &sharpness;
        let small = |i: usize| {
            let size = match i {
                _ if i == 0 || i == last => here[i].min(&there[i]).pow(2.0),
                _ => {
                    let (own, other) = (&inside.state, &outside.state);
                    own.squared_sound().min(&other.squared_sound())
                }
            };
            negligible.pow(2.0) * size
        };
        let shock = part_between(&shock, SHOCK);
        let shares = self.shares_at_face(flow);
        let sides = [
            (&inside.state, &here, &ahead, 1.0),
            (&outside.state, &there, &other_ahead, -1.0),
        ];
        // With slopes inside, a shock across irregular cells would not come to rest and disturb
        // the gas ahead of it. Only what changes through this face counts, as layers along walls
        // need their slopes below a shock as well.
        let across = (other - pressure).abs();
        let widest = across.max(&ahead[last].abs()).max(&other_ahead[last].abs());
        let kept = 1.0 - part_between(&(widest / pressure.min(other)), STEEP);
        let mut shares = shares.into_iter();
        let [near, far] = sides.map(|(state, values, ahead, sign)| {
            let mut changes: Vec<Expr> = (0..=last)
                .map(|i| {
                    let difference = &there[i] - &here[i];
                    bounded_change_to_face(&difference, &ahead[i], &small(i), &sharpness)
                })
                .collect();
            for change in &mut changes {
                *change = &*change * &kept;
            }
            // What enters or leaves must not take more than the volume has. So states that
            // differ by the same in the opposite way need a density and a pressure as well.
            // This holds if both change by up to half of their values and the energy of the
            // additional velocity stays below a sixth of the internal one. In smooth flows,
            // only parts of third order are taken away.
            for i in [0, last] {
                let share = (&changes[i] / &values[i]).pow(2.0);
                changes[i] = &changes[i] / (1.0 + share);
            }
            let squares = sum(changes[1..last].iter().map(|u| u.pow(2.0)));
            let kinetic = 0.5 * &state.conserved[0] * squares;
            let share = kinetic * (&state.ratio - 1.0) / &values[last];
            for change in &mut changes[1..last] {
                *change = &*change / (1.0 + 3.0 * &share);
            }
            let changed = values.iter().zip(&changes);
            let values: Vec<Expr> = changed.map(|(v, change)| v + sign * change).collect();
            let shares = shares.next().expect("one for each side");
            let (velocity, pressure) = (values[1..last].to_vec(), values[last].clone());
            let density = match shares.is_empty() {
                true => values[0].clone(),
                false => &pressure / (self.gas_constant(&shares) * &values[0]),
            };
            self.known_state((&density, velocity, pressure), shares, motion)
        });
        let [near, far] = self.without_compression([near, far], &(1.0 - &sharpness), motion);
        self.sharp_flux(&near, &far, &shock)
    }

    /// Brings the velocities through a face on both sides of it closer together in slow flows.
    ///
    /// Sound would otherwise even them out as if they were large compared to its speed, which
    /// takes away the more energy the slower the gas is. The difference is multiplied by the
    /// ratio of both speeds, only that through the face. Nothing changes as far as `steepness`
    /// approaches one.
    fn without_compression(
        &self,
        sides: [FlowState; 2],
        steepness: &Expr,
        motion: Option<&MeshMotion>,
    ) -> [FlowState; 2] {
        /// Avoids a root without a slope in gas at rest.
        const TINY: f64 = 1e-12;
        let speed = |state: &FlowState| {
            let squares = sum(state.relative.iter().map(|u| u.pow(2.0)));
            squares / state.squared_sound()
        };
        let speed = (speed(&sides[0]).max(&speed(&sides[1])) + TINY).sqrt();
        let kept = speed.max(steepness).min(&Expr::constant(1.0));
        let changes = sides[0].velocity.iter().zip(&sides[1].velocity);
        let changes: Vec<Expr> = changes.map(|(a, b)| b - a).collect();
        let taken = 0.5 * (1.0 - kept) * through(&changes);
        let mut sign = 1.0;
        sides.map(|state| {
            let axes = state.velocity.iter().enumerate();
            let velocity: Vec<Expr> = axes
                .map(|(axis, u)| u + sign * &taken * Expr::normal(axis))
                .collect();
            let known = (&state.conserved[0], velocity, state.pressure);
            sign = -1.0;
            self.known_state(known, state.shares, motion)
        })
    }

    /// The state that differs from that of the other volume by some multiple of the change
    /// between both according to the slopes in this one.
    ///
    /// It is closer to the state in this volume if there would be too little of anything.
    /// Mixtures of both with the same pressure and temperature then keep them.
    fn beyond(&self, volume: &VolumeState, other: &FlowState, factor: f64) -> FlowState {
        /// Least density and internal energy, compared to those in the volume, and how much
        /// of a substance may be missing.
        const LEAST: f64 = 1e-2;
        let own = &volume.state;
        let last = own.conserved.len() - 1;
        let changes = other.conserved.iter().zip(&volume.ahead.conserved);
        let far: Vec<Expr> = changes.map(|(a, b)| a + factor * b).collect();
        let amounts = |state: &FlowState| -> Vec<Expr> {
            let shares = state.shares.iter();
            shares.map(|share| share * &state.conserved[0]).collect()
        };
        let own_amounts = amounts(own);
        let far_amounts = amounts(other).into_iter().zip(&volume.ahead.parts);
        let far_amounts: Vec<Expr> = far_amounts.map(|(a, b)| a + factor * b).collect();

        // The part of the way that leaves enough.
        let density = &own.conserved[0];
        let part = |available: &Expr, loss: &Expr| available / loss.max(available);
        let mut way = part(&((1.0 - LEAST) * density), &(density - &far[0]));
        let mut losses: Vec<(Expr, Expr)> = own_amounts
            .iter()
            .zip(&far_amounts)
            .map(|(own, far)| (own.clone(), own - far))
            .collect();
        if !losses.is_empty() {
            let rest = density - sum(own_amounts.iter().cloned());
            let far_rest = &far[0] - sum(far_amounts.iter().cloned());
            losses.push((rest.clone(), rest - far_rest));
        }
        for (amount, loss) in &losses {
            let amount = amount.max(&Expr::constant(0.0)) + LEAST * density;
            way = way.min(&part(&amount, loss));
        }

        let between = |own: &Expr, far: &Expr| own + &way * (far - own);
        let pairs = own.conserved.iter().zip(&far);
        let mut conserved: Vec<Expr> = pairs.map(|(a, b)| between(a, b)).collect();
        let density = conserved[0].clone();
        let kinetic = 0.5 * sum(conserved[1..last].iter().map(|m| m.pow(2.0))) / &density;
        let energy = (&conserved[last] - &kinetic).max(&(LEAST * own.energy()));
        conserved[last] = kinetic + energy;
        let shares = own_amounts.iter().zip(&far_amounts);
        let shares = shares.map(|(a, b)| between(a, b) / &density).collect();
        self.state(conserved, shares, None)
    }

    /// The shares of the substances on both sides of a face between control volumes, as they
    /// are carried through it.
    fn shares_at_face(&self, flow: Field) -> [Vec<Expr>; 2] {
        let mut result = [Vec::new(), Vec::new()];
        for &(concentration, _) in &self.parts {
            let substance = Substance {
                flow,
                gas: self,
                concentration,
                negligible: None,
            };
            let sides = substance.fractions_at_face();
            for (shares, share) in result.iter_mut().zip(sides) {
                shares.push(share);
            }
        }
        result
    }

    /// Changes of all that is conserved, on one side of a facet.
    fn change(&self, flow: Field, is_other: bool, slope: Slope) -> Change {
        let change = |field: Field, component: usize| match (slope, is_other) {
            (Slope::Ahead, false) => field.ahead(component),
            (Slope::Ahead, true) => field.neighbor_ahead(component),
            (Slope::Along(axis), false) => field.derivative(component, axis),
            (Slope::Along(axis), true) => field.neighbor_derivative(component, axis),
        };
        let quantities = 0..flow.components();
        let parts = self.parts.iter();
        Change {
            conserved: quantities
                .map(|i| self.unit(flow, i) * change(flow, i))
                .collect(),
            parts: parts.map(|&(field, _)| change(field, 0)).collect(),
        }
    }

    /// Derivatives of the pressure along each axis in a control volume.
    fn slopes_of_pressure(&self, flow: Field, is_other: bool) -> Vec<Expr> {
        let state = match is_other {
            true => self.outside(flow, None),
            false => self.inside(flow, None),
        };
        let axes = 0..flow.components() - 2;
        let slope = |axis| {
            let change = self.change(flow, is_other, Slope::Along(axis));
            state.change_of_pressure(self, &change)
        };
        axes.map(slope).collect()
    }

    /// Flux through a face between two states that takes all waves between them into account
    /// (HLLEM).
    ///
    /// This is unstable along strong shocks. The contact between both states is therefore smeared
    /// as far as `shock` approaches one.
    fn sharp_flux(&self, inside: &FlowState, outside: &FlowState, shock: &Expr) -> Vec<Expr> {
        let zero = Expr::constant(0.0);
        let last = inside.conserved.len() - 1;
        let [root, other_root] = [inside, outside].map(|state| state.conserved[0].sqrt());
        let weight = &other_root / (&root + &other_root);
        let mean = |a: &Expr, b: &Expr| a + &weight * (b - a);
        let velocities = inside.velocity.iter().zip(&outside.velocity);
        let velocity: Vec<Expr> = velocities.map(|(a, b)| mean(a, b)).collect();
        let relative = mean(&through(&inside.relative), &through(&outside.relative));
        let enthalpy =
            |state: &FlowState| (&state.conserved[last] + &state.pressure) / &state.conserved[0];
        let kinetic = 0.5 * sum(velocity.iter().map(|u| u.pow(2.0)));
        let warmth = mean(&enthalpy(inside), &enthalpy(outside)) - &kinetic;
        let squared = match self.constant_ratio() {
            Some(ratio) => (ratio - 1.0) * &warmth,
            None => {
                let changes = inside.velocity.iter().zip(&outside.velocity);
                let squares = sum(changes.map(|(a, b)| (b - a).pow(2.0)));
                let ratio = mean(&inside.ratio, &outside.ratio);
                // The mean of the enthalpies would contain the same.
                mean(&inside.squared_sound(), &outside.squared_sound())
                    + 0.5 * (ratio - 1.0) * &weight * (1.0 - &weight) * squares
            }
        };
        let sound = squared.sqrt();
        let own_sound = |state: &FlowState| state.squared_sound().sqrt();
        let slowest = (through(&inside.relative) - own_sound(inside))
            .min(&(&relative - &sound))
            .min(&zero);
        let fastest = (through(&outside.relative) + own_sound(outside))
            .max(&(&relative + &sound))
            .max(&zero);
        // A contact then moves with the gas and only takes what comes from upstream.
        let still = match self.parts.is_empty() {
            true => &sound / (&sound + relative.abs()),
            false => {
                // The outer waves have other speeds if sound is not equally fast on both
                // sides. Substances must be carried by the same rule as their energy.
                const TINY: f64 = 1e-12;
                let onwards = relative.max(&zero) / (&fastest + TINY * &sound);
                let backwards = relative.min(&zero) / (&slowest - TINY * &sound);
                1.0 - onwards - backwards
            }
        };
        let kept = (1.0 - shock) * still;

        // The parts of the jump that move with the gas: density, and velocity along the face.
        let density = &root * &other_root;
        let jump = |i: usize| &outside.conserved[i] - &inside.conserved[i];
        let rise = &outside.pressure - &inside.pressure;
        let lighter = jump(0) - &rise / &squared;
        let changes = inside.velocity.iter().zip(&outside.velocity);
        let changes: Vec<Expr> = changes.map(|(a, b)| b - a).collect();
        let normal = through(&changes);
        let sliding = changes.iter().enumerate();
        let sliding: Vec<Expr> = sliding
            .map(|(axis, change)| &density * (change - &normal * Expr::normal(axis)))
            .collect();
        let mut carried = vec![lighter.clone()];
        carried.extend(velocity.iter().zip(&sliding).map(|(u, s)| &lighter * u + s));
        let work = sum(velocity.iter().zip(&sliding).map(|(u, s)| u * s));
        carried.push(&lighter * kinetic + work);
        if !self.is_simple() {
            // Different gases with the same pressure differ in their energy, which sound
            // changes like that of one gas.
            let stored = outside.energy() - inside.energy() - rise * warmth / &squared;
            carried[last] = &carried[last] + stored;
        }

        let (left, right) = (self.flux(inside), self.flux(outside));
        let range = &fastest - &slowest;
        (0..=last)
            .map(|i| {
                let waves = &slowest * &fastest * (jump(i) - &kept * &carried[i]);
                (&fastest * through(&left[i]) - &slowest * through(&right[i]) + waves) / &range
            })
            .collect()
    }

    /// How much higher the pressure is where it counts for a part of a wall than at the center of
    /// the volume, see [`Region::VolumeSides`].
    fn rise_along_wall(&self, flow: Field, region: Region) -> Expr {
        if !matches!(region, Region::VolumeSides(..)) {
            return 0.0.into();
        }
        let quantities = 0..flow.components();
        let axes = || 0..flow.components() - 2;
        let there = |field: Field, i: usize| {
            field.value(i) + sum(axes().map(|axis| field.derivative(i, axis) * offset(axis)))
        };
        let conserved: Vec<Expr> = quantities
            .map(|i| self.unit(flow, i) * there(flow, i))
            .collect();
        let parts = self.parts.iter();
        let shares = parts
            .map(|(field, _)| there(*field, 0) / &conserved[0])
            .collect();
        let pressure = self.inside(flow, None).pressure;
        let rise = self.state(conserved, shares, None).pressure - &pressure;
        // A shock at the wall must not push what is ahead of it.
        let steepness = jump(&pressure, &self.slopes_of_pressure(flow, false)) / SHOCK[0];
        rise * (1.0 - steepness).max(&Expr::constant(0.0))
    }

    /// Flux to a given state beyond a boundary, or to a wall that moves with the mesh.
    fn boundary_flux(
        &self,
        flow: Field,
        motion: Option<&MeshMotion>,
        outside: Option<(&[Expr], &[Expr])>,
    ) -> Vec<Expr> {
        let inside = self.inside(flow, motion);
        let (conserved, shares) = match outside {
            Some((conserved, shares)) => (conserved.to_vec(), shares.to_vec()),
            None => {
                // A mirror image of the flow, with the opposite velocity through the wall.
                let last = flow.components() - 1;
                let normal = &inside.conserved[0] * through(&inside.relative);
                let mut mirrored = inside.conserved.clone();
                for (axis, momentum) in mirrored[1..last].iter_mut().enumerate() {
                    *momentum = &*momentum - 2.0 * &normal * Expr::normal(axis);
                }
                if motion.is_some() {
                    // The energy of the movement is only the same as seen from the wall.
                    let kinetic = |conserved: &[Expr]| {
                        let squares = conserved[1..last].iter().map(|m| m.pow(2.0));
                        0.5 * sum(squares) / &conserved[0]
                    };
                    let change = kinetic(&mirrored) - kinetic(&inside.conserved);
                    mirrored[last] = &mirrored[last] + change;
                }
                (mirrored, inside.shares.clone())
            }
        };
        self.facet_flux(&inside, &self.state(conserved, shares, motion))
    }

    /// The state at an opening behind the wave that a given pressure sends into the gas.
    ///
    /// Gas that enters has the temperature and the shares of the surroundings, if they are
    /// given. Pressure and velocity are the same on both sides of the place where it meets the
    /// gas that was there before.
    fn behind_wave(
        &self,
        inside: &FlowState,
        (given, surroundings): (&Expr, Option<&(Expr, Vec<Expr>)>),
        motion: Option<&MeshMotion>,
    ) -> FlowState {
        /// Prevents divisions by zero and powers of negative numbers.
        const TINY: f64 = 1e-30;
        // The heat capacities hardly change on the way through the wave.
        let ratio = &inside.ratio;
        let constant = |exponent: &dyn Fn(f64) -> f64| self.constant_ratio().map(exponent);
        let zero = Expr::constant(0.0);
        let (density, pressure) = (&inside.conserved[0], &inside.pressure);
        let sound = inside.squared_sound().sqrt();
        let speed = through(&inside.relative);
        // All pressures are relative to that inside.
        let resting = surroundings.map(|(temperature, shares)| {
            let gas_constant = self.gas_constant(shares);
            (gas_constant * temperature, self.ratio(temperature, shares))
        });
        // What is left of the temperature at rest at a certain speed, at least that of sound.
        let cooled = |speed: &Expr, (square, ratio): &(Expr, Expr)| {
            let part = 1.0 - (ratio - 1.0) / (2.0 * ratio) * speed.pow(2.0) / square;
            part.max(&(2.0 / (ratio + 1.0)))
        };
        let inwards = speed.min(&zero);
        let given = match &resting {
            Some(resting) => {
                let exponent = &resting.1 / (&resting.1 - 1.0);
                let exact = constant(&|g| g / (g - 1.0));
                given * power(&cooled(&inwards, resting), &exponent, exact)
            }
            None => given / (1.0 + 0.5 * density * inwards.pow(2.0) / given),
        };
        let given = given / pressure;

        // A fan of waves stays outside from where the gas leaves with the speed of sound.
        let sonic = (2.0 + (ratio - 1.0) * &speed / &sound) / (ratio + 1.0);
        let sonic = sonic.max(&Expr::constant(1e-3)).min(&Expr::constant(1.0));
        let exponent = 2.0 * ratio / (ratio - 1.0);
        let sonic = power(&sonic, &exponent, constant(&|g| 2.0 * g / (g - 1.0)));
        let low = given.min(&Expr::constant(1.0)).max(&sonic);
        let expanded = power(
            &low,
            &(1.0 / exponent),
            constant(&|g| (g - 1.0) / (2.0 * g)),
        );
        let fan = 2.0 / (ratio - 1.0) * &sound * (1.0 - expanded);

        // A shock only moves inwards if it is stronger than one that stands still.
        let mach = speed.max(&zero) / &sound;
        let standing = 1.0 + 2.0 * ratio / (ratio + 1.0) * (mach.pow(2.0) - 1.0);
        let beyond = &given - standing;
        let enters = beyond.max(&zero) / (beyond.abs() + TINY);
        let rise = enters * (&given - 1.0).max(&zero);
        let share = (ratio - 1.0) / (ratio + 1.0);
        let high = 1.0 + &rise;
        let slowed = &sound * &rise * (2.0 / (ratio * (ratio + 1.0)) / (&high + &share)).sqrt();

        let compression = (&high + &share) / (share * &high + 1.0);
        let thinned = power(&low, &(1.0 / ratio), constant(&|g| 1.0 / g));
        let density = density * thinned * compression;
        let change = fan - slowed;
        let velocity = inside.velocity.iter().enumerate();
        let velocity: Vec<Expr> = velocity
            .map(|(axis, u)| u + &change * Expr::normal(axis))
            .collect();
        let shares = inside.shares.clone();
        let pressure = pressure * low * high;
        let (Some((temperature, outer)), Some(resting)) = (surroundings, resting) else {
            return self.known_state((&density, velocity, pressure), shares, motion);
        };
        // It enters straight, and cools down as it gains speed.
        let inwards = through(&relative(&velocity, motion)).min(&zero);
        let is_entering = -&inwards / (inwards.abs() + TINY);
        let blend = |own: &Expr, other: &Expr| own + &is_entering * (other - own);
        let straight = through(&velocity);
        let temperature = temperature * cooled(&straight, &resting);
        let entering = &pressure / (self.gas_constant(outer) * temperature);
        let density = blend(&density, &entering);
        let velocity = velocity.iter().enumerate();
        let velocity = velocity
            .map(|(axis, u)| blend(u, &(&straight * Expr::normal(axis))))
            .collect();
        let shares = shares
            .iter()
            .zip(outer)
            .map(|(own, other)| blend(own, other));
        let shares = shares.collect();
        self.known_state((&density, velocity, pressure), shares, motion)
    }

    /// The state at an opening through which gas enters that was at rest with a certain
    /// pressure and temperature.
    fn entering_state(
        &self,
        inside: &FlowState,
        (pressure, temperature, shares): (&Expr, &Expr, Vec<Expr>),
        direction: &[Expr],
        motion: Option<&MeshMotion>,
    ) -> FlowState {
        // The capacities at a temperature halfway serve for the whole expansion.
        let halfway = 0.5 * (temperature + &inside.temperature);
        let ratio = &self.ratio(&halfway, &shares);
        let constant = |exponent: &dyn Fn(f64) -> f64| self.constant_ratio().map(exponent);
        let half = (ratio - 1.0) / 2.0;
        let zero = Expr::constant(0.0);
        let gas_constant = self.gas_constant(&shares);
        let resting = ratio * &gas_constant * temperature;
        let sound = match self.constant_ratio() {
            Some(_) => inside.squared_sound().sqrt(),
            // That of the gas that enters, at the pressure inside.
            None => {
                let exponent = (ratio - 1.0) / (2.0 * ratio);
                resting.sqrt() * power(&(&inside.pressure / pressure), &exponent, None)
            }
        };
        // The wave that leaves keeps this sum. With the energy of the gas that enters, it
        // gives a quadratic equation for the speed.
        let leaving = &half * through(&inside.velocity) + sound;
        let inwards = -through(direction);
        let square = &half * inwards.pow(2.0) + 1.0;
        let root = (&square * &resting - leaving.pow(2.0)).max(&(1e-12 * &resting)) / &half;
        let speed = (root.sqrt() - &leaving * &inwards) / &square;
        let fastest = (2.0 / (ratio + 1.0) * &resting).sqrt();
        let speed = speed.max(&zero).min(&fastest);
        let cooling = 1.0 - half * speed.pow(2.0) / &resting;
        let thinner = power(
            &cooling,
            &(1.0 / (ratio - 1.0)),
            constant(&|g| 1.0 / (g - 1.0)),
        );
        let density = pressure / (gas_constant * temperature) * thinner;
        let velocity: Vec<Expr> = direction.iter().map(|d| &speed * d).collect();
        let exponent = ratio / (ratio - 1.0);
        let pressure = pressure * power(&cooling, &exponent, constant(&|g| g / (g - 1.0)));
        self.known_state((&density, velocity, pressure), shares, motion)
    }

    fn inside(&self, flow: Field, motion: Option<&MeshMotion>) -> FlowState {
        let quantities = 0..flow.components();
        let conserved: Vec<Expr> = quantities.map(|i| self.value(flow, i)).collect();
        let parts = self.parts.iter();
        let shares = parts.map(|(field, _)| field.value(0) / &conserved[0]);
        let shares = shares.collect();
        self.state(conserved, shares, motion)
    }

    fn outside(&self, flow: Field, motion: Option<&MeshMotion>) -> FlowState {
        let quantities = 0..flow.components();
        let conserved = quantities.map(|i| self.unit(flow, i) * flow.neighbor(i));
        let conserved: Vec<Expr> = conserved.collect();
        let parts = self.parts.iter();
        let shares = parts.map(|(field, _)| field.neighbor(0) / &conserved[0]);
        let shares = shares.collect();
        self.state(conserved, shares, motion)
    }
}

/// A velocity as seen from the mesh.
fn relative(velocity: &[Expr], motion: Option<&MeshMotion>) -> Vec<Expr> {
    match motion {
        Some(motion) => velocity
            .iter()
            .zip(&motion.velocity)
            .map(|(u, w)| u - w)
            .collect(),
        None => velocity.to_vec(),
    }
}

/// How much of the way between two limits a value has covered.
fn part_between(value: &Expr, [low, high]: [f64; 2]) -> Expr {
    ((value - low) / (high - low))
        .max(&Expr::constant(0.0))
        .min(&Expr::constant(1.0))
}

/// Component of a vector along the outward normal.
pub(crate) fn through(vector: &[Expr]) -> Expr {
    sum(vector
        .iter()
        .enumerate()
        .map(|(axis, v)| v * Expr::normal(axis)))
}

fn check(problem: &Problem, flow: Field) {
    assert_eq!(
        flow.components(),
        problem.dimension() + 2,
        "the field must hold density, momentum and energy"
    );
}

/// Where a gas is.
#[derive(Clone, Debug)]
pub struct GasRegions {
    /// Regions that consist of cells.
    pub cells: Vec<Region>,
    /// Regions that contain every facet between two of these cells, once from each
    /// side.
    pub facets: Vec<Region>,
    /// Regions that store the gas, which are the same as those of the cells except for
    /// control volumes.
    pub stores: Vec<Region>,
    /// How the mesh moves, if it does. The equations then need a conversion by
    /// [`MovingDomains`](crate::MovingDomains).
    pub motion: Option<MeshMotion>,
}

impl GasRegions {
    /// The gas fills the whole mesh.
    pub fn everywhere() -> Self {
        GasRegions {
            cells: vec![Region::Volume],
            facets: vec![Region::InnerFacets],
            stores: vec![Region::Volume],
            motion: None,
        }
    }

    /// The gas fills some domains, and balances of control volumes describe it.
    pub fn volumes(domains: &[DomainId], motion: Option<MeshMotion>) -> Self {
        GasRegions {
            cells: domains.iter().map(|&id| Region::Domain(id)).collect(),
            facets: domains.iter().map(|&id| Region::VolumeFaces(id)).collect(),
            stores: domains.iter().map(|&id| Region::Volumes(id)).collect(),
            motion,
        }
    }

    /// Whether balances of control volumes describe the gas.
    pub fn has_volumes(&self) -> bool {
        matches!(self.facets.first(), Some(Region::VolumeFaces(_)))
    }

    /// The movement of what the gas passes from one cell or volume to another.
    fn motion_of_faces(&self) -> Option<MeshMotion> {
        let faces = *self.facets.first()?;
        Some(self.motion.as_ref()?.of_faces(faces))
    }

    /// The change in time of what a cell or volume contains, per volume.
    pub(crate) fn change(&self, field: Field, component: usize) -> Expr {
        match self.has_volumes() {
            true => MeshMotion::change_in_volumes(self.motion.as_ref(), field, component),
            false => MeshMotion::change(self.motion.as_ref(), field, component),
        }
    }

    /// The part of a boundary next to a domain of the gas, for [`add_compressible_boundary`]
    /// and other flows through it.
    pub fn side(&self, boundary: BoundaryId, domain: DomainId) -> Region {
        match self.has_volumes() {
            true => Region::VolumeSides(boundary, domain),
            false => Region::Side(boundary, domain),
        }
    }
}

/// Adds terms for each region, one for each quantity from the first one given.
fn add_through_facets(
    problem: &mut Problem,
    regions: &[Region],
    (flow, gas): (Field, &Gas),
    first: usize,
    flux: &[Expr],
) {
    for &region in regions {
        for (index, value) in flux.iter().enumerate() {
            let quantity = first + index;
            problem.add_term(
                region,
                flow.value_slot(quantity),
                value / gas.unit(flow, quantity),
            );
        }
    }
}

/// Adds how the pressure on the sides of ring sectors pushes control volumes outwards.
///
/// The areas of all sides of a sector add up to zero as vectors, so the faces around the
/// volume tell the area of the others. A gas at rest then stays at rest exactly, also where
/// cells are curved. `region` must be all of these faces, one after the other.
fn add_ring_pressure(problem: &mut Problem, region: Region, (flow, gas): (Field, &Gas)) {
    let has_volumes = matches!(region, Region::VolumeFaces(_) | Region::VolumeSides(..));
    if has_volumes && problem.coordinates() == Coordinates::Axisymmetric {
        let push = -gas.inside(flow, None).pressure * Expr::normal(0);
        problem.add_term(region, flow.value_slot(1), push / gas.unit(flow, 1));
    }
}

/// Adds the fluxes within cells, starting with a certain quantity.
fn add_through_cells(
    problem: &mut Problem,
    regions: &[Region],
    (flow, gas): (Field, &Gas),
    first: usize,
    fluxes: &[Vec<Expr>],
) {
    for &region in regions {
        for (index, flux) in fluxes.iter().enumerate() {
            for (axis, value) in flux.iter().enumerate() {
                let test = flow.derivative_slot(first + index, axis);
                problem.add_term(region, test, -value / gas.unit(flow, first + index));
            }
        }
    }
}

/// Adds compressible flow without friction, described by the Euler equations.
///
/// Every outer boundary needs a condition, given by
/// [`add_compressible_boundary`] or [`add_no_slip_wall`].
pub fn add_compressible_flow(problem: &mut Problem, place: &GasRegions, flow: Field, gas: &Gas) {
    check(problem, flow);
    let motion = place.motion.as_ref();
    let inside = gas.inside(flow, motion);
    if !place.has_volumes() {
        add_through_cells(problem, &place.cells, (flow, gas), 0, &gas.flux(&inside));
    }
    if place.has_volumes() {
        place.facets.iter().for_each(|&faces| {
            if let Region::VolumeFaces(domain) = faces {
                problem.divide_layers_into_blocks(domain);
            }
            add_ring_pressure(problem, faces, (flow, gas));
        });
    } else if problem.coordinates() == Coordinates::Axisymmetric {
        // The pressure on the sides of a ring sector pushes it outwards.
        let hoop = -&inside.pressure / Expr::coordinate(0);
        for &region in &place.cells {
            problem.add_term(region, flow.value_slot(1), &hoop / gas.unit(flow, 1));
        }
    }
    let flux = match place.has_volumes() {
        true => gas.face_flux(flow, place.motion_of_faces().as_ref()),
        false => gas.facet_flux(&inside, &gas.outside(flow, motion)),
    };
    add_through_facets(problem, &place.facets, (flow, gas), 0, &flux);
}

/// Keeps linear elements from overshooting at shocks.
///
/// The slopes within a cell are flattened in proportion to the jumps of the pressure at
/// its facets, down to a constant value at strong shocks. In smooth flow, the jumps are
/// much smaller than the slopes, and what they do falls with their square. All quantities are
/// conserved.
/// This is an own method.
///
/// The size of the cell along each direction determines how much is taken away there. One size
/// for all directions would act like a high viscosity across long thin cells at walls.
pub fn add_shock_capturing(problem: &mut Problem, place: &GasRegions, flow: Field, gas: &Gas) {
    check(problem, flow);
    let strength = gas.shock_strength(flow, place.motion.as_ref());
    let squares = squared_sizes(problem.dimension());
    for &region in &place.facets {
        for i in 0..flow.components() {
            for (axis, squares) in squares.iter().enumerate() {
                let slopes = squares.iter().enumerate();
                let slope = sum(slopes.map(|(k, square)| square * flow.derivative(i, k)));
                let slope = &strength * slope;
                problem.add_term(region, flow.derivative_slot(i, axis), slope);
            }
        }
    }
}

/// Adds the weight of a gas for a given acceleration along each axis.
pub fn add_gas_weight(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    gravity: &[Expr],
) {
    let weight = gravity.iter().map(|g| g * gas.value(flow, 0));
    add_gas_force(problem, region, flow, gas, &weight.collect::<Vec<_>>());
}

/// Adds a force on a gas per volume, together with its work.
pub fn add_gas_force(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    force: &[Expr],
) {
    check(problem, flow);
    let (_, velocity, _) = gas.primitive(flow);
    for (axis, f) in force.iter().enumerate() {
        let part = f / gas.unit(flow, axis + 1);
        problem.add_term(region, flow.value_slot(axis + 1), -part);
    }
    let last = force.len() + 1;
    let work = sum(force.iter().zip(&velocity).map(|(f, u)| f * u));
    problem.add_term(region, flow.value_slot(last), -work / gas.unit(flow, last));
}

/// Adds the change of the conserved quantities in time.
pub fn add_compressible_storage(problem: &mut Problem, place: &GasRegions, flow: Field) {
    for &region in &place.stores {
        for i in 0..flow.components() {
            let change = place.change(flow, i);
            problem.add_term(region, flow.value_slot(i), change);
        }
    }
}

/// Adds a boundary beyond which the gas has the given conserved quantities and shares of the
/// substances with properties of their own.
///
/// Waves leave through it according to their direction, so it serves for
/// inflow and outflow. `None` makes it a wall along which the gas slides, and which moves
/// with the mesh.
///
/// Returns what leaves the gas: mass, momentum and energy per area.
pub fn add_compressible_boundary(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    motion: Option<&MeshMotion>,
    outside: Option<(&[Expr], &[Expr])>,
) -> Vec<Expr> {
    check(problem, flow);
    let faces = motion.map(|motion| motion.of_faces(region));
    let is_wall = outside.is_none() && matches!(region, Region::VolumeSides(..));
    // To meet a mirror image instead would treat the flow along a wall as a collision where two
    // of its facets meet at an angle, with the more loss the slower it is.
    let push = |pressure: Expr, motion| work_of(&pressure, motion, flow);
    let pressure = gas.inside(flow, None).pressure;
    let flux = match is_wall {
        true => {
            let rise = gas.rise_along_wall(flow, region);
            push(&pressure + rise, faces.as_ref())
        }
        false => gas.boundary_flux(flow, faces.as_ref(), outside),
    };
    add_through_facets(problem, &[region], (flow, gas), 0, &flux);
    add_ring_pressure(problem, region, (flow, gas));
    match outside {
        Some(_) => flux,
        // Others integrate the force on the wall over whole facets.
        None if is_wall => push(pressure, motion),
        None => gas.boundary_flux(flow, motion, None),
    }
}

/// What a pressure takes from a gas at a wall per area.
fn work_of(pressure: &Expr, motion: Option<&MeshMotion>, flow: Field) -> Vec<Expr> {
    let axes = 0..flow.components() - 2;
    let force = axes.map(|axis| pressure * Expr::normal(axis));
    let work = motion.map_or(0.0.into(), |motion| pressure * through(&motion.velocity));
    let mut flux = vec![0.0.into()];
    flux.extend(force);
    flux.push(work);
    flux
}

/// The change closer to zero, or none if both have opposite signs.
fn smaller(a: &Expr, b: &Expr) -> Expr {
    let zero = Expr::constant(0.0);
    a.max(&zero).min(&b.max(&zero)) + a.min(&zero).max(&b.min(&zero))
}

/// What is known of a gas beyond an opening, if not its whole state.
pub enum GasOpening {
    /// The pressure into which the gas flows. Gas that enters has this total pressure and the
    /// entropy of that inside, if nothing is known of the gas outside. Gas that leaves faster
    /// than sound does not notice it, unless it is high enough to push a shock inwards.
    Pressure {
        pressure: Expr,
        /// Temperature of the gas outside, which is at rest, and the shares of the substances
        /// with properties of their own in its mass.
        surroundings: Option<(Expr, Vec<Expr>)>,
    },
    /// Gas that comes from a large vessel at rest, not faster than sound.
    Reservoir {
        pressure: Expr,
        temperature: Expr,
        /// Unit vector along which it enters, or straight inwards.
        direction: Option<Vec<Expr>>,
        /// Those of the substances with properties of their own in the mass.
        shares: Vec<Expr>,
    },
}

/// Adds an opening at which the waves that leave the gas complete what is given.
///
/// Returns what leaves the gas, like [`add_compressible_boundary`], and the density there.
pub fn add_gas_opening(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    motion: Option<&MeshMotion>,
    opening: &GasOpening,
) -> (Vec<Expr>, Expr) {
    check(problem, flow);
    let faces = motion.map(|motion| motion.of_faces(region));
    let inside = gas.inside(flow, faces.as_ref());
    let state = match opening {
        GasOpening::Pressure {
            pressure,
            surroundings,
        } => {
            let surroundings = surroundings.as_ref();
            gas.behind_wave(&inside, (pressure, surroundings), faces.as_ref())
        }
        GasOpening::Reservoir {
            pressure,
            temperature,
            direction,
            shares,
        } => {
            let direction = match direction {
                Some(direction) => direction.clone(),
                None => (0..problem.dimension())
                    .map(|axis| -Expr::normal(axis))
                    .collect(),
            };
            let resting = (pressure, temperature, shares.clone());
            gas.entering_state(&inside, resting, &direction, faces.as_ref())
        }
    };
    let flux = gas.flux(&state);
    let flux: Vec<Expr> = flux.iter().map(|flux| through(flux)).collect();
    add_through_facets(problem, &[region], (flow, gas), 0, &flux);
    add_ring_pressure(problem, region, (flow, gas));
    (flux, state.conserved[0].clone())
}

/// Strength of the penalty for jumps, large enough for linear elements in any dimension. Own
/// value.
pub(crate) const PENALTY: f64 = 20.0;

/// Friction and heat conduction in a gas.
struct Viscous {
    viscosity: Expr,
    conductivity: Expr,
}

/// Velocity, temperature and their derivatives along each axis.
pub(crate) struct ViscousState {
    velocity: Vec<Expr>,
    temperature: Expr,
    pub velocity_gradient: Vec<Vec<Expr>>,
    temperature_gradient: Vec<Expr>,
    /// How fast the circumference grows by motion away from an axis of symmetry.
    hoop: Expr,
}

impl ViscousState {
    /// That inside of the gas.
    pub fn of(problem: &Problem, (flow, gas): (Field, &Gas)) -> Self {
        ViscousState::new(problem, (flow, gas), &gas.inside(flow, None), false)
    }

    fn new(
        problem: &Problem,
        (flow, gas): (Field, &Gas),
        state: &FlowState,
        is_other: bool,
    ) -> Self {
        let dimension = state.velocity.len();
        let changes = (0..dimension).map(|axis| gas.change(flow, is_other, Slope::Along(axis)));
        let changes: Vec<Change> = changes.collect();
        let along: Vec<Vec<Expr>> = (changes.iter())
            .map(|change| state.change_of_velocity(change))
            .collect();
        let velocity_gradient = (0..dimension)
            .map(|i| along.iter().map(|change| change[i].clone()).collect())
            .collect();
        let temperature_gradient = (changes.iter())
            .map(|change| state.change_of_temperature(gas, change))
            .collect();
        let hoop = match problem.coordinates() {
            Coordinates::Cartesian => 0.0.into(),
            Coordinates::Axisymmetric => &state.velocity[0] / Expr::coordinate(0),
        };
        ViscousState {
            hoop,
            velocity: state.velocity.clone(),
            temperature: state.temperature.clone(),
            velocity_gradient,
            temperature_gradient,
        }
    }
}

impl Viscous {
    /// The rate at which a volume grows.
    fn expansion(state: &ViscousState) -> Expr {
        let gradient = state.velocity_gradient.iter().enumerate();
        sum(gradient.map(|(i, row)| row[i].clone())) + &state.hoop
    }

    /// Fluxes of momentum and energy along each axis, starting with momentum.
    fn flux(&self, state: &ViscousState) -> Vec<Vec<Expr>> {
        let dimension = state.velocity.len();
        let gradient = &state.velocity_gradient;
        let divergence = Self::expansion(state);
        let mut fluxes: Vec<Vec<Expr>> = (0..dimension)
            .map(|i| {
                (0..dimension)
                    .map(|j| {
                        let shear = &gradient[i][j] + &gradient[j][i];
                        let stress = if i == j {
                            shear - 2.0 / 3.0 * &divergence
                        } else {
                            shear
                        };
                        -&self.viscosity * stress
                    })
                    .collect()
            })
            .collect();
        let energy = (0..dimension)
            .map(|j| {
                let work = sum((0..dimension).map(|i| &fluxes[i][j] * &state.velocity[i]));
                work - &self.conductivity * &state.temperature_gradient[j]
            })
            .collect();
        fluxes.push(energy);
        fluxes
    }

    /// Momentum and energy that pass a wall with a given velocity and temperature.
    fn at_wall(
        &self,
        problem: &Problem,
        (flow, gas): (Field, &Gas),
        velocity: &[Expr],
        temperature: Option<&Expr>,
    ) -> Vec<Expr> {
        let state = gas.inside(flow, None);
        let inside = ViscousState::new(problem, (flow, gas), &state, false);
        let wall = ViscousState {
            velocity: velocity.to_vec(),
            temperature: temperature.unwrap_or(&inside.temperature).clone(),
            velocity_gradient: inside.velocity_gradient.clone(),
            temperature_gradient: match temperature {
                Some(_) => inside.temperature_gradient.clone(),
                None => vec![0.0.into(); velocity.len()],
            },
            hoop: match problem.coordinates() {
                Coordinates::Cartesian => 0.0.into(),
                Coordinates::Axisymmetric => &velocity[0] / Expr::coordinate(0),
            },
        };
        let dimension = problem.dimension();
        let fluxes = self.flux(&wall);
        let penalty = self.penalty(&inside, &wall);
        let mut leaving: Vec<Expr> = fluxes
            .iter()
            .zip(&penalty)
            .map(|(flux, penalty)| through(flux) + 2.0 * penalty)
            .collect();
        // Friction only does work on a wall that moves. What the gas loses by slipping a little
        // stays in it as heat.
        let slip = inside.velocity.iter().zip(velocity).zip(&penalty);
        let kept = sum(slip.map(|((u, w), force)| force * (u - w)));
        leaving[dimension] = &leaving[dimension] - kept;
        leaving
    }

    /// Penalty that ties two states with different velocity and temperature together.
    fn penalty(&self, inside: &ViscousState, outside: &ViscousState) -> Vec<Expr> {
        let factor = PENALTY / cell_size();
        let pairs = inside.velocity.iter().zip(&outside.velocity);
        let mut result: Vec<Expr> = pairs
            .map(|(a, b)| &factor * &self.viscosity * (a - b))
            .collect();
        let mean = inside.velocity.iter().zip(&outside.velocity);
        let work = sum(result
            .iter()
            .zip(mean)
            .map(|(force, (a, b))| force * 0.5 * (a + b)));
        let heat = &factor * &self.conductivity * (&inside.temperature - &outside.temperature);
        result.push(work + heat);
        result
    }
}

/// Adds friction and heat conduction, completing the Navier-Stokes equations.
///
/// Jumps between cells are penalized without the symmetric term.
///
/// The flow must use linear elements, or control volumes. Boundaries added with
/// [`add_compressible_boundary`] are free of friction and thermally insulated. Walls along
/// which the gas slides also need [`add_slip_friction`].
pub fn add_viscous_flow(
    problem: &mut Problem,
    place: &GasRegions,
    flow: Field,
    gas: &Gas,
    viscosity: &Expr,
    conductivity: &Expr,
) {
    check(problem, flow);
    let viscous = Viscous {
        viscosity: viscosity.clone(),
        conductivity: conductivity.clone(),
    };
    let inside = ViscousState::new(problem, (flow, gas), &gas.inside(flow, None), false);
    let outside = ViscousState::new(problem, (flow, gas), &gas.outside(flow, None), true);
    // What leaves a cell has to enter the next one, where the material may be another one.
    let beyond = Viscous {
        viscosity: other_side(viscosity),
        conductivity: other_side(conductivity),
    };
    let mean = Viscous {
        viscosity: between(viscosity),
        conductivity: between(conductivity),
    };
    let (near, far) = (viscous.flux(&inside), beyond.flux(&outside));
    let penalty = mean.penalty(&inside, &outside);
    add_through_cells(problem, &place.cells, (flow, gas), 1, &near);
    if problem.coordinates() == Coordinates::Axisymmetric {
        let stretch = 2.0 * &inside.hoop - 2.0 / 3.0 * Viscous::expansion(&inside);
        let hoop = viscosity * stretch / Expr::coordinate(0);
        for &region in &place.cells {
            problem.add_term(region, flow.value_slot(1), &hoop / gas.unit(flow, 1));
        }
    }
    if place.has_volumes() {
        // The velocity and the temperature do not jump between cells.
        return;
    }
    let sides = near.iter().zip(&far).zip(&penalty);
    let mean: Vec<Expr> = sides
        .map(|((near, far), penalty)| 0.5 * (through(near) + through(far)) + penalty)
        .collect();
    add_through_facets(problem, &place.facets, (flow, gas), 1, &mean);
}

/// What a gas exchanges with a wall per area by friction and conduction, from the flow in the
/// cells next to it.
pub struct WallExchange {
    /// The force on the wall along each axis.
    pub friction: Vec<Expr>,
    /// The heat that enters the wall.
    pub heat: Expr,
    /// The height of the cells at the wall in units of the viscous layer.
    pub distance: Expr,
}

impl WallExchange {
    /// What passes a wall added with [`add_no_slip_wall`], also by what the gas slips there.
    pub fn new(
        problem: &Problem,
        (flow, gas): (Field, &Gas),
        (viscosity, conductivity): (&Expr, &Expr),
        velocity: &[Expr],
        temperature: Option<&Expr>,
    ) -> Self {
        let viscous = Viscous {
            viscosity: viscosity.clone(),
            conductivity: conductivity.clone(),
        };
        let mut friction = viscous.at_wall(problem, (flow, gas), velocity, temperature);
        let energy = friction.pop().expect("the energy is the last one");
        let work = sum(friction.iter().zip(velocity).map(|(force, w)| force * w));
        let normal = through(&friction);
        let along = friction.iter().enumerate();
        let along = along.map(|(axis, f)| (f - &normal * Expr::normal(axis)).pow(2.0));
        let along = sum(along).sqrt();
        let density = gas.value(flow, 0);
        WallExchange {
            distance: (density * along).sqrt() / (viscosity * steepest_slope(problem, flow)),
            friction,
            heat: energy - work,
        }
    }
}

/// Adds what friction does at a wall along which the gas slides, besides
/// [`add_compressible_boundary`].
///
/// A gas that is compressed or stretched along the wall also pushes at it by friction. No
/// force acts along the wall, and no heat passes it. Planes of symmetry are such walls.
///
/// Returns the momentum that leaves the gas per area.
pub fn add_slip_friction(
    problem: &mut Problem,
    region: Region,
    (flow, gas): (Field, &Gas),
    motion: Option<&MeshMotion>,
    viscosity: &Expr,
) -> Vec<Expr> {
    check(problem, flow);
    let viscous = Viscous {
        viscosity: viscosity.clone(),
        conductivity: 0.0.into(),
    };
    let state = gas.inside(flow, motion);
    let inside = ViscousState::new(problem, (flow, gas), &state, false);
    let dimension = problem.dimension();
    let fluxes = viscous.flux(&inside);
    let pushes: Vec<Expr> = fluxes[..dimension].iter().map(|f| through(f)).collect();
    // The same resistance against flow through the wall as at a wall with friction.
    let resistance = 2.0 * PENALTY / cell_size() * viscosity * through(&state.relative);
    let push = through(&pushes) + resistance;
    let mut leaving: Vec<Expr> = (0..dimension)
        .map(|axis| &push * Expr::normal(axis))
        .collect();
    if let Some(motion) = motion {
        // It does work if the wall moves.
        leaving.push(&push * through(&motion.velocity));
    }
    add_through_facets(problem, &[region], (flow, gas), 1, &leaving);
    leaving.truncate(dimension);
    leaving
}

/// The pores of a material that a gas can enter and leave.
pub struct Pores<'a> {
    pub pressure: &'a Expr,
    /// That of the material. Otherwise, the gas has the same temperature on both sides.
    pub temperature: Option<&'a Expr>,
    /// The velocity of the material.
    pub motion: &'a [Expr],
    /// Viscosity and conductivity of the gas, and the friction per velocity along the
    /// surface.
    pub friction: Option<(&'a Expr, &'a Expr, &'a Expr)>,
}

/// What passes the surface of a material with pores, per area and time.
pub struct Seepage {
    /// The mass and the volume that enter the material.
    pub mass: Expr,
    pub volume: Expr,
    /// The heat that the material receives beyond that of a gas with its own temperature.
    pub heat: Expr,
    /// The force on the material per area.
    pub force: Vec<Expr>,
}

/// Lets a gas enter a material with pores and leave it.
pub fn add_gas_seepage(
    problem: &mut Problem,
    side: Region,
    (flow, gas): (Field, &Gas),
    pores: &Pores<'_>,
) -> Seepage {
    check(problem, flow);
    let dimension = problem.dimension();
    let inside = gas.inside(flow, None);
    let own_temperature = gas.temperature(flow);
    let temperature = pores.temperature.unwrap_or(&own_temperature);
    let zero = Expr::constant(0.0);
    let (own_density, normal) = (&inside.conserved[0], through(&inside.velocity));
    let sound = inside.squared_sound().sqrt();
    // Sound waves take care that the pressure is the same on both sides. Everything else
    // comes from where the gas comes from.
    let moved = through(pores.motion);
    let normal = normal - &moved;
    let volume = &normal + (&inside.pressure - pores.pressure) / (own_density * sound);
    let entering = own_density * volume.max(&zero);
    let leaving =
        pores.pressure / (gas.gas_constant(&inside.shares) * temperature) * volume.min(&zero);
    let mass = &entering + &leaving;
    let mut flux = vec![mass.clone()];
    for (axis, velocity) in inside.velocity.iter().enumerate() {
        let emerging = &volume * Expr::normal(axis) + &pores.motion[axis];
        let transported = &entering * velocity + &leaving * emerging;
        flux.push(transported + pores.pressure * Expr::normal(axis));
    }
    let kinetic = 0.5 * sum(inside.velocity.iter().map(|v| v.pow(2.0)));
    let own_energy = gas.enthalpy(&own_temperature, &inside.shares) + kinetic;
    let enthalpy = gas.enthalpy(temperature, &inside.shares);
    let emerging = pores.motion.iter().enumerate();
    let emerging = emerging.map(|(axis, motion)| (&volume * Expr::normal(axis) + motion).pow(2.0));
    let energy = &enthalpy + 0.5 * sum(emerging);
    // The gas also does work on a material that moves away.
    flux.push(&entering * own_energy + &leaving * energy + pores.pressure * &moved);
    add_through_facets(problem, &[side], (flow, gas), 0, &flux);
    add_ring_pressure(problem, side, (flow, gas));
    let mut force = flux[1..=dimension].to_vec();
    // What the force does as work on the material is no heat. Seen from the material, only
    // the relative velocity counts.
    let work = |force: &[Expr]| {
        let pairs = force.iter().zip(pores.motion);
        sum(pairs.map(|(force, motion)| force * motion))
    };
    let own_kinetic = 0.5 * &mass * sum(pores.motion.iter().map(|motion| motion.pow(2.0)));
    let mut heat = &flux[dimension + 1] - &mass * enthalpy - work(&force) + own_kinetic;
    if let Some((viscosity, conductivity, resistance)) = pores.friction {
        let state = ViscousState::new(problem, (flow, gas), &inside, false);
        let along = inside.velocity.iter().enumerate();
        let mut resisted: Vec<Expr> = along
            .map(|(axis, v)| resistance * (v - &pores.motion[axis] - &normal * Expr::normal(axis)))
            .collect();
        for (force, resisted) in force.iter_mut().zip(&resisted) {
            *force = &*force + resisted;
        }
        let viscous = Viscous {
            viscosity: viscosity.clone(),
            conductivity: conductivity.clone(),
        };
        let conducted = match pores.temperature {
            Some(temperature) => {
                let difference = &own_temperature - temperature;
                2.0 * PENALTY / cell_size() * &viscous.conductivity * difference
                    - conductivity * through(&state.temperature_gradient)
            }
            None => zero,
        };
        heat = heat + &conducted;
        resisted.push(conducted + work(&resisted));
        add_through_facets(problem, &[side], (flow, gas), 1, &resisted);
    }
    Seepage {
        mass,
        volume,
        heat,
        force,
    }
}

/// Adds a wall to which the gas sticks, with a given velocity and temperature.
///
/// Without a temperature, no heat passes the wall.
///
/// Returns what leaves the gas: momentum and energy per area.
pub fn add_no_slip_wall(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    (viscosity, conductivity): (&Expr, &Expr),
    velocity: &[Expr],
    temperature: Option<&Expr>,
) -> Vec<Expr> {
    check(problem, flow);
    let viscous = Viscous {
        viscosity: viscosity.clone(),
        conductivity: conductivity.clone(),
    };
    let state = gas.inside(flow, None);
    let mut leaving = viscous.at_wall(problem, (flow, gas), velocity, temperature);
    // Only the pressure acts on the wall; it does work if the wall moves.
    let dimension = problem.dimension();
    let push = |leaving: &mut [Expr], pressure: &Expr| {
        for axis in 0..dimension {
            let force = pressure * Expr::normal(axis);
            leaving[dimension] = &leaving[dimension] + &force * &velocity[axis];
            leaving[axis] = &leaving[axis] + force;
        }
    };
    push(&mut leaving, &state.pressure);
    let mut flux = leaving.clone();
    push(&mut flux, &gas.rise_along_wall(flow, region));
    add_through_facets(problem, &[region], (flow, gas), 1, &flux);
    add_ring_pressure(problem, region, (flow, gas));
    leaving
}

/// The square of the size of the current cell along each direction, as a symmetric matrix.
///
/// Its determinant is that of a cube with the [`cell_size`].
fn squared_sizes(dimension: usize) -> Vec<Vec<Expr>> {
    let inverse = inverse_metric(dimension);
    let determinant = sum((0..dimension).map(|j| cell_metric(0, j) * cofactor(dimension, 0, j)));
    let scale = cell_size().pow(2.0) * determinant.pow(1.0 / dimension as f64);
    let rows = inverse.iter();
    rows.map(|row| row.iter().map(|x| x * &scale).collect())
        .collect()
}

/// The inverse of the metric, which holds the square of half the size along each direction.
fn inverse_metric(dimension: usize) -> Vec<Vec<Expr>> {
    let determinant = sum((0..dimension).map(|j| cell_metric(0, j) * cofactor(dimension, 0, j)));
    let entry = |i: usize, j: usize| cofactor(dimension, i, j) / &determinant;
    (0..dimension)
        .map(|i| (0..dimension).map(|j| entry(i, j)).collect())
        .collect()
}

/// A cofactor of the metric. They are cyclic in three dimensions.
fn cofactor(dimension: usize, i: usize, j: usize) -> Expr {
    let metric = |i: usize, j: usize| cell_metric(i % 3, j % 3);
    match dimension {
        1 => 1.0.into(),
        2 if i == j => cell_metric(1 - i, 1 - i),
        2 => -cell_metric(i, j),
        _ => {
            metric(i + 1, j + 1) * metric(i + 2, j + 2)
                - metric(i + 1, j + 2) * metric(i + 2, j + 1)
        }
    }
}
