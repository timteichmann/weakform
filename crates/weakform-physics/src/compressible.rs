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

use weakform_fem::{BoundaryId, Coordinates, DomainId, Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, sum};

use crate::turbulence::steepest_slope;
use crate::volumes::{bounded_change_to_face, other_side};

/// An ideal gas with constant heat capacities.
#[derive(Clone, Copy, Debug)]
pub struct Gas {
    /// Ratio of the heat capacities at constant pressure and volume.
    pub heat_capacity_ratio: f64,
    /// Gas constant per mass.
    pub gas_constant: f64,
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
}

impl FlowState {
    /// Density, velocity and pressure.
    fn primitive(&self) -> Vec<Expr> {
        let mut values = vec![self.conserved[0].clone()];
        values.extend(self.velocity.iter().cloned());
        values.push(self.pressure.clone());
        values
    }

    /// The changes of density, velocity and pressure that belong to small ones of the
    /// conserved quantities.
    fn primitive_change(&self, gas: &Gas, change: &[Expr]) -> Vec<Expr> {
        let (density, last) = (&self.conserved[0], change.len() - 1);
        let velocity = || self.velocity.iter().zip(&change[1..last]);
        let mut result = vec![change[0].clone()];
        result.extend(velocity().map(|(u, m)| (m - u * &change[0]) / density));
        let kinetic = sum(velocity().map(|(u, m)| u * (m - 0.5 * u * &change[0])));
        result.push((gas.heat_capacity_ratio - 1.0) * (&change[last] - kinetic));
        result
    }
}

/// A gas in a control volume next to a face.
struct VolumeState {
    state: FlowState,
    /// The changes on the way to the other volume, if the gradients were the same everywhere.
    ahead: Vec<Expr>,
    /// That of the pressure.
    gradient: Vec<Expr>,
}

impl VolumeState {
    /// The change of the pressure over the distance to the other volume in any direction,
    /// compared to the pressure.
    fn jump(&self) -> Expr {
        /// Avoids a root without a slope.
        const TINY: f64 = 1e-12;
        let slopes = self
            .gradient
            .iter()
            .map(|slope| slope / &self.state.pressure);
        let square = sum(slopes.map(|slope| (cell_size() * slope).pow(2.0)));
        (square + TINY).sqrt()
    }
}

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

    /// Conserved quantities for a given density, velocity and pressure.
    pub fn conserved(&self, density: &Expr, velocity: &[Expr], pressure: &Expr) -> Vec<Expr> {
        let mut result = vec![density.clone()];
        result.extend(velocity.iter().map(|u| density * u));
        let kinetic = 0.5 * density * sum(velocity.iter().map(|u| u.pow(2.0)));
        result.push(pressure / (self.heat_capacity_ratio - 1.0) + kinetic);
        result
    }

    /// Density, velocity and pressure of a flow.
    pub fn primitive(&self, flow: Field) -> (Expr, Vec<Expr>, Expr) {
        let state = self.state(
            (0..flow.components())
                .map(|i| self.value(flow, i))
                .collect(),
            None,
        );
        (state.conserved[0].clone(), state.velocity, state.pressure)
    }

    pub fn temperature(&self, flow: Field) -> Expr {
        let (density, _, pressure) = self.primitive(flow);
        pressure / (density * self.gas_constant)
    }

    fn state(&self, conserved: Vec<Expr>, motion: Option<&MeshMotion>) -> FlowState {
        let last = conserved.len() - 1;
        let velocity: Vec<Expr> = conserved[1..last]
            .iter()
            .map(|m| m / &conserved[0])
            .collect();
        let momentum = conserved[1..last].iter();
        let kinetic = 0.5 * sum(momentum.zip(&velocity).map(|(m, u)| m * u));
        let pressure = (self.heat_capacity_ratio - 1.0) * (&conserved[last] - kinetic);
        let relative = match motion {
            Some(motion) => velocity
                .iter()
                .zip(&motion.velocity)
                .map(|(u, w)| u - w)
                .collect(),
            None => velocity.clone(),
        };
        FlowState {
            conserved,
            velocity,
            relative,
            pressure,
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
        let sound = (self.heat_capacity_ratio * &state.pressure / &state.conserved[0]).sqrt();
        through(&state.relative).abs() + sound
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

    /// How much slopes on both sides of a facet are flattened, see
    /// [`add_shock_capturing`].
    pub(crate) fn shock_strength(&self, flow: Field, motion: Option<&MeshMotion>) -> Expr {
        const STRENGTH: f64 = 1.0;
        let (inside, outside) = (self.inside(flow, motion), self.outside(flow, motion));
        let speed = self.wave_speed(&inside).max(&self.wave_speed(&outside));
        let jump = (&inside.pressure - &outside.pressure).abs();
        let lower = inside.pressure.min(&outside.pressure);
        STRENGTH * cell_size().pow(2.0) * speed * jump / lower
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
            ahead: self.slopes(flow, &|i| flow.ahead(i)),
            gradient: self.slopes_of_pressure(flow, false),
        };
        let outside = VolumeState {
            state: self.outside(flow, motion),
            ahead: self.slopes(flow, &|i| flow.neighbor_ahead(i)),
            gradient: self.slopes_of_pressure(flow, true),
        };
        let ends = [&inside, &outside].map(|side| {
            let ahead = side.state.primitive_change(self, &side.ahead);
            (side.state.primitive(), ahead)
        });
        let [(here, ahead), (there, other_ahead)] = &ends;
        /// Changes of the pressure per volume, compared to its size, at which a shock begins
        /// to count as one and at which it does so completely.
        const SHOCK: [f64; 2] = [0.1, 0.4];
        /// Differences below this part of the smaller value may cause slight oscillations.
        const NEGLIGIBLE: f64 = 1e-2;
        let sound =
            |state: &FlowState| self.heat_capacity_ratio * &state.pressure / &state.conserved[0];
        let last = here.len() - 1;
        let small = |i: usize| {
            let size = match i {
                _ if i == 0 || i == last => here[i].min(&there[i]).pow(2.0),
                _ => sound(&inside.state).min(&sound(&outside.state)),
            };
            NEGLIGIBLE.powi(2) * size
        };
        // Halfway through a shock or a strong expansion, the gradient can vanish.
        let (pressure, other) = (&here[last], &there[last]);
        let jump = (other - pressure).abs() / pressure.min(other);
        let shock = inside.jump().max(&outside.jump()).max(&(0.4 * jump));
        // The pressure hardly changes across thin layers along walls, which need this most.
        let sharpness = (1.0 - &shock / SHOCK[0]).max(&Expr::constant(0.0));
        let shock = ((shock - SHOCK[0]) / (SHOCK[1] - SHOCK[0]))
            .max(&Expr::constant(0.0))
            .min(&Expr::constant(1.0));
        let sides = [(here, ahead, 1.0), (there, other_ahead, -1.0)];
        let [near, far] = sides.map(|(values, ahead, sign)| {
            let mut changes: Vec<Expr> = (0..=last)
                .map(|i| {
                    let difference = &there[i] - &here[i];
                    bounded_change_to_face(&difference, &ahead[i], &small(i), &sharpness)
                })
                .collect();
            // What enters or leaves must not take more than the volume has. So states that
            // differ by the same in the opposite way need a density and a pressure as well.
            // This holds if both change by up to half of their values and the energy of the
            // additional velocity stays below a sixth of the internal one. In smooth flows,
            // only parts of third order are taken away.
            for i in [0, last] {
                let share = (&changes[i] / &values[i]).pow(2.0);
                changes[i] = &changes[i] / (1.0 + share);
            }
            let kinetic = 0.5 * &values[0] * sum(changes[1..last].iter().map(|u| u.pow(2.0)));
            let share = kinetic * (self.heat_capacity_ratio - 1.0) / &values[last];
            for change in &mut changes[1..last] {
                *change = &*change / (1.0 + 3.0 * &share);
            }
            let changed = values.iter().zip(&changes);
            let values: Vec<Expr> = changed.map(|(v, change)| v + sign * change).collect();
            let conserved = self.conserved(&values[0], &values[1..last], &values[last]);
            self.state(conserved, motion)
        });
        self.sharp_flux(&near, &far, &shock)
    }

    /// Changes of all conserved quantities.
    fn slopes(&self, flow: Field, change: &dyn Fn(usize) -> Expr) -> Vec<Expr> {
        let quantities = 0..flow.components();
        quantities.map(|i| self.unit(flow, i) * change(i)).collect()
    }

    /// Derivatives of the pressure along each axis in a control volume.
    fn slopes_of_pressure(&self, flow: Field, is_other: bool) -> Vec<Expr> {
        let state = match is_other {
            true => self.outside(flow, None),
            false => self.inside(flow, None),
        };
        let axes = 0..flow.components() - 2;
        let slope = |axis: usize| {
            let changes = self.slopes(flow, &|i| match is_other {
                true => flow.neighbor_derivative(i, axis),
                false => flow.derivative(i, axis),
            });
            let mut changes = state.primitive_change(self, &changes);
            changes.pop().expect("the pressure is the last one")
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
        let squared = (self.heat_capacity_ratio - 1.0)
            * (mean(&enthalpy(inside), &enthalpy(outside)) - &kinetic);
        let sound = squared.sqrt();
        let own_sound = |state: &FlowState| {
            (self.heat_capacity_ratio * &state.pressure / &state.conserved[0]).sqrt()
        };
        let slowest = (through(&inside.relative) - own_sound(inside))
            .min(&(&relative - &sound))
            .min(&zero);
        let fastest = (through(&outside.relative) + own_sound(outside))
            .max(&(&relative + &sound))
            .max(&zero);
        let kept = (1.0 - shock) * &sound / (&sound + relative.abs());

        // The parts of the jump that move with the gas: density, and velocity along the face.
        let density = &root * &other_root;
        let jump = |i: usize| &outside.conserved[i] - &inside.conserved[i];
        let lighter = jump(0) - (&outside.pressure - &inside.pressure) / &squared;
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

        let (left, right) = (self.flux(inside), self.flux(outside));
        let range = &fastest - &slowest;
        (0..=last)
            .map(|i| {
                let waves = &slowest * &fastest * (jump(i) - &kept * &carried[i]);
                (&fastest * through(&left[i]) - &slowest * through(&right[i]) + waves) / &range
            })
            .collect()
    }

    /// Flux to a given state beyond a boundary, or to a wall that moves with the mesh.
    fn boundary_flux(
        &self,
        flow: Field,
        motion: Option<&MeshMotion>,
        outside: Option<&[Expr]>,
    ) -> Vec<Expr> {
        let inside = self.inside(flow, motion);
        let outside = match outside {
            Some(conserved) => conserved.to_vec(),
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
                mirrored
            }
        };
        self.facet_flux(&inside, &self.state(outside, motion))
    }

    /// The state at an opening behind the wave that a given pressure sends into the gas.
    fn behind_wave(
        &self,
        inside: &FlowState,
        given: &Expr,
        motion: Option<&MeshMotion>,
    ) -> FlowState {
        /// Prevents divisions by zero and powers of negative numbers.
        const TINY: f64 = 1e-30;
        let ratio = self.heat_capacity_ratio;
        let zero = Expr::constant(0.0);
        let (density, pressure) = (&inside.conserved[0], &inside.pressure);
        let sound = (ratio * pressure / density).sqrt();
        let speed = through(&inside.relative);
        // All pressures are relative to that inside.
        let entering = 0.5 * density * speed.min(&zero).pow(2.0);
        let given = given / (1.0 + entering / given) / pressure;

        // A fan of waves stays outside from where the gas leaves with the speed of sound.
        let sonic = (2.0 + (ratio - 1.0) * &speed / &sound) / (ratio + 1.0);
        let exponent = 2.0 * ratio / (ratio - 1.0);
        let sonic = sonic
            .max(&Expr::constant(1e-3))
            .min(&Expr::constant(1.0))
            .pow(exponent);
        let low = given.min(&Expr::constant(1.0)).max(&sonic);
        let fan = 2.0 / (ratio - 1.0) * &sound * (1.0 - low.pow(1.0 / exponent));

        // A shock only moves inwards if it is stronger than one that stands still.
        let mach = speed.max(&zero) / &sound;
        let standing = 1.0 + 2.0 * ratio / (ratio + 1.0) * (mach.pow(2.0) - 1.0);
        let beyond = &given - standing;
        let enters = beyond.max(&zero) / (beyond.abs() + TINY);
        let rise = enters * (&given - 1.0).max(&zero);
        let share = (ratio - 1.0) / (ratio + 1.0);
        let high = 1.0 + &rise;
        let slowed = &sound * &rise * (2.0 / (ratio * (ratio + 1.0)) / (&high + share)).sqrt();

        let compression = (&high + share) / (share * &high + 1.0);
        let density = density * low.pow(1.0 / ratio) * compression;
        let change = fan - slowed;
        let velocity = inside.velocity.iter().enumerate();
        let velocity: Vec<Expr> = velocity
            .map(|(axis, u)| u + &change * Expr::normal(axis))
            .collect();
        self.state(
            self.conserved(&density, &velocity, &(pressure * low * high)),
            motion,
        )
    }

    /// The state at an opening through which gas enters that was at rest with a certain
    /// pressure and temperature.
    fn entering_state(
        &self,
        inside: &FlowState,
        (pressure, temperature): (&Expr, &Expr),
        direction: &[Expr],
        motion: Option<&MeshMotion>,
    ) -> FlowState {
        let ratio = self.heat_capacity_ratio;
        let half = (ratio - 1.0) / 2.0;
        let zero = Expr::constant(0.0);
        let resting = ratio * self.gas_constant * temperature;
        let sound = (ratio * &inside.pressure / &inside.conserved[0]).sqrt();
        // The wave that leaves keeps this sum. With the energy of the gas that enters, it
        // gives a quadratic equation for the speed.
        let leaving = half * through(&inside.velocity) + sound;
        let inwards = -through(direction);
        let square = half * inwards.pow(2.0) + 1.0;
        let root = (&square * &resting - leaving.pow(2.0)).max(&(1e-12 * &resting)) / half;
        let speed = (root.sqrt() - &leaving * &inwards) / &square;
        let fastest = (2.0 / (ratio + 1.0) * &resting).sqrt();
        let speed = speed.max(&zero).min(&fastest);
        let cooling = 1.0 - half * speed.pow(2.0) / &resting;
        let density =
            pressure / (self.gas_constant * temperature) * cooling.pow(1.0 / (ratio - 1.0));
        let velocity: Vec<Expr> = direction.iter().map(|d| &speed * d).collect();
        let pressure = pressure * cooling.pow(ratio / (ratio - 1.0));
        self.state(self.conserved(&density, &velocity, &pressure), motion)
    }

    fn inside(&self, flow: Field, motion: Option<&MeshMotion>) -> FlowState {
        self.state(
            (0..flow.components())
                .map(|i| self.value(flow, i))
                .collect(),
            motion,
        )
    }

    fn outside(&self, flow: Field, motion: Option<&MeshMotion>) -> FlowState {
        self.state(
            (0..flow.components())
                .map(|i| self.unit(flow, i) * flow.neighbor(i))
                .collect(),
            motion,
        )
    }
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
/// much smaller than the slopes and change next to nothing. All quantities are conserved.
/// This is an own method.
pub fn add_shock_capturing(problem: &mut Problem, place: &GasRegions, flow: Field, gas: &Gas) {
    check(problem, flow);
    let strength = gas.shock_strength(flow, place.motion.as_ref());
    for &region in &place.facets {
        for i in 0..flow.components() {
            for axis in 0..problem.dimension() {
                let slope = &strength * flow.derivative(i, axis);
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

/// Adds a boundary beyond which the gas has the given conserved quantities.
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
    outside: Option<&[Expr]>,
) -> Vec<Expr> {
    check(problem, flow);
    let faces = motion.map(|motion| motion.of_faces(region));
    let flux = gas.boundary_flux(flow, faces.as_ref(), outside);
    add_through_facets(problem, &[region], (flow, gas), 0, &flux);
    add_ring_pressure(problem, region, (flow, gas));
    match outside {
        Some(_) => flux,
        // Others integrate the force on the wall over whole facets.
        None => gas.boundary_flux(flow, motion, None),
    }
}

/// What is known of a gas beyond an opening, if not its whole state.
pub enum GasOpening {
    /// The pressure into which the gas flows. Gas that enters has this total pressure and the
    /// entropy of that inside. Gas that leaves faster than sound does not notice it, unless it
    /// is high enough to push a shock inwards.
    Pressure(Expr),
    /// Gas that comes from a large vessel at rest, not faster than sound.
    Reservoir {
        pressure: Expr,
        temperature: Expr,
        /// Unit vector along which it enters, or straight inwards.
        direction: Option<Vec<Expr>>,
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
        GasOpening::Pressure(pressure) => gas.behind_wave(&inside, pressure, faces.as_ref()),
        GasOpening::Reservoir {
            pressure,
            temperature,
            direction,
        } => {
            let direction = match direction {
                Some(direction) => direction.clone(),
                None => (0..problem.dimension())
                    .map(|axis| -Expr::normal(axis))
                    .collect(),
            };
            gas.entering_state(&inside, (pressure, temperature), &direction, faces.as_ref())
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
        ViscousState::new(problem, gas, &gas.inside(flow, None), &|i, j| {
            gas.unit(flow, i) * flow.derivative(i, j)
        })
    }

    fn new(
        problem: &Problem,
        gas: &Gas,
        state: &FlowState,
        derivative: &dyn Fn(usize, usize) -> Expr,
    ) -> Self {
        let dimension = state.velocity.len();
        let density = &state.conserved[0];
        let velocity_gradient: Vec<Vec<Expr>> = (0..dimension)
            .map(|i| {
                (0..dimension)
                    .map(|j| {
                        let change = derivative(i + 1, j) - &state.velocity[i] * derivative(0, j);
                        change / density
                    })
                    .collect()
            })
            .collect();
        let temperature = &state.pressure / (density * gas.gas_constant);
        let heat_capacity = gas.gas_constant / (gas.heat_capacity_ratio - 1.0);
        let temperature_gradient = (0..dimension)
            .map(|j| {
                // The internal energy per mass is the heat capacity times the temperature.
                let total = &state.conserved[dimension + 1] / density;
                let change = derivative(dimension + 1, j) - total * derivative(0, j);
                let kinetic =
                    sum((0..dimension).map(|i| &state.velocity[i] * &velocity_gradient[i][j]));
                (change / density - kinetic) / heat_capacity
            })
            .collect();
        let hoop = match problem.coordinates() {
            Coordinates::Cartesian => 0.0.into(),
            Coordinates::Axisymmetric => &state.velocity[0] / Expr::coordinate(0),
        };
        ViscousState {
            hoop,
            velocity: state.velocity.clone(),
            temperature,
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
        let inside = ViscousState::new(problem, gas, &state, &|i, j| {
            gas.unit(flow, i) * flow.derivative(i, j)
        });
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
    let inside = ViscousState::new(problem, gas, &gas.inside(flow, None), &|i, j| {
        gas.unit(flow, i) * flow.derivative(i, j)
    });
    let outside = ViscousState::new(problem, gas, &gas.outside(flow, None), &|i, j| {
        gas.unit(flow, i) * flow.neighbor_derivative(i, j)
    });
    let (near, far) = (viscous.flux(&inside), viscous.flux(&outside));
    let penalty = viscous.penalty(&inside, &outside);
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
    let inside = ViscousState::new(problem, gas, &state, &|i, j| {
        gas.unit(flow, i) * flow.derivative(i, j)
    });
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
    let sound = (gas.heat_capacity_ratio * &inside.pressure / own_density).sqrt();
    // Sound waves take care that the pressure is the same on both sides. Everything else
    // comes from where the gas comes from.
    let moved = through(pores.motion);
    let normal = normal - &moved;
    let volume = &normal + (&inside.pressure - pores.pressure) / (own_density * sound);
    let entering = own_density * volume.max(&zero);
    let leaving = pores.pressure / (gas.gas_constant * temperature) * volume.min(&zero);
    let mass = &entering + &leaving;
    let mut flux = vec![mass.clone()];
    for (axis, velocity) in inside.velocity.iter().enumerate() {
        let emerging = &volume * Expr::normal(axis) + &pores.motion[axis];
        let transported = &entering * velocity + &leaving * emerging;
        flux.push(transported + pores.pressure * Expr::normal(axis));
    }
    let ratio = gas.heat_capacity_ratio;
    let heat_capacity = gas.gas_constant * ratio / (ratio - 1.0);
    let kinetic = 0.5 * sum(inside.velocity.iter().map(|v| v.pow(2.0)));
    let own_energy = heat_capacity * &own_temperature + kinetic;
    let still = &volume + &moved;
    let energy = heat_capacity * temperature + 0.5 * still.pow(2.0);
    // The gas also does work on a material that moves away.
    let work = pores.pressure * &moved;
    flux.push(&entering * own_energy + &leaving * energy + &work);
    add_through_facets(problem, &[side], (flow, gas), 0, &flux);
    add_ring_pressure(problem, side, (flow, gas));
    let mut heat = &flux[dimension + 1] - &mass * heat_capacity * temperature - work;
    let mut force = flux[1..=dimension].to_vec();
    if let Some((viscosity, conductivity, resistance)) = pores.friction {
        let state = ViscousState::new(problem, gas, &inside, &|i, j| {
            gas.unit(flow, i) * flow.derivative(i, j)
        });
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
        resisted.push(conducted);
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
    for axis in 0..dimension {
        let force = &state.pressure * Expr::normal(axis);
        leaving[dimension] = &leaving[dimension] + &force * &velocity[axis];
        leaving[axis] = &leaving[axis] + force;
    }
    add_through_facets(problem, &[region], (flow, gas), 1, &leaving);
    add_ring_pressure(problem, region, (flow, gas));
    leaving
}
