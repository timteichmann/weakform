//! Compressible flow without friction in finite volumes.
//!
//! Slopes in the volumes make the method second-order accurate, and are limited where new
//! extremes would arise. Steps in time are explicit.

use std::fmt;

use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub};
use weakform_kernels::{for_each_chunk, map};
use weakform_mesh::BoundaryId;

use crate::Polyhedra;

/// Number of volumes or faces that a thread processes at a time.
const PART: usize = 512;
/// Part of the time that waves need through a volume. The method is stable up to about one.
const COURANT: f64 = 0.5;

/// Number of volumes next to a shock that are also treated as part of it. With
/// more, a flow at Mach 10 around a cylinder hardly changes.
const SHOCK_LAYERS: usize = 2;

/// Density, momentum and energy per volume, or their fluxes.
type Conserved = [f64; 5];
/// Density, velocity and pressure in one array.
type Values = [f64; 5];

/// A gas with constant heat capacities.
#[derive(Clone, Copy, Debug)]
pub struct IdealGas {
    /// Ratio of the heat capacities at constant pressure and volume.
    pub heat_capacity_ratio: f64,
    /// Gas constant per mass.
    pub gas_constant: f64,
}

/// The state of a gas at a point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GasState {
    pub density: f64,
    pub velocity: Point,
    pub pressure: f64,
}

/// What lies beyond a boundary.
#[derive(Clone, Copy, Debug)]
pub enum Beyond {
    /// A wall along which the gas slides.
    Wall,
    /// Gas in a given state, for inflow and outflow.
    Gas(GasState),
    /// The same gas as inside, for the outlet of a supersonic flow.
    Same,
}

/// The gas ran out of density or pressure, even with tiny steps.
#[derive(Clone, Copy, Debug)]
pub struct GasError {
    pub time: f64,
}

impl fmt::Display for GasError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Negative density or pressure at t = {} s", self.time)
    }
}

impl std::error::Error for GasError {}

impl IdealGas {
    pub fn temperature(&self, state: &GasState) -> f64 {
        state.pressure / (state.density * self.gas_constant)
    }

    pub fn speed_of_sound(&self, state: &GasState) -> f64 {
        (self.heat_capacity_ratio * state.pressure / state.density).sqrt()
    }

    fn conserved(&self, state: &GasState) -> Conserved {
        let [x, y, z] = scale(state.velocity, state.density);
        let kinetic = 0.5 * state.density * dot(state.velocity, state.velocity);
        let energy = state.pressure / (self.heat_capacity_ratio - 1.0) + kinetic;
        [state.density, x, y, z, energy]
    }

    fn state(&self, conserved: &Conserved) -> GasState {
        let &[density, x, y, z, energy] = conserved;
        let velocity = scale([x, y, z], 1.0 / density);
        let kinetic = 0.5 * density * dot(velocity, velocity);
        GasState {
            density,
            velocity,
            pressure: (self.heat_capacity_ratio - 1.0) * (energy - kinetic),
        }
    }

    fn flux(&self, state: &GasState, conserved: &Conserved, normal: Point) -> Conserved {
        let through = dot(state.velocity, normal);
        let mut flux = conserved.map(|value| value * through);
        for axis in 0..3 {
            flux[axis + 1] += state.pressure * normal[axis];
        }
        flux[4] += state.pressure * through;
        flux
    }

    /// Flux per area through a face between two states.
    ///
    /// It takes the contact between both into account (HLLC). This is unstable along strong shocks.
    /// `spreading` between 0 and 1 leaves out the contact, which cures it.
    fn facet_flux(&self, sides: [&GasState; 2], normal: Point, spreading: f64) -> Conserved {
        let [left, right] = sides;
        let [first, second] = sides.map(|state| self.conserved(state));
        let [flux_left, flux_right] = [
            self.flux(left, &first, normal),
            self.flux(right, &second, normal),
        ];
        let [u_left, u_right] = sides.map(|state| dot(state.velocity, normal));
        let [c_left, c_right] = sides.map(|state| self.speed_of_sound(state));
        // Means according to Roe.
        let weight = right.density.sqrt() / (left.density.sqrt() + right.density.sqrt());
        let mean = |a: f64, b: f64| a + weight * (b - a);
        let velocity: Point =
            std::array::from_fn(|axis| mean(left.velocity[axis], right.velocity[axis]));
        let enthalpy = mean(
            (first[4] + left.pressure) / left.density,
            (second[4] + right.pressure) / right.density,
        );
        let kinetic = 0.5 * dot(velocity, velocity);
        let sound = ((self.heat_capacity_ratio - 1.0) * (enthalpy - kinetic))
            .max(0.0)
            .sqrt();
        let along = dot(velocity, normal);
        let slowest = (u_left - c_left).min(along - sound);
        let fastest = (u_right + c_right).max(along + sound);
        if slowest >= 0.0 {
            return flux_left;
        }
        if fastest <= 0.0 {
            return flux_right;
        }
        let without_contact: Conserved = std::array::from_fn(|i| {
            let jump = second[i] - first[i];
            (fastest * flux_left[i] - slowest * flux_right[i] + slowest * fastest * jump)
                / (fastest - slowest)
        });
        if spreading >= 1.0 {
            return without_contact;
        }
        let [push_left, push_right] = [
            left.density * (slowest - u_left),
            right.density * (fastest - u_right),
        ];
        let contact = (right.pressure - left.pressure + push_left * u_left - push_right * u_right)
            / (push_left - push_right);
        let (state, conserved, flux, speed, u, push) = if contact >= 0.0 {
            (left, &first, &flux_left, slowest, u_left, push_left)
        } else {
            (right, &second, &flux_right, fastest, u_right, push_right)
        };
        let density = push / (speed - contact);
        let mut between = [density; 5];
        for axis in 0..3 {
            let velocity = state.velocity[axis] + (contact - u) * normal[axis];
            between[axis + 1] = density * velocity;
        }
        let specific = conserved[4] / state.density;
        between[4] = density * (specific + (contact - u) * (contact + state.pressure / push));
        std::array::from_fn(|i| {
            let with_contact = flux[i] + speed * (between[i] - conserved[i]);
            with_contact + spreading * (without_contact[i] - with_contact)
        })
    }
}

fn values(state: &GasState) -> Values {
    let [x, y, z] = state.velocity;
    [state.density, x, y, z, state.pressure]
}

fn from_values([density, x, y, z, pressure]: Values) -> GasState {
    GasState {
        density,
        velocity: [x, y, z],
        pressure,
    }
}

/// How a state changes within a volume.
#[derive(Clone, Copy, Default)]
struct Slopes {
    /// Gradient of each value.
    gradients: [Point; 5],
    /// Largest ratio of pressures to a neighbor, minus one, here or a few volumes away.
    shock: f64,
}

/// A gas that fills polyhedra.
#[derive(Clone, Debug)]
pub struct VolumeGas {
    volumes: Polyhedra,
    gas: IdealGas,
    contents: Vec<Conserved>,
    /// For each boundary of the mesh.
    beyond: Vec<Beyond>,
    /// For each face of each volume, what a change to the neighbor adds to the gradient.
    stencils: Vec<Point>,
    heating: Vec<f64>,
    /// Energy that has left through each boundary.
    energy_loss: Vec<f64>,
    time: f64,
    step_count: usize,
}

impl VolumeGas {
    /// Fills volumes with a gas. All boundaries, of which there are `boundary_count`, are
    /// walls at first.
    pub fn new(
        volumes: Polyhedra,
        gas: IdealGas,
        boundary_count: usize,
        initial: impl Fn(Point) -> GasState,
    ) -> Self {
        let states = volumes.centers().iter().map(|&center| initial(center));
        let contents = states.map(|state| gas.conserved(&state)).collect();
        VolumeGas {
            contents,
            gas,
            beyond: vec![Beyond::Wall; boundary_count],
            stencils: stencils(&volumes),
            heating: vec![0.0; volumes.count()],
            energy_loss: vec![0.0; boundary_count],
            time: 0.0,
            step_count: 0,
            volumes,
        }
    }

    pub fn set_boundary(&mut self, boundary: BoundaryId, beyond: Beyond) {
        self.beyond[boundary.0] = beyond;
    }

    /// Sets the heat that each volume receives per time.
    ///
    /// # Panics
    /// If the number of values is not that of volumes.
    pub fn set_heating(&mut self, heating: Vec<f64>) {
        assert_eq!(heating.len(), self.volumes.count());
        self.heating = heating;
    }

    pub fn volumes(&self) -> &Polyhedra {
        &self.volumes
    }

    pub fn gas(&self) -> &IdealGas {
        &self.gas
    }

    pub fn time(&self) -> f64 {
        self.time
    }

    pub fn step_count(&self) -> usize {
        self.step_count
    }

    pub fn states(&self) -> Vec<GasState> {
        self.contents.iter().map(|c| self.gas.state(c)).collect()
    }

    /// The energy that has left through each boundary by [`VolumeGas::advance`].
    pub fn energy_loss(&self) -> &[f64] {
        &self.energy_loss
    }

    /// The energy of the gas.
    pub fn energy(&self) -> f64 {
        let contents = self.contents.iter().zip(self.volumes.sizes());
        contents.map(|(content, size)| content[4] * size).sum()
    }

    /// Follows the gas for some time.
    pub fn advance(&mut self, duration: f64) -> Result<(), GasError> {
        let end = self.time + duration;
        while self.time < end {
            let longest = self.time_steps().into_iter().fold(f64::INFINITY, f64::min);
            let left = end - self.time;
            // The last two steps have the same length, so that none is tiny.
            let step = match left / longest {
                count if count <= 1.0 => left,
                count if count < 2.0 => left / 2.0,
                _ => longest,
            };
            let taken = self.step(&|_| step)?;
            self.time = match taken == 1.0 && step == left {
                true => end,
                false => self.time + taken * step,
            };
        }
        Ok(())
    }

    /// Approaches a stationary flow by steps whose length differs between volumes.
    ///
    /// Returns the largest relative change per step at the end, which is zero in a
    /// stationary flow.
    pub fn relax(&mut self, step_count: usize) -> Result<f64, GasError> {
        let mut change = 0.0;
        let losses = self.energy_loss.clone();
        for _ in 0..step_count {
            let steps = self.time_steps();
            let before = self.contents.clone();
            self.step(&|volume| steps[volume])?;
            let pairs = self.contents.iter().zip(&before);
            change = pairs
                .map(|(new, old)| ((new[0] - old[0]) / old[0]).abs())
                .fold(0.0, f64::max);
        }
        // What left in unequal steps means nothing.
        self.energy_loss = losses;
        Ok(change)
    }

    /// The longest stable step for each volume.
    fn time_steps(&self) -> Vec<f64> {
        let mut steps = vec![0.0; self.contents.len()];
        for_each_chunk(&mut steps, PART, |part, steps| {
            for (offset, step) in steps.iter_mut().enumerate() {
                let volume = part * PART + offset;
                let state = self.gas.state(&self.contents[volume]);
                let sound = self.gas.speed_of_sound(&state);
                let faces = self.volumes.faces_of(volume).iter();
                let passing = faces.map(|&(face, _)| {
                    let area = self.volumes.faces()[face as usize].area;
                    0.5 * (dot(state.velocity, area).abs() + sound * norm(area))
                });
                *step = COURANT * self.volumes.sizes()[volume] / passing.sum::<f64>();
            }
        });
        steps
    }

    /// Takes a step of second order that adds no new extremes.
    ///
    /// It is shortened if the gas would run empty. Returns the part of it that was taken.
    fn step(&mut self, length: &(dyn Fn(usize) -> f64 + Sync)) -> Result<f64, GasError> {
        const SMALLEST: f64 = 1e-4;
        let first = self.rates(&self.contents);
        let mut part = 1.0;
        while part > SMALLEST {
            let trial = self.changed(&self.contents, &self.contents, &first, length, 1.0, part);
            if self.is_valid(&trial) {
                let second = self.rates(&trial);
                let next = self.changed(&self.contents, &trial, &second, length, 0.5, part);
                if self.is_valid(&next) {
                    for (index, loss) in self.energy_loss.iter_mut().enumerate() {
                        let mean = 0.5 * (first.energy_loss[index] + second.energy_loss[index]);
                        *loss += part * length(0) * mean;
                    }
                    self.contents = next;
                    self.step_count += 1;
                    return Ok(part);
                }
            }
            part /= 2.0;
        }
        Err(GasError { time: self.time })
    }

    /// `(1 - weight)*old + weight*(current + part*length*rates)`
    fn changed(
        &self,
        old: &[Conserved],
        current: &[Conserved],
        rates: &Rates,
        length: &(dyn Fn(usize) -> f64 + Sync),
        weight: f64,
        part: f64,
    ) -> Vec<Conserved> {
        let mut next = vec![[0.0; 5]; old.len()];
        for_each_chunk(&mut next, PART, |index, next| {
            for (offset, next) in next.iter_mut().enumerate() {
                let volume = index * PART + offset;
                let step = part * length(volume);
                *next = std::array::from_fn(|i| {
                    let new = current[volume][i] + step * rates.changes[volume][i];
                    old[volume][i] + weight * (new - old[volume][i])
                });
            }
        });
        next
    }

    fn is_valid(&self, contents: &[Conserved]) -> bool {
        contents.iter().all(|content| {
            let state = self.gas.state(content);
            // Not a number is not valid either.
            state.density > 0.0 && state.pressure > 0.0 && state.pressure.is_finite()
        })
    }

    fn rates(&self, contents: &[Conserved]) -> Rates {
        let mut states = vec![[0.0; 5]; contents.len()];
        for_each_chunk(&mut states, PART, |part, states| {
            for (state, content) in states.iter_mut().zip(&contents[part * PART..]) {
                *state = values(&self.gas.state(content));
            }
        });
        let mut slopes = vec![Slopes::default(); contents.len()];
        for_each_chunk(&mut slopes, PART, |part, slopes| {
            for (offset, slopes) in slopes.iter_mut().enumerate() {
                *slopes = self.slopes(part * PART + offset, &states);
            }
        });
        // Shocks are also unstable by what happens right behind them.
        for _ in 0..SHOCK_LAYERS {
            let shocks = map(contents.len(), |volume| {
                let others = self.neighbors(volume).map(|(_, other)| other);
                let shocks = others.map(|other| slopes[other].shock);
                shocks.fold(slopes[volume].shock, f64::max)
            });
            for (slopes, shock) in slopes.iter_mut().zip(shocks) {
                slopes.shock = shock;
            }
        }
        let faces = self.volumes.faces();
        let mut fluxes = vec![[0.0; 5]; faces.len()];
        for_each_chunk(&mut fluxes, PART, |part, fluxes| {
            for (offset, flux) in fluxes.iter_mut().enumerate() {
                *flux = self.flux(part * PART + offset, &states, &slopes);
            }
        });
        let mut changes = vec![[0.0; 5]; contents.len()];
        for_each_chunk(&mut changes, PART, |part, changes| {
            for (offset, change) in changes.iter_mut().enumerate() {
                let volume = part * PART + offset;
                for &(face, is_beyond) in self.volumes.faces_of(volume) {
                    let sign = if is_beyond { 1.0 } else { -1.0 };
                    for (change, flux) in change.iter_mut().zip(&fluxes[face as usize]) {
                        *change += sign * flux;
                    }
                }
                let size = self.volumes.sizes()[volume];
                *change = change.map(|value| value / size);
                change[4] += self.heating[volume] / size;
            }
        });
        let mut energy_loss = vec![0.0; self.beyond.len()];
        for (face, flux) in faces.iter().zip(&fluxes) {
            if let Err(boundary) = face.beyond {
                energy_loss[boundary.0] += flux[4];
            }
        }
        Rates {
            changes,
            energy_loss,
        }
    }

    /// The volumes on the other sides of the faces of a volume, with the numbers of these.
    fn neighbors(&self, volume: usize) -> impl Iterator<Item = (usize, usize)> {
        let faces = self.volumes.faces_of(volume).iter().enumerate();
        faces.filter_map(|(index, &(face, is_beyond))| {
            let face = &self.volumes.faces()[face as usize];
            let second = face.beyond.ok()?;
            Some((index, if is_beyond { face.volume } else { second }))
        })
    }

    /// Slopes that lead to no values beyond those of the neighbors, with a smooth limit.
    fn slopes(&self, volume: usize, states: &[Values]) -> Slopes {
        let own = states[volume];
        let mut slopes = Slopes::default();
        let (mut lowest, mut highest) = ([0.0_f64; 5], [0.0_f64; 5]);
        for (index, other) in self.neighbors(volume) {
            let other = states[other];
            let stencil = self.stencils[self.volumes.start(volume) + index];
            for i in 0..5 {
                let change = other[i] - own[i];
                lowest[i] = lowest[i].min(change);
                highest[i] = highest[i].max(change);
                slopes.gradients[i] = add(slopes.gradients[i], scale(stencil, change));
            }
            let jump = (other[4] - own[4]).abs() / own[4].min(other[4]);
            slopes.shock = slopes.shock.max(jump);
        }
        let center = self.volumes.centers()[volume];
        for i in 0..5 {
            let mut factor = 1.0_f64;
            for &(face, _) in self.volumes.faces_of(volume) {
                let way = sub(self.volumes.faces()[face as usize].center, center);
                let change = dot(slopes.gradients[i], way);
                let limit = if change > 0.0 { highest[i] } else { lowest[i] };
                // Rounding errors of constant values must not count.
                if change.abs() > 1e-14 * own[i].abs() {
                    let ratio = limit / change;
                    if ratio < 1.5 {
                        factor = factor.min(ratio - 4.0 / 27.0 * ratio.powi(3));
                    }
                }
            }
            slopes.gradients[i] = scale(slopes.gradients[i], factor);
        }
        slopes
    }

    /// Flux through a whole face.
    fn flux(&self, face: usize, states: &[Values], slopes: &[Slopes]) -> Conserved {
        /// Ratios of pressures, minus one, at which a compression begins to count as a shock
        /// and at which it fully does.
        const SHOCK: [f64; 2] = [0.2, 1.0];
        let face = &self.volumes.faces()[face];
        let area = norm(face.area);
        let normal = scale(face.area, 1.0 / area);
        let at_face = |volume: usize| {
            let way = sub(face.center, self.volumes.centers()[volume]);
            let gradients = &slopes[volume].gradients;
            let value = |i: usize| states[volume][i] + dot(gradients[i], way);
            from_values(std::array::from_fn(value))
        };
        let inside = at_face(face.volume);
        let mut shock = slopes[face.volume].shock;
        let outside = match face.beyond {
            Ok(volume) => {
                shock = shock.max(slopes[volume].shock);
                at_face(volume)
            }
            Err(boundary) => match self.beyond[boundary.0] {
                Beyond::Gas(state) => state,
                Beyond::Same => inside,
                Beyond::Wall => {
                    let through = dot(inside.velocity, normal);
                    let velocity = sub(inside.velocity, scale(normal, 2.0 * through));
                    GasState { velocity, ..inside }
                }
            },
        };
        let spreading = ((shock - SHOCK[0]) / (SHOCK[1] - SHOCK[0])).clamp(0.0, 1.0);
        let flux = self.gas.facet_flux([&inside, &outside], normal, spreading);
        let mut flux = flux.map(|value| value * area);
        if let Err(boundary) = face.beyond
            && matches!(self.beyond[boundary.0], Beyond::Wall)
        {
            // Nothing passes a wall, not even by rounding.
            (flux[0], flux[4]) = (0.0, 0.0);
        }
        flux
    }
}

struct Rates {
    changes: Vec<Conserved>,
    energy_loss: Vec<f64>,
}

/// Least squares for the gradients, with weights that fall with the square of the distance.
fn stencils(volumes: &Polyhedra) -> Vec<Point> {
    let mut stencils = Vec::new();
    for volume in 0..volumes.count() {
        let ways: Vec<Option<Point>> = volumes
            .faces_of(volume)
            .iter()
            .map(|&(face, is_beyond)| {
                let face = &volumes.faces()[face as usize];
                let second = face.beyond.ok()?;
                let other = if is_beyond { face.volume } else { second };
                Some(sub(volumes.centers()[other], volumes.centers()[volume]))
            })
            .collect();
        let mut matrix = [[0.0; 3]; 3];
        for way in ways.iter().flatten() {
            let weight = 1.0 / dot(*way, *way);
            for (row, &a) in matrix.iter_mut().zip(way) {
                for (value, &b) in row.iter_mut().zip(way) {
                    *value += weight * a * b;
                }
            }
        }
        for (axis, row) in matrix.iter_mut().enumerate().skip(volumes.dimension()) {
            row[axis] = 1.0;
        }
        let inverse = inverse(matrix);
        stencils.extend(ways.iter().map(|way| match (way, inverse) {
            (Some(way), Some(inverse)) => {
                let weight = 1.0 / dot(*way, *way);
                inverse.map(|row| weight * dot(row, *way))
            }
            // Too few neighbors for a gradient.
            _ => [0.0; 3],
        }));
    }
    stencils
}

fn inverse(matrix: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let [a, b, c] = matrix;
    let columns = [cross(b, c), cross(c, a), cross(a, b)];
    let determinant = dot(a, columns[0]);
    let size = (0..3).map(|i| matrix[i][i]).fold(0.0, f64::max);
    (determinant > 1e-9 * size.powi(3))
        .then(|| std::array::from_fn(|row| std::array::from_fn(|i| columns[i][row] / determinant)))
}
