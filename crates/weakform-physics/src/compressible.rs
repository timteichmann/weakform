//! Compressible flow with a discontinuous Galerkin method.
//!
//! One discontinuous field holds the conserved quantities per volume: density,
//! momentum along each axis, and total energy. Shocks are captured without
//! oscillations by [`Element::Constant`](weakform_fem::Element::Constant);
//! [`Element::DiscontinuousLinear`](weakform_fem::Element::DiscontinuousLinear)
//! is more accurate, but needs [`add_shock_capturing`] at strong shocks.

use weakform_fem::{Coordinates, Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, sum};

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

/// The movement of a mesh through which a gas flows.
#[derive(Clone, Debug)]
pub struct MeshMotion {
    pub velocity: Vec<Expr>,
    /// How fast volumes grow, relative to their size.
    pub expansion: Expr,
}

impl MeshMotion {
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
    pub(crate) fn mass_flux(&self, flow: Field, motion: Option<&MeshMotion>) -> Expr {
        let flux = self.facet_flux(&self.inside(flow, motion), &self.outside(flow, motion));
        flux[0].clone()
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
            motion: None,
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
    add_through_cells(problem, &place.cells, (flow, gas), 0, &gas.flux(&inside));
    if problem.coordinates() == Coordinates::Axisymmetric {
        // The pressure on the sides of a ring sector pushes it outwards.
        let hoop = -&inside.pressure / Expr::coordinate(0);
        for &region in &place.cells {
            problem.add_term(region, flow.value_slot(1), &hoop / gas.unit(flow, 1));
        }
    }
    let flux = gas.facet_flux(&inside, &gas.outside(flow, motion));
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
    check(problem, flow);
    let work = gravity.iter().enumerate();
    let work = sum(work.map(|(axis, g)| g * gas.value(flow, axis + 1)));
    for (axis, g) in gravity.iter().enumerate() {
        let weight = g * gas.value(flow, 0) / gas.unit(flow, axis + 1);
        problem.add_term(region, flow.value_slot(axis + 1), -weight);
    }
    let last = gravity.len() + 1;
    problem.add_term(region, flow.value_slot(last), -work / gas.unit(flow, last));
}

/// Adds the change of the conserved quantities in time.
pub fn add_compressible_storage(problem: &mut Problem, place: &GasRegions, flow: Field) {
    for &region in &place.cells {
        for i in 0..flow.components() {
            let change = MeshMotion::change(place.motion.as_ref(), flow, i);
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
    let inside = gas.inside(flow, motion);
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
    let flux = gas.facet_flux(&inside, &gas.state(outside, motion));
    add_through_facets(problem, &[region], (flow, gas), 0, &flux);
    flux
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
struct ViscousState {
    velocity: Vec<Expr>,
    temperature: Expr,
    velocity_gradient: Vec<Vec<Expr>>,
    temperature_gradient: Vec<Expr>,
    /// How fast the circumference grows by motion away from an axis of symmetry.
    hoop: Expr,
}

impl ViscousState {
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
/// The flow must use linear discontinuous elements. Boundaries added with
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
    let sides = near.iter().zip(&far).zip(&penalty);
    let mean: Vec<Expr> = sides
        .map(|((near, far), penalty)| 0.5 * (through(near) + through(far)) + penalty)
        .collect();
    add_through_facets(problem, &place.facets, (flow, gas), 1, &mean);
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
    // Only the pressure acts on the wall; it does work if the wall moves.
    let dimension = problem.dimension();
    let fluxes = viscous.flux(&wall);
    let penalty = viscous.penalty(&inside, &wall);
    let mut leaving: Vec<Expr> = fluxes
        .iter()
        .zip(&penalty)
        .map(|(flux, penalty)| through(flux) + 2.0 * penalty)
        .collect();
    for axis in 0..dimension {
        let force = &state.pressure * Expr::normal(axis);
        leaving[dimension] = &leaving[dimension] + &force * &velocity[axis];
        leaving[axis] = &leaving[axis] + force;
    }
    add_through_facets(problem, &[region], (flow, gas), 1, &leaving);
    leaving
}
