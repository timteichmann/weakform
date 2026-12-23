//! Compressible flow with a discontinuous Galerkin method.
//!
//! One discontinuous field holds the conserved quantities per volume: density,
//! momentum along each axis, and total energy. Shocks are captured without
//! oscillations by [`Element::Constant`](weakform_fem::Element::Constant);
//! [`Element::DiscontinuousLinear`](weakform_fem::Element::DiscontinuousLinear)
//! is more accurate for smooth flow.

use weakform_fem::{Coordinates, Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, sum};

/// An ideal gas with constant heat capacities.
#[derive(Clone, Copy, Debug)]
pub struct Gas {
    /// Ratio of the heat capacities at constant pressure and volume.
    pub heat_capacity_ratio: f64,
    /// Gas constant per mass.
    pub gas_constant: f64,
}

/// Conserved quantities at a point with those derived from them.
struct FlowState {
    conserved: Vec<Expr>,
    velocity: Vec<Expr>,
    pressure: Expr,
}

impl Gas {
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
        let state = self.state((0..flow.components()).map(|i| flow.value(i)).collect());
        (state.conserved[0].clone(), state.velocity, state.pressure)
    }

    pub fn temperature(&self, flow: Field) -> Expr {
        let (density, _, pressure) = self.primitive(flow);
        pressure / (density * self.gas_constant)
    }

    fn state(&self, conserved: Vec<Expr>) -> FlowState {
        let last = conserved.len() - 1;
        let velocity: Vec<Expr> = conserved[1..last]
            .iter()
            .map(|m| m / &conserved[0])
            .collect();
        let momentum = conserved[1..last].iter();
        let kinetic = 0.5 * sum(momentum.zip(&velocity).map(|(m, u)| m * u));
        let pressure = (self.heat_capacity_ratio - 1.0) * (&conserved[last] - kinetic);
        FlowState {
            conserved,
            velocity,
            pressure,
        }
    }

    /// Flux of all conserved quantities along each axis.
    fn flux(&self, state: &FlowState) -> Vec<Vec<Expr>> {
        let last = state.conserved.len() - 1;
        (0..=last)
            .map(|quantity| {
                state
                    .velocity
                    .iter()
                    .enumerate()
                    .map(|(axis, u)| {
                        let transported = &state.conserved[quantity] * u;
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
        through(&state.velocity).abs() + sound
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

    fn inside(&self, flow: Field) -> FlowState {
        self.state((0..flow.components()).map(|i| flow.value(i)).collect())
    }

    fn outside(&self, flow: Field) -> FlowState {
        self.state((0..flow.components()).map(|i| flow.neighbor(i)).collect())
    }
}

/// Component of a vector along the outward normal.
fn through(vector: &[Expr]) -> Expr {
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

/// Adds compressible flow without friction, described by the Euler equations.
///
/// Every outer boundary needs a condition, given by
/// [`add_compressible_boundary`] or [`add_no_slip_wall`].
pub fn add_compressible_flow(problem: &mut Problem, flow: Field, gas: &Gas) {
    check(problem, flow);
    let inside = gas.inside(flow);
    for (quantity, flux) in gas.flux(&inside).iter().enumerate() {
        for (axis, value) in flux.iter().enumerate() {
            let test = flow.derivative_slot(quantity, axis);
            problem.add_term(Region::Volume, test, -value);
        }
    }
    if problem.coordinates() == Coordinates::Axisymmetric {
        // The pressure on the sides of a ring sector pushes it outwards.
        let hoop = -&inside.pressure / Expr::coordinate(0);
        problem.add_term(Region::Volume, flow.value_slot(1), hoop);
    }
    let flux = gas.facet_flux(&inside, &gas.outside(flow));
    for (quantity, value) in flux.into_iter().enumerate() {
        problem.add_term(Region::InnerFacets, flow.value_slot(quantity), value);
    }
}

/// Adds the change of the conserved quantities in time.
pub fn add_compressible_storage(problem: &mut Problem, flow: Field) {
    for i in 0..flow.components() {
        problem.add_term(Region::Volume, flow.value_slot(i), flow.rate(i));
    }
}

/// Adds a boundary beyond which the gas has the given conserved quantities.
///
/// Waves leave through it according to their direction, so it serves for
/// inflow and outflow. `None` makes it a wall along which the gas slides.
pub fn add_compressible_boundary(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    outside: Option<&[Expr]>,
) {
    check(problem, flow);
    let inside = gas.inside(flow);
    let outside = match outside {
        Some(conserved) => conserved.to_vec(),
        None => {
            // A mirror image of the flow, with the opposite velocity through the wall.
            let last = flow.components() - 1;
            let normal = through(&inside.conserved[1..last]);
            let mut mirrored = inside.conserved.clone();
            for (axis, momentum) in mirrored[1..last].iter_mut().enumerate() {
                *momentum = &*momentum - 2.0 * &normal * Expr::normal(axis);
            }
            mirrored
        }
    };
    let flux = gas.facet_flux(&inside, &gas.state(outside));
    for (quantity, value) in flux.into_iter().enumerate() {
        problem.add_term(region, flow.value_slot(quantity), value);
    }
}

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
}

impl ViscousState {
    fn new(gas: &Gas, state: &FlowState, derivative: &dyn Fn(usize, usize) -> Expr) -> Self {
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
        ViscousState {
            velocity: state.velocity.clone(),
            temperature,
            velocity_gradient,
            temperature_gradient,
        }
    }
}

impl Viscous {
    /// Fluxes of momentum and energy along each axis, starting with momentum.
    fn flux(&self, state: &ViscousState) -> Vec<Vec<Expr>> {
        let dimension = state.velocity.len();
        let gradient = &state.velocity_gradient;
        let divergence = sum((0..dimension).map(|i| gradient[i][i].clone()));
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
        // Large enough for linear elements in any dimension.
        const STRENGTH: f64 = 20.0;
        let factor = STRENGTH / cell_size();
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
/// The flow must use linear discontinuous elements. Boundaries added with
/// [`add_compressible_boundary`] are free of friction and thermally insulated.
pub fn add_viscous_flow(
    problem: &mut Problem,
    flow: Field,
    gas: &Gas,
    viscosity: &Expr,
    conductivity: &Expr,
) {
    check(problem, flow);
    assert!(
        problem.coordinates() == Coordinates::Cartesian,
        "friction is not available with axial symmetry"
    );
    let viscous = Viscous {
        viscosity: viscosity.clone(),
        conductivity: conductivity.clone(),
    };
    let inside = ViscousState::new(gas, &gas.inside(flow), &|i, j| flow.derivative(i, j));
    let outside = ViscousState::new(gas, &gas.outside(flow), &|i, j| {
        flow.neighbor_derivative(i, j)
    });
    let (near, far) = (viscous.flux(&inside), viscous.flux(&outside));
    let penalty = viscous.penalty(&inside, &outside);
    for (index, (near, far)) in near.iter().zip(&far).enumerate() {
        let quantity = index + 1;
        for (axis, value) in near.iter().enumerate() {
            let test = flow.derivative_slot(quantity, axis);
            problem.add_term(Region::Volume, test, -value);
        }
        let mean = 0.5 * (through(near) + through(far)) + &penalty[index];
        problem.add_term(Region::InnerFacets, flow.value_slot(quantity), mean);
    }
}

/// Adds a wall to which the gas sticks, with a given velocity and temperature.
pub fn add_no_slip_wall(
    problem: &mut Problem,
    region: Region,
    flow: Field,
    gas: &Gas,
    (viscosity, conductivity): (&Expr, &Expr),
    velocity: &[Expr],
    temperature: &Expr,
) {
    check(problem, flow);
    let viscous = Viscous {
        viscosity: viscosity.clone(),
        conductivity: conductivity.clone(),
    };
    let state = gas.inside(flow);
    let inside = ViscousState::new(gas, &state, &|i, j| flow.derivative(i, j));
    let wall = ViscousState {
        velocity: velocity.to_vec(),
        temperature: temperature.clone(),
        velocity_gradient: inside.velocity_gradient.clone(),
        temperature_gradient: inside.temperature_gradient.clone(),
    };
    // Only the pressure acts on the wall; it does work if the wall moves.
    let dimension = problem.dimension();
    for (axis, u) in velocity.iter().enumerate().take(dimension) {
        let force = &state.pressure * Expr::normal(axis);
        problem.add_term(region, flow.value_slot(dimension + 1), &force * u);
        problem.add_term(region, flow.value_slot(axis + 1), force);
    }
    let fluxes = viscous.flux(&wall);
    let penalty = viscous.penalty(&inside, &wall);
    for (index, flux) in fluxes.iter().enumerate() {
        let value = through(flux) + 2.0 * &penalty[index];
        problem.add_term(region, flow.value_slot(index + 1), value);
    }
}
