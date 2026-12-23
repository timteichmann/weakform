//! Mean flow in the presence of turbulence.

use weakform_fem::{Element, Field, Problem, Region, State, cell_size, delayed};
use weakform_mesh::{BoundaryId, NearestFacet};
use weakform_symbolic::{Expr, sum};

use crate::flow::{flow_stress, material_rate};
use crate::operators::{add_flux, gradient};

// Constants of the model of Spalart and Allmaras.
const KARMAN: f64 = 0.41;
const PRODUCTION: f64 = 0.1355;
const DIFFUSION: f64 = 2.0 / 3.0;
const GRADIENT: f64 = 0.622;
const DESTRUCTION: f64 = PRODUCTION / (KARMAN * KARMAN) + (1.0 + GRADIENT) / DIFFUSION;
const VISCOUS: f64 = 7.1;
const RECOVERY: f64 = 0.2;

/// Turbulence that makes a fluid more viscous on average, after Spalart and Allmaras.
///
/// Walls are treated as if they were a little outside of the mesh, by a fraction of
/// the height of the cells there. The known profile next to walls bridges this gap,
/// whether or not the mesh resolves the thin layer in which the viscosity matters.
#[derive(Clone, Copy, Debug)]
pub struct Turbulence {
    /// A kinematic viscosity from which that of the turbulence follows.
    pub viscosity: Field,
    /// The distance from the nearest wall, which is given.
    pub distance: Field,
}

impl Turbulence {
    pub fn add_fields(problem: &mut Problem) -> Self {
        Turbulence {
            viscosity: problem.add_field("turbulence", 1, Element::Linear),
            distance: problem.add_field("wall_distance", 1, Element::Linear),
        }
    }

    /// Sets the distances from walls in the state that a solution starts from.
    ///
    /// Without walls, they are practically infinite.
    pub fn set_distances(&self, problem: &Problem, state: &mut State, walls: &[BoundaryId]) {
        // Less makes the profile too steep for coarse cells. More only helps cells that
        // are about 60 viscous lengths high.
        const OFFSET: f64 = 0.3;
        let nearest = NearestFacet::new(problem.mesh(), walls);
        problem.set_values(state, self.distance, 0, |_, position| match &nearest {
            Some(nearest) => {
                let (distance, height) = nearest.find(position);
                distance + OFFSET * height
            }
            None => 1e10,
        });
    }

    /// The quantity in `viscosity` without the negative values of inaccurate solutions.
    fn positive(&self) -> Expr {
        self.viscosity.value(0).max(&Expr::constant(0.0))
    }

    /// The kinematic viscosity caused by turbulence.
    pub fn eddy_viscosity(&self, viscosity: &Expr) -> Expr {
        let ratio = self.positive() / viscosity;
        self.positive() * damping(&ratio)
    }

    /// Adds the generation, transport and decay of turbulence.
    ///
    /// `viscosity` is the kinematic viscosity of the fluid. The equation is multiplied
    /// by `density`, which only changes its size.
    pub fn add_transport(
        &self,
        problem: &mut Problem,
        region: Region,
        velocity: Field,
        density: &Expr,
        viscosity: &Expr,
    ) {
        let nu = self.positive();
        let distance = self.distance.value(0);
        let ratio = &nu / viscosity;
        // Prevents divisions by zero where nothing moves.
        let floor = 1e-6 * viscosity / distance.pow(2.0);
        let gradient = gradient(problem, velocity);
        let squares =
            [(0, 1), (1, 2), (2, 0)].map(|(i, j)| (&gradient[i][j] - &gradient[j][i]).pow(2.0));
        let vorticity = (sum(squares) + floor.pow(2.0)).sqrt();
        let layer = (KARMAN * &distance).pow(2.0);
        let near_wall = 1.0 - &ratio / (1.0 + &ratio * damping(&ratio));
        // Close to walls, the turbulence reduces the vorticity that generates it. The
        // correction for large reductions keeps the result positive and smooth.
        let change = &nu / &layer * near_wall;
        let limit = -0.7 * &vorticity;
        let excess = change.min(&limit);
        let correction = &vorticity * (0.49 * &vorticity + 0.9 * &excess)
            / (-0.5 * &vorticity - excess)
            - &limit;
        let strain = &vorticity + change.max(&limit) + correction;
        let r = (&nu / (&strain * layer)).min(&Expr::constant(10.0));
        let g = &r + 0.3 * (r.pow(6.0) - &r);
        let decay = &g * (65.0 / (g.pow(6.0) + 64.0)).pow(1.0 / 6.0);

        let slot = self.viscosity.value_slot(0);
        let slopes: Vec<Expr> = (0..problem.dimension())
            .map(|axis| self.viscosity.derivative(0, axis))
            .collect();
        let steepness = sum(slopes.iter().map(|slope| slope.pow(2.0)));
        let generating = delayed(self.viscosity, 0).max(&Expr::constant(0.0));
        let source = PRODUCTION * strain * generating
            - DESTRUCTION * decay * (&nu / &distance).pow(2.0)
            + GRADIENT / DIFFUSION * steepness;
        // Inaccurate solutions can have negative values. These generate turbulence as
        // well, or else a flow without any would be a solution.
        let negative = self.viscosity.value(0) - &nu;
        let recovery = DESTRUCTION * (&negative / &distance).pow(2.0)
            - RECOVERY * PRODUCTION * &vorticity * &negative;
        let source = source + recovery;
        let transport = material_rate(problem, velocity, self.viscosity, 0);
        problem.add_term(region, slot, density * (transport - source));
        let cube = (&negative / viscosity).pow(3.0);
        let spreading = nu + negative * (16.0 + &cube) / (16.0 - cube);
        let diffusivity = density * (viscosity + spreading) / DIFFUSION;
        let flux: Vec<Expr> = slopes.iter().map(|slope| &diffusivity * slope).collect();
        add_flux(problem, region, self.viscosity, 0, &flux);
    }

    /// Adds the change of the turbulence with time.
    pub fn add_storage(&self, problem: &mut Problem, region: Region, density: &Expr) {
        let slot = self.viscosity.value_slot(0);
        problem.add_term(region, slot, density * self.viscosity.rate(0));
    }

    /// Lets fluid enter with the given value of `self.viscosity`.
    pub fn add_inlet(
        &self,
        problem: &mut Problem,
        side: Region,
        velocity: Field,
        density: &Expr,
        value: &Expr,
    ) {
        const RESISTANCE: f64 = 10.0;
        let dimension = problem.dimension();
        let through = sum((0..dimension).map(|i| velocity.value(i) * Expr::normal(i)));
        let exchange = RESISTANCE * density * (through.abs() + value / cell_size());
        let difference = self.viscosity.value(0) - value;
        problem.add_term(side, self.viscosity.value_slot(0), exchange * difference);
    }

    /// The flow at the edge of the mesh next to a wall.
    fn wall_layer(&self, problem: &Problem, velocity: Field, viscosity: &Expr) -> WallLayer {
        let axes = 0..problem.dimension();
        let height = self.distance.value(0);
        let through = sum(axes.clone().map(|i| velocity.value(i) * Expr::normal(i)));
        let along: Vec<Expr> = axes
            .map(|i| velocity.value(i) - &through * Expr::normal(i))
            .collect();
        // Far below any relevant velocity in this layer.
        let floor = 1e-3 * viscosity / &height;
        let speed = (sum(along.iter().map(|v| v.pow(2.0))) + floor.pow(2.0)).sqrt();
        WallLayer {
            distance: wall_units(&(&speed * &height / viscosity)),
            through,
            along,
            speed,
        }
    }

    /// The heat that passes from a wall into the fluid per area and difference between
    /// their temperatures, by the profile of Kader.
    ///
    /// The temperature of the fluid is that at the edge of the mesh. `viscosity` is
    /// kinematic, and `capacity` the heat capacity per volume.
    pub fn heat_transfer(
        &self,
        problem: &Problem,
        velocity: Field,
        viscosity: &Expr,
        capacity: &Expr,
        conductivity: &Expr,
    ) -> Expr {
        let y = self.wall_layer(problem, velocity, viscosity).distance;
        let prandtl = viscosity * capacity / conductivity;
        let blending = 0.01 * (&prandtl * &y).pow(4.0) / (1.0 + 5.0 * prandtl.pow(3.0) * &y);
        let layer = (3.85 * prandtl.pow(1.0 / 3.0) - 1.3).pow(2.0) + 2.12 * prandtl.ln();
        // The difference of the temperatures, in units like those of the velocity.
        let difference = &prandtl * &y * (-&blending).exp()
            + (2.12 * (1.0 + &y).ln() + layer) * (-1.0 / blending).exp();
        let friction_velocity = y * viscosity / self.distance.value(0);
        capacity * friction_velocity / difference
    }

    /// Adds the friction at a wall, which must be one of those for the distances.
    ///
    /// `side` is the wall as seen from the fluid. `viscosity` is kinematic.
    pub fn add_wall(
        &self,
        problem: &mut Problem,
        side: Region,
        (velocity, pressure): (Field, Field),
        density: &Expr,
        viscosity: &Expr,
    ) {
        const RESISTANCE: f64 = 100.0;
        const INERTIA: f64 = 10.0;
        let dimension = problem.dimension();
        // At the edge of the mesh, this is the height of the bridged layer.
        let height = self.distance.value(0);
        let normal = |axis: usize| Expr::normal(axis);
        let WallLayer {
            through,
            along,
            speed,
            distance,
        } = self.wall_layer(problem, velocity, viscosity);
        let friction_velocity = distance * viscosity / &height;
        let friction = density * friction_velocity.pow(2.0) / &speed;

        // Nothing passes the wall. The pressure of the fluid is the exact force.
        let total = density * (viscosity + self.eddy_viscosity(viscosity));
        let stress = flow_stress(problem, velocity, pressure, &total);
        let traction = sum((0..dimension).flat_map(|i| {
            let row = &stress[i];
            (0..dimension).map(move |j| &row[j] * Expr::normal(i) * Expr::normal(j))
        }));
        let resistance = (RESISTANCE * total / cell_size() + INERTIA * density * &speed) * &through;
        for (i, along) in along.iter().enumerate() {
            let force = &friction * along + (&resistance - &traction) * normal(i);
            problem.add_term(side, velocity.value_slot(i), force);
        }
        problem.add_term(side, pressure.value_slot(0), through);

        // The turbulence grows in proportion to the distance from the wall.
        let expected = KARMAN * friction_velocity * &height;
        let difference = self.viscosity.value(0) - &expected;
        let exchange = RESISTANCE * density * (viscosity + expected) / cell_size();
        problem.add_term(side, self.viscosity.value_slot(0), exchange * difference);
    }
}

/// The flow in the thin layer between a wall and the mesh.
struct WallLayer {
    /// Velocity through the wall.
    through: Expr,
    /// Components of the velocity along it.
    along: Vec<Expr>,
    /// Their magnitude, which is never zero.
    speed: Expr,
    /// The height of the layer in units of the viscous one.
    distance: Expr,
}

/// The part of the turbulence that is effective so close to a wall.
fn damping(ratio: &Expr) -> Expr {
    let cube = ratio.pow(3.0);
    &cube / (&cube + VISCOUS.powi(3))
}

/// The distance from a wall in units of the viscous layer, `y u* / ν`.
///
/// `reynolds` is formed with the velocity at this distance. The velocity in units of
/// the friction velocity `u*` follows the profile of Reichardt, with constants that fit
/// the turbulence model to 3 % at all distances.
fn wall_units(reynolds: &Expr) -> Expr {
    const LAYER: f64 = 7.35;
    const OUTER: f64 = 8.0;
    const INNER: f64 = 3.5;
    // Proportional to the root at small and almost to the value at large numbers.
    let mut y = reynolds.sqrt() * (1.0 + reynolds / 200.0).pow(0.375);
    // Newton's method for the logarithm of the distance is accurate to 1e-5.
    for _ in 0..3 {
        let (outer, inner) = ((-&y / OUTER).exp(), (-&y / INNER).exp());
        let profile =
            (1.0 + KARMAN * &y).ln() / KARMAN + LAYER * (1.0 - &outer - &y / OUTER * &inner);
        let slope =
            1.0 / (1.0 + KARMAN * &y) + LAYER / OUTER * (&outer - &inner + &y / INNER * &inner);
        let excess = &y * &profile - reynolds;
        let derivative = &y * (&profile + &y * slope);
        y = &y * (-excess / derivative).exp();
    }
    y
}
