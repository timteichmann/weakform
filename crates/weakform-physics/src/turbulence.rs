//! Mean flow in the presence of turbulence.

use weakform_fem::{Element, Field, Problem, Region, State, cell_metric, delayed};
use weakform_mesh::{BoundaryId, NearestFacet, facet_vertices};
use weakform_symbolic::{Expr, sum};

use crate::flow::{flow_gradient, flow_stress, material_rate};
use crate::frequency::{
    add_frequency_transport, frequency, limited_viscosity, wall_distance, wall_turbulence,
};
use crate::operators::add_flux;
use crate::volumes::TINY;

// Constants of the model of Spalart and Allmaras.
// Constants of the model with one equation.
pub(crate) const KARMAN: f64 = 0.41;
const PRODUCTION: f64 = 0.1355;
const DIFFUSION: f64 = 2.0 / 3.0;
const GRADIENT: f64 = 0.622;
const DESTRUCTION: f64 = PRODUCTION / (KARMAN * KARMAN) + (1.0 + GRADIENT) / DIFFUSION;
const VISCOUS: f64 = 7.1;
const RECOVERY: f64 = 0.2;

/// How turbulence is described on average.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TurbulenceModel {
    /// One equation for the viscosity, after Spalart and Allmaras, without the terms for transition
    /// and valid for negative values.
    Viscosity,
    /// The energy and its dissipation. Next to walls, a frequency replaces the latter. This is
    /// the baseline model of Menter.
    Dissipation,
    /// Like `Dissipation`, with a limit for the shear stress where a flow slows down,
    /// after Menter.
    ShearStress,
}

/// A quantity that a flow carries along, with what [`add_streamline_stabilization`] needs.
///
/// [`add_streamline_stabilization`]: crate::add_streamline_stabilization
pub struct Transported {
    pub field: Field,
    /// Its balance without the diffusion, while walls keep their place, see
    /// [`Turbulence::change_with_distance`].
    pub excess: Expr,
    pub diffusivity: Expr,
}

/// An estimate of the flow along walls.
pub struct StartingLayer {
    /// The velocity compared to that farther away.
    pub slowdown: Expr,
    /// What the walls add to the strength of the turbulence, for models without an energy.
    pub strength: Option<Expr>,
}

/// Turbulence that makes a fluid more viscous on average.
///
/// Walls are treated as if they were a little outside of the mesh, by a fraction of
/// the height of the cells there. The known profile next to walls bridges this gap,
/// whether or not the mesh resolves the thin layer in which the viscosity matters.
#[derive(Clone, Copy, Debug)]
pub struct Turbulence {
    pub model: TurbulenceModel,
    /// A kinematic viscosity from which that of the turbulence follows, or the energy of
    /// the turbulence per mass, depending on the model.
    pub strength: Field,
    /// The logarithm of the frequency of the turbulence times the distance from walls, for
    /// models with an energy.
    pub frequency: Option<Field>,
    /// The distance from the nearest wall, which is given.
    pub distance: Field,
    /// The velocity around the axis, if the flow has one.
    pub swirl: Option<Field>,
    /// Whether the mesh resolves the layer at walls, so that they are where they are.
    pub is_resolved: bool,
}

/// A wall next to turbulent flow.
#[derive(Clone, Copy, Debug)]
pub struct TurbulentWall<'a> {
    /// The wall as seen from the fluid.
    pub side: Region,
    /// Velocity of the wall, or empty for one at rest.
    pub motion: &'a [Expr],
    /// Displacement of an elastic solid behind the wall on which the fluid acts.
    pub displacement: Option<Field>,
}

impl TurbulentWall<'_> {
    /// A rigid wall at rest.
    pub fn at_rest(side: Region) -> Self {
        TurbulentWall {
            side,
            motion: &[],
            displacement: None,
        }
    }
}

/// The distance from the wall, which is never exactly zero.
///
/// Control volumes also need finite quantities at vertices on the wall itself.
pub(crate) fn distance_from(field: Field) -> Expr {
    const LEAST: f64 = 1e-15;
    field.value(0).max(&LEAST.into())
}

impl Turbulence {
    pub fn add_fields(problem: &mut Problem, model: TurbulenceModel) -> Self {
        let mut add = |name: &str| problem.add_field(name, 1, Element::Linear);
        let has_viscosity = model == TurbulenceModel::Viscosity;
        let turbulence = Turbulence {
            model,
            strength: add(if has_viscosity {
                "turbulence"
            } else {
                "turbulent_energy"
            }),
            frequency: (!has_viscosity).then(|| add("turbulent_frequency")),
            distance: add("wall_distance"),
            swirl: None,
            is_resolved: false,
        };
        if let Some(frequency) = turbulence.frequency {
            problem.set_largest_change(frequency, 1.5);
        }
        turbulence
    }

    /// The unknowns, which are those for which the fluid carries turbulence along.
    pub fn unknowns(&self) -> impl Iterator<Item = Field> + use<> {
        std::iter::once(self.strength).chain(self.frequency)
    }

    fn limits_stress(&self) -> bool {
        self.model == TurbulenceModel::ShearStress
    }

    /// Sets the distances from walls in the state that a solution starts from.
    ///
    /// Without walls, they are practically infinite.
    pub fn set_distances(&self, problem: &Problem, state: &mut State, walls: &[BoundaryId]) {
        // Less makes the profile too steep for coarse cells. More hardly helps for the
        // viscosity. The energy changes more suddenly, between 5 and 20 viscous lengths.
        let offset = match self.frequency {
            _ if self.is_resolved => 0.0,
            Some(_) => 1.0,
            None => 0.3,
        };
        let nearest = NearestFacet::new(problem.mesh(), walls);
        problem.set_values(state, self.distance, 0, |_, position| match &nearest {
            Some(nearest) => {
                let (distance, height) = nearest.find(position);
                distance + offset * height
            }
            None => 1e10,
        });
    }

    /// The quantity in `strength` without the negative values of inaccurate solutions.
    fn positive(&self) -> Expr {
        self.strength.value(0).max(&Expr::constant(0.0))
    }

    /// The kinematic viscosity caused by turbulence.
    ///
    /// `viscosity` is that of the fluid, also divided by the density.
    pub fn eddy_viscosity(&self, problem: &Problem, velocity: Field, viscosity: &Expr) -> Expr {
        if let Some(frequency) = self.frequency {
            let distance = distance_from(self.distance);
            let energy = self.positive();
            let fields = (&energy, frequency, &distance);
            let gradient = flow_gradient(problem, velocity, self.swirl);
            return limited_viscosity(&gradient, fields, viscosity, self.limits_stress());
        }
        let ratio = self.positive() / viscosity;
        self.positive() * damping(&ratio)
    }

    /// The energy per mass and the frequency, for models with these.
    pub fn energy_and_frequency(&self) -> Option<(Expr, Expr)> {
        let frequency = frequency(self.frequency?, &distance_from(self.distance));
        Some((self.positive(), frequency))
    }

    /// Adds the generation, transport and decay of turbulence.
    ///
    /// `viscosity` is the kinematic viscosity of the fluid. The equation is multiplied
    /// by `density`, which only changes its size.
    ///
    /// Returns what is needed to stabilize the transport, also for a flow of control volumes.
    /// Turbulence is generated and decays everywhere, so its balance does not matter as much.
    pub fn add_transport(
        &self,
        problem: &mut Problem,
        region: Region,
        velocity: Field,
        density: &Expr,
        viscosity: &Expr,
    ) -> Vec<Transported> {
        if let Some(frequency) = self.frequency {
            let fields = (self.strength, frequency, self.distance);
            return add_frequency_transport(
                problem,
                region,
                (velocity, self.swirl),
                fields,
                (density, viscosity),
                self.limits_stress(),
            );
        }
        let gradient = flow_gradient(problem, velocity, self.swirl);
        let squares =
            [(0, 1), (1, 2), (2, 0)].map(|(i, j)| (&gradient[i][j] - &gradient[j][i]).pow(2.0));
        let slot = self.strength.value_slot(0);
        let slopes: Vec<Expr> = (0..problem.dimension())
            .map(|axis| self.strength.derivative(0, axis))
            .collect();
        let value = self.strength.value(0);
        let balance = ViscosityBalance::new(
            (&value, &delayed(&value)),
            &slopes,
            &sum(squares),
            &distance_from(self.distance),
            viscosity,
        );
        let transport = material_rate(problem, velocity, self.strength, 0);
        let excess = density * (transport - balance.source);
        problem.add_term(region, slot, excess.clone());
        let diffusivity = density * balance.diffusivity;
        let flux: Vec<Expr> = slopes.iter().map(|slope| &diffusivity * slope).collect();
        add_flux(problem, region, self.strength, 0, &flux);
        vec![Transported {
            field: self.strength,
            excess: excess + density * self.strength.rate(0),
            diffusivity,
        }]
    }

    /// Adds the change of the turbulence with time.
    ///
    /// `is_moving` is whether the distance from walls changes, because they
    /// move.
    pub fn add_storage(
        &self,
        problem: &mut Problem,
        region: Region,
        density: &Expr,
        is_moving: bool,
    ) {
        for field in self.unknowns() {
            let slot = field.value_slot(0);
            problem.add_term(region, slot, density * field.rate(0));
            if is_moving && let Some(change) = self.change_with_distance(field, density) {
                problem.add_term(region, slot, change);
            }
        }
    }

    /// What the movement of walls adds to the balance of an unknown.
    pub fn change_with_distance(&self, field: Field, density: &Expr) -> Option<Expr> {
        // The field contains the logarithm of the distance.
        (Some(field) == self.frequency)
            .then(|| -(density * self.distance.rate(0) / distance_from(self.distance)))
    }

    /// Lets turbulent fluid enter.
    ///
    /// `ratio` is the viscosity by the turbulence compared to `viscosity`, that of the
    /// fluid. `fluctuation` is the typical change of the velocity, which only matters
    /// for models with an energy. There is no effect where the given velocity is outwards.
    pub fn add_inlet(
        &self,
        problem: &mut Problem,
        side: Region,
        velocity: &[Expr],
        (density, viscosity): (&Expr, &Expr),
        ratio: &Expr,
        fluctuation: &Expr,
    ) {
        const RESISTANCE: f64 = 10.0;
        /// Smallest velocity through the boundary that matters, compared to its size.
        const NEGLIGIBLE: f64 = 1e-6;
        let through = sum((velocity.iter().enumerate()).map(|(i, value)| value * Expr::normal(i)));
        let speed = (sum(velocity.iter().map(|value| value.pow(2.0))) + TINY).sqrt();
        let leaving = through.max(&Expr::constant(0.0));
        let is_leaving = &leaving / (through.abs() + NEGLIGIBLE * speed);
        let spreading = ratio * viscosity;
        let exchange = RESISTANCE
            * density
            * (1.0 - is_leaving)
            * (through.abs() + spreading * steepest_slope(problem, self.strength));
        for (field, value) in self.incoming(viscosity, ratio, fluctuation) {
            let difference = field.value(0) - value;
            problem.add_term(side, field.value_slot(0), &exchange * difference);
        }
    }

    /// The unknowns in fluid that comes from outside.
    fn incoming(&self, viscosity: &Expr, ratio: &Expr, fluctuation: &Expr) -> Vec<(Field, Expr)> {
        let spreading = ratio * viscosity;
        let Some(frequency) = self.frequency else {
            return vec![(self.strength, spreading)];
        };
        let energy = 1.5 * fluctuation.pow(2.0);
        // Next to walls, where the velocity is low, the frequency is high.
        let distance = distance_from(self.distance);
        let near_wall = 80.0 * viscosity / distance.pow(2.0);
        let value = &energy / spreading + near_wall;
        vec![
            (frequency, (value * distance).ln()),
            (self.strength, energy),
        ]
    }

    /// Values of the unknowns that the solution can start from.
    ///
    /// `ratio` is the viscosity by the turbulence compared to that of the fluid for the
    /// models without an energy. The others start with fully developed turbulence for a
    /// typical `speed` of the flow, as it decays faster than it develops. The speed is
    /// zero if it is not known.
    pub fn initial_values(&self, viscosity: &Expr, ratio: f64, speed: f64) -> Vec<(Field, Expr)> {
        const FRICTION: f64 = 0.04;
        /// Distance in units of the viscous layer if the speed is not known.
        const TYPICAL_DISTANCE: f64 = 300.0;
        let Some(frequency) = self.frequency else {
            return vec![(self.strength, ratio * viscosity)];
        };
        let distance = distance_from(self.distance);
        let friction_velocity = if speed > 0.0 {
            Expr::constant(FRICTION * speed)
        } else {
            TYPICAL_DISTANCE * viscosity / &distance
        };
        // The energy vanishes in the viscous layer, where the frequency is highest.
        let square = (&friction_velocity * &distance / viscosity).pow(2.0);
        let energy = friction_velocity.pow(2.0) / 0.3 * &square / (&square + 100.0);
        let value = friction_velocity / (0.3 * KARMAN) + 80.0 * viscosity / distance;
        vec![(self.strength, energy), (frequency, value.ln())]
    }

    /// The slower flow along walls that a solution can start from, if a fluid of the
    /// given `speed` flows past `walls`.
    ///
    /// Far from it, a solution would first have to form this layer, which takes many
    /// steps with thin cells there.
    pub fn starting_layer(
        &self,
        problem: &Problem,
        walls: &[BoundaryId],
        viscosity: &Expr,
        speed: f64,
    ) -> Option<StartingLayer> {
        let mut range = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        let mesh = problem.mesh();
        for facet in mesh.boundary_facets() {
            if walls.contains(&facet.boundary) {
                let vertices = mesh.cell_vertices(facet.cell);
                for &corner in facet_vertices(mesh.dimension(), facet.facet) {
                    let position = mesh.vertices()[vertices[corner]];
                    for axis in 0..3 {
                        range[0][axis] = range[0][axis].min(position[axis]);
                        range[1][axis] = range[1][axis].max(position[axis]);
                    }
                }
            }
        }
        let extent = (0..3).map(|axis| (range[1][axis] - range[0][axis]).powi(2));
        let length = extent.sum::<f64>().sqrt();
        if !(length.is_finite() && length > 0.0 && speed > 0.0) {
            return None;
        }
        // Half of what forms along a flat plate of this length.
        let thickness = 0.185 * length * (viscosity / (speed * length)).pow(0.2);
        let distance = distance_from(self.distance);
        let ratio = (&distance / thickness).min(&1.0.into());
        let friction_velocity = 0.035 * speed;
        let viscosity = KARMAN * friction_velocity * distance * (1.0 - &ratio).pow(2.0);
        Some(StartingLayer {
            slowdown: ratio.pow(1.0 / 7.0),
            strength: self.frequency.is_none().then_some(viscosity),
        })
    }

    /// The flow at the edge of the mesh next to a wall, as seen from the wall.
    fn wall_layer(
        &self,
        problem: &Problem,
        velocity: Field,
        motion: &[Expr],
        viscosity: &Expr,
    ) -> WallLayer {
        let dimension = problem.dimension();
        let height = distance_from(self.distance);
        // The one around the axis comes last.
        let velocity = (0..dimension).map(|i| velocity.value(i));
        let velocity = velocity.chain(self.swirl.map(|swirl| swirl.value(0)));
        let velocity: Vec<Expr> = velocity
            .enumerate()
            .map(|(i, value)| match motion.get(i) {
                Some(motion) => value - motion,
                None => value,
            })
            .collect();
        let through = sum((0..dimension).map(|i| &velocity[i] * Expr::normal(i)));
        let along: Vec<Expr> = (velocity.iter().enumerate())
            .map(|(i, value)| match i < dimension {
                true => value - &through * Expr::normal(i),
                false => value.clone(),
            })
            .collect();
        // Far below any relevant velocity in this layer.
        let floor = 1e-3 * viscosity / &height;
        let speed = (sum(along.iter().map(|v| v.pow(2.0))) + floor.pow(2.0)).sqrt();
        let reynolds = &speed * &height / viscosity;
        let distance = match self.frequency {
            None => wall_units(&reynolds),
            Some(_) => wall_distance(&reynolds, self.limits_stress()),
        };
        WallLayer {
            distance,
            through,
            along,
            speed,
        }
    }

    /// The heat that passes from a wall into the fluid per area and difference between
    /// their temperatures, by the profile of Kader.
    ///
    /// The temperature of the fluid is that at the edge of the mesh. `viscosity` is
    /// kinematic, and `capacity` the heat capacity per volume. `motion` is the velocity of
    /// the wall, or empty for one at rest.
    pub fn heat_transfer(
        &self,
        problem: &Problem,
        (velocity, motion): (Field, &[Expr]),
        viscosity: &Expr,
        capacity: &Expr,
        conductivity: &Expr,
    ) -> Expr {
        let y = self
            .wall_layer(problem, velocity, motion, viscosity)
            .distance;
        let prandtl = viscosity * capacity / conductivity;
        let blending = 0.01 * (&prandtl * &y).pow(4.0) / (1.0 + 5.0 * prandtl.pow(3.0) * &y);
        let layer = (3.85 * prandtl.pow(1.0 / 3.0) - 1.3).pow(2.0) + 2.12 * prandtl.ln();
        // The difference of the temperatures, in units like those of the velocity.
        let difference = &prandtl * &y * (-&blending).exp()
            + (2.12 * (1.0 + &y).ln() + layer) * (-1.0 / blending).exp();
        let friction_velocity = y * viscosity / distance_from(self.distance);
        capacity * friction_velocity / difference
    }

    /// The friction on a wall as a force per area, and the distance of the edge of the
    /// mesh from the wall in units of the viscous layer.
    ///
    /// `viscosity` is kinematic. `motion` is the velocity of the wall, or empty for one at
    /// rest. If there is a velocity around the axis, its friction and motion come last.
    pub fn wall_friction(
        &self,
        problem: &Problem,
        (velocity, motion): (Field, &[Expr]),
        density: &Expr,
        viscosity: &Expr,
    ) -> (Vec<Expr>, Expr) {
        let layer = self.wall_layer(problem, velocity, motion, viscosity);
        let friction_velocity = &layer.distance * viscosity / distance_from(self.distance);
        let friction = density * friction_velocity.pow(2.0) / layer.speed;
        let force = layer.along.iter().map(|along| &friction * along);
        (force.collect(), layer.distance)
    }

    /// Adds the friction at a wall, which must be one of those for the distances.
    ///
    /// `viscosity` is kinematic.
    pub fn add_wall(
        &self,
        problem: &mut Problem,
        wall: &TurbulentWall<'_>,
        (velocity, pressure): (Field, Field),
        density: &Expr,
        viscosity: &Expr,
    ) {
        const RESISTANCE: f64 = 100.0;
        /// The turbulence next to the wall determines its friction.
        const EXCHANGE: f64 = 400.0;
        const INERTIA: f64 = 10.0;
        let &TurbulentWall {
            side,
            motion,
            displacement,
        } = wall;
        let dimension = problem.dimension();
        // At the edge of the mesh, this is the height of the bridged layer.
        let height = distance_from(self.distance);
        let normal = |axis: usize| Expr::normal(axis);
        let WallLayer {
            through,
            along,
            speed,
            distance,
        } = self.wall_layer(problem, velocity, motion, viscosity);
        let reynolds = &speed * &height / viscosity;
        let friction_velocity = distance * viscosity / &height;
        let friction = density * friction_velocity.pow(2.0) / &speed;

        // Nothing passes the wall. The pressure of the fluid is the exact force.
        let total = density * (viscosity + self.eddy_viscosity(problem, velocity, viscosity));
        let stress = flow_stress(problem, velocity, pressure, &total);
        let traction = sum((0..dimension).flat_map(|i| {
            let row = &stress[i];
            (0..dimension).map(move |j| &row[j] * Expr::normal(i) * Expr::normal(j))
        }));
        // Including the speed through the wall keeps this stable where the flow hits it.
        let total_speed = (speed.pow(2.0) + through.pow(2.0)).sqrt();
        let resistance = (RESISTANCE * total * steepest_slope(problem, velocity)
            + INERTIA * density * total_speed)
            * &through;
        for (i, along) in along.iter().enumerate() {
            if i >= dimension {
                let swirl = self.swirl.expect("there is a velocity around the axis");
                problem.add_term(side, swirl.value_slot(0), &friction * along);
                continue;
            }
            let force = &friction * along + (&resistance - &traction) * normal(i);
            if let Some(displacement) = displacement {
                problem.add_term(side, displacement.value_slot(i), -&force);
            }
            problem.add_term(side, velocity.value_slot(i), force);
        }
        problem.add_term(side, pressure.value_slot(0), through);

        let slope = steepest_slope(problem, self.strength);
        let mut prescribe = |field: Field, value: &Expr, spreading: &Expr| {
            let exchange = EXCHANGE * density * (viscosity + spreading) * &slope;
            let difference = field.value(0) - value;
            problem.add_term(side, field.value_slot(0), exchange * difference);
        };
        // The viscosity grows in proportion to the distance from the wall.
        let expected = KARMAN * &friction_velocity * &height;
        match self.frequency {
            None => prescribe(self.strength, &expected, &expected),
            Some(frequency) => {
                let (energy, value) = wall_turbulence(&reynolds, self.limits_stress());
                let unit = friction_velocity.pow(2.0);
                prescribe(self.strength, &(energy * &unit), &expected);
                prescribe(
                    frequency,
                    &(value + (unit * &height / viscosity).ln()),
                    &expected,
                );
            }
        }
    }
}

/// What becomes of the quantity in the model with one equation, without its transport.
pub(crate) struct ViscosityBalance {
    /// What is generated beyond what decays, per time.
    pub source: Expr,
    pub diffusivity: Expr,
}

impl ViscosityBalance {
    /// `value` is the quantity, also at the beginning of a step, and `slopes` its derivatives.
    /// `viscosity` is kinematic.
    pub fn new(
        (value, former): (&Expr, &Expr),
        slopes: &[Expr],
        squared_vorticity: &Expr,
        distance: &Expr,
        viscosity: &Expr,
    ) -> Self {
        let zero = Expr::constant(0.0);
        let nu = value.max(&zero);
        let ratio = &nu / viscosity;
        // Prevents divisions by zero where nothing moves.
        let floor = 1e-6 * viscosity / distance.pow(2.0);
        let vorticity = (squared_vorticity + floor.pow(2.0)).sqrt();
        let layer = (KARMAN * distance).pow(2.0);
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
        let steepness = sum(slopes.iter().map(|slope| slope.pow(2.0)));
        let source = PRODUCTION * strain * former.max(&zero)
            - DESTRUCTION * decay * (&nu / distance).pow(2.0)
            + GRADIENT / DIFFUSION * steepness;
        // Inaccurate solutions can have negative values. These generate turbulence as
        // well, or else a flow without any would be a solution.
        let negative = value - &nu;
        let recovery = DESTRUCTION * (&negative / distance).pow(2.0)
            - RECOVERY * PRODUCTION * &vorticity * &negative;
        let cube = (&negative / viscosity).pow(3.0);
        let spreading = nu + negative * (16.0 + &cube) / (16.0 - cube);
        ViscosityBalance {
            source: source + recovery,
            diffusivity: (viscosity + spreading) / DIFFUSION,
        }
    }
}

/// How fast a field can change at most next to a boundary, compared to its values there.
///
/// It is one divided by the height of the cells for linear elements.
pub(crate) fn steepest_slope(problem: &Problem, field: Field) -> Expr {
    let axes = 0..problem.dimension();
    let pairs = axes.clone().flat_map(|i| axes.clone().map(move |j| (i, j)));
    let square = sum(pairs.map(|(i, j)| Expr::normal(i) * cell_metric(i, j) * Expr::normal(j)));
    let steepness = match problem.element(field) {
        Element::Linear => 1.0,
        _ => 4.0,
    };
    0.5 * steepness * square.sqrt()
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
pub(crate) fn damping(ratio: &Expr) -> Expr {
    let cube = ratio.pow(3.0);
    &cube / (&cube + VISCOUS.powi(3))
}

/// The distance from a wall in units of the viscous layer, `y u* / ν`.
///
/// `reynolds` is formed with the velocity at this distance. The velocity in units of
/// the friction velocity `u*` follows the profile of Reichardt, with own constants that fit the
/// turbulence model to 3 % at all distances.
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
