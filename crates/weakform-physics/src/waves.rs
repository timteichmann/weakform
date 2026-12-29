//! Electromagnetic waves.
//!
//! For those of a single frequency, all quantities are complex amplitudes that stand for
//! the real part of their product with `exp(i ω t)`.

use weakform_fem::{Amplitude, Coordinates, Error, Field, Problem, Region, imaginary_unit};
use weakform_symbolic::{Expr, Slot, Symbol, sum};

/// In a vacuum, in meters per second.
const SPEED_OF_LIGHT: f64 = 299_792_458.0;

/// The electric field of a wave.
///
/// It has three components on edge elements in three dimensions. In two
/// dimensions it either has two components in the plane, on edge elements, or a
/// single one perpendicular to it. In one dimension it is perpendicular to the
/// axis. Then the direction of the field is `y`.
#[derive(Clone, Copy, Debug)]
pub struct Wave {
    pub amplitude: Amplitude,
}

/// A combination of slots of a field with factors.
type Combination = Vec<(Slot, Expr)>;

/// The components of the curl of a field, see [`Wave::curl_axes`].
fn curl(problem: &Problem, field: Field) -> Vec<Combination> {
    let one = || Expr::constant(1.0);
    let minus = || Expr::constant(-1.0);
    let d = |component: usize, axis: usize| field.derivative_slot(component, axis);
    let is_axisymmetric = problem.coordinates() == Coordinates::Axisymmetric;
    match (problem.dimension(), field.components()) {
        (1, 1) => vec![vec![(d(0, 0), one())]],
        (2, 1) if is_axisymmetric => {
            let hoop = (field.value_slot(0), 1.0 / Expr::coordinate(0));
            vec![vec![(d(0, 1), minus())], vec![(d(0, 0), one()), hoop]]
        }
        (2, 1) => vec![vec![(d(0, 1), one())], vec![(d(0, 0), minus())]],
        // The angle comes after the axis, which reverses the orientation.
        (2, 2) if is_axisymmetric => vec![vec![(d(0, 1), one()), (d(1, 0), minus())]],
        (2, 2) => vec![vec![(d(1, 0), one()), (d(0, 1), minus())]],
        (3, 3) => [(1, 2), (2, 0), (0, 1)]
            .map(|(i, j)| vec![(d(j, i), one()), (d(i, j), minus())])
            .to_vec(),
        _ => panic!("the number of components does not suit the dimension"),
    }
}

fn evaluate(combination: &Combination, map: impl Fn(Slot) -> Slot) -> Expr {
    let terms = combination.iter();
    sum(terms.map(|(slot, factor)| factor * Expr::symbol(Symbol::Field(map(*slot)))))
}

/// The part of a vector along a boundary.
fn tangential(vector: &[Expr]) -> Vec<Expr> {
    if vector.len() == 1 {
        return vector.to_vec();
    }
    let outward = sum(vector.iter().enumerate().map(|(i, v)| v * Expr::normal(i)));
    let parts = vector.iter().enumerate();
    parts.map(|(i, v)| v - &outward * Expr::normal(i)).collect()
}

/// The tangential electric field of a wave that enters through a boundary, plus its
/// tangential magnetic field in the same units.
fn entering(field: &[Expr], direction: Option<&[Expr]>) -> Vec<Expr> {
    let along = tangential(field);
    let Some(direction) = direction else {
        return along.iter().map(|value| 2.0 * value).collect();
    };
    let axes = direction.iter().enumerate();
    let inward = -sum(axes.map(|(i, d)| d * Expr::normal(i)));
    let mut result: Vec<Expr> = along.iter().map(|value| value * (1.0 + &inward)).collect();
    if field.len() > 1 {
        // The magnetic field has a part from the field across the boundary.
        let axes = field.iter().enumerate();
        let outward = sum(axes.map(|(i, value)| value * Expr::normal(i)));
        for (value, d) in result.iter_mut().zip(tangential(direction)) {
            *value = &*value + &outward * d;
        }
    }
    result
}

/// The flux of energy for each axis of the problem from the components of the
/// electric and of the magnetic field.
fn energy_flux(problem: &Problem, electric: &[Expr], magnetic: &[Expr]) -> Vec<Expr> {
    let orientation = match problem.coordinates() {
        Coordinates::Cartesian => 1.0,
        Coordinates::Axisymmetric => -1.0,
    };
    let spread = |axes: &[usize], values: &[Expr]| {
        let mut result: [Expr; 3] = [0.0, 0.0, 0.0].map(Expr::constant);
        for (&axis, value) in axes.iter().zip(values) {
            result[axis] = value.clone();
        }
        result
    };
    let count = electric.len();
    let e = spread(electric_axes(problem.dimension(), count), electric);
    let h = spread(curl_axes(problem.dimension(), count), magnetic);
    (0..problem.dimension())
        .map(|axis| {
            let (j, k) = ((axis + 1) % 3, (axis + 2) % 3);
            orientation * (&e[j] * &h[k] - &e[k] * &h[j])
        })
        .collect()
}

/// Which of three axes the components of the electric field have.
///
/// Axisymmetric problems have the axes `r`, `z` and the angle.
fn electric_axes(dimension: usize, components: usize) -> &'static [usize] {
    match (dimension, components) {
        (1, _) => &[1],
        (2, 1) => &[2],
        (2, _) => &[0, 1],
        _ => &[0, 1, 2],
    }
}

/// Which of three axes the components of the magnetic field have.
fn curl_axes(dimension: usize, components: usize) -> &'static [usize] {
    match (dimension, components) {
        (1, _) => &[2],
        (2, 1) => &[0, 1],
        (2, _) => &[2],
        _ => &[0, 1, 2],
    }
}

/// Electromagnetic waves of any shape in time.
///
/// The magnetic flux density is the curl of a vector potential, whose rate of change is the
/// negative electric field. The potential is multiplied by the speed of light in a vacuum, so
/// both fields have values of a similar size. Both have the same components, as those of a
/// [`Wave`].
#[derive(Clone, Copy, Debug)]
pub struct Pulse {
    pub field: Field,
    pub potential: Field,
}

/// Fields of absorbing layers that remember the past, see [`Pulse::add_absorption`].
#[derive(Clone, Debug)]
pub struct Memory {
    /// With a component for each one of the magnetic field, on discontinuous elements.
    pub magnetic: Vec<Field>,
    /// Like the electric field.
    pub electric: Option<Field>,
}

/// The number of axes along which absorbing layers stretch lengths, including the
/// angle around an axis.
fn stretched_axes(problem: &Problem) -> usize {
    match problem.coordinates() {
        Coordinates::Cartesian => problem.dimension(),
        Coordinates::Axisymmetric => 3,
    }
}

impl Pulse {
    fn components(&self) -> Vec<Expr> {
        let components = 0..self.field.components();
        components.map(|i| self.field.value(i)).collect()
    }

    /// Adds Maxwell's equations.
    pub fn add_propagation(
        &self,
        problem: &mut Problem,
        region: Region,
        permeability: &Expr,
        permittivity: &Expr,
        conductivity: &Expr,
    ) {
        let strengths = self.magnetic_field(problem, permeability);
        for (combination, strength) in curl(problem, self.field).iter().zip(&strengths) {
            for (test, factor) in combination {
                problem.add_term(region, *test, -(factor * strength));
            }
        }
        for i in 0..self.field.components() {
            let current = permittivity * self.field.rate(i) + conductivity * self.field.value(i);
            problem.add_term(region, self.field.value_slot(i), current);
            let rate = self.potential.rate(i) + SPEED_OF_LIGHT * self.field.value(i);
            // In the units of the other equation.
            problem.add_term(region, self.potential.value_slot(i), permittivity * rate);
        }
    }

    /// Adds Maxwell's equations in a layer that absorbs waves without a reflection.
    ///
    /// Lengths along each axis are stretched by `1 + rate / (i ω)`, where the rates per
    /// time grow smoothly from zero. All fields start from zero there.
    pub fn add_absorption(
        &self,
        problem: &mut Problem,
        region: Region,
        permeability: &Expr,
        permittivity: &Expr,
        rates: &[Expr; 3],
        memory: &Memory,
    ) {
        let count = self.field.components();
        let stretched = stretched_axes(problem);
        let others = |i: usize| [(i + 1) % 3, (i + 2) % 3];
        // Each division by a stretch is a difference that follows with a delay.
        let mut strengths = self.magnetic_field(problem, permeability);
        let axes = curl_axes(problem.dimension(), count);
        for (row, (strength, &axis)) in strengths.iter_mut().zip(axes).enumerate() {
            let mut numerator = rates[axis].clone();
            let divisors = others(axis).into_iter().filter(|&j| j < stretched);
            for (field, j) in memory.magnetic.iter().zip(divisors) {
                let unit = SPEED_OF_LIGHT * permeability;
                let value = &unit * &*strength;
                let change = field.rate(row) + &rates[j] * field.value(row);
                let change = change - (&rates[j] - &numerator) * value;
                problem.add_term(region, field.value_slot(row), permittivity * change);
                *strength = &*strength - field.value(row) / unit;
                numerator = 0.0.into();
            }
        }
        for (combination, strength) in curl(problem, self.field).iter().zip(&strengths) {
            for (test, factor) in combination {
                problem.add_term(region, *test, -(factor * strength));
            }
        }
        for (i, &axis) in electric_axes(problem.dimension(), count).iter().enumerate() {
            let [j, k] = others(axis);
            let [own, first, second] = [axis, j, k].map(|axis| &rates[axis]);
            let value = self.field.value(i);
            // The integral of the field, which fades with the rate of its own axis.
            let past = match memory.electric {
                Some(field) => {
                    let change = field.rate(i) + own * field.value(i) - (second - own) * &value;
                    problem.add_term(region, field.value_slot(i), permittivity * change);
                    field.value(i)
                }
                None => -(second / SPEED_OF_LIGHT) * self.potential.value(i),
            };
            let current = self.field.rate(i) + (first + second - own) * &value;
            let current = current + (first - own) * past;
            problem.add_term(region, self.field.value_slot(i), permittivity * current);
            let rate = self.potential.rate(i) + SPEED_OF_LIGHT * value;
            problem.add_term(region, self.potential.value_slot(i), permittivity * rate);
        }
    }

    /// How many fields [`Memory::magnetic`] needs, and whether [`Memory::electric`] is
    /// necessary.
    pub fn memory(&self, problem: &Problem) -> (usize, bool) {
        let stretched = stretched_axes(problem);
        let count = self.field.components();
        let axes = curl_axes(problem.dimension(), count).iter();
        let divisors = axes.map(|axis| (0..stretched).filter(|j| j != axis).count());
        let mut electric = electric_axes(problem.dimension(), count).iter();
        (
            divisors.max().unwrap_or(0),
            electric.any(|&axis| axis < stretched),
        )
    }

    /// Adds a current density in a volume, or a current per width on a surface.
    pub fn add_current(&self, problem: &mut Problem, region: Region, density: &[Expr]) {
        for (i, density) in density.iter().enumerate() {
            problem.add_term(region, self.field.value_slot(i), density.clone());
        }
    }

    /// Adds a boundary like [`Wave::add_admittance`].
    pub fn add_admittance(&self, problem: &mut Problem, region: Region, admittance: &Expr) {
        for (i, value) in tangential(&self.components()).into_iter().enumerate() {
            problem.add_term(region, self.field.value_slot(i), admittance * value);
        }
    }

    /// Adds a wave that enters like [`Wave::add_incoming`].
    pub fn add_incoming(
        &self,
        problem: &mut Problem,
        region: Region,
        admittance: &Expr,
        field: &[Expr],
        direction: Option<&[Expr]>,
    ) {
        for (i, value) in entering(field, direction).into_iter().enumerate() {
            problem.add_term(region, self.field.value_slot(i), -(admittance * value));
        }
    }

    /// The magnetic field strength for each axis of the curl.
    pub fn magnetic_field(&self, problem: &Problem, permeability: &Expr) -> Vec<Expr> {
        let curl = curl(problem, self.potential);
        let strengths = curl
            .iter()
            .map(|c| evaluate(c, |slot| slot) / (SPEED_OF_LIGHT * permeability));
        strengths.collect()
    }

    /// The flux of energy for each axis of the problem.
    pub fn energy_flux(&self, problem: &Problem, permeability: &Expr) -> Vec<Expr> {
        let magnetic = self.magnetic_field(problem, permeability);
        energy_flux(problem, &self.components(), &magnetic)
    }

    /// The energy of both fields per volume.
    pub fn energy(&self, problem: &Problem, permeability: &Expr, permittivity: &Expr) -> Expr {
        let square = |values: Vec<Expr>| sum(values.into_iter().map(|value| value.pow(2.0)));
        let magnetic = square(self.magnetic_field(problem, permeability));
        0.5 * (permittivity * square(self.components()) + permeability * magnetic)
    }
}

impl Wave {
    /// Which of three axes the components of the electric field have.
    ///
    /// Axisymmetric problems have the axes `r`, `z` and the angle.
    pub fn electric_axes(&self, problem: &Problem) -> &'static [usize] {
        electric_axes(problem.dimension(), self.amplitude.components())
    }

    /// Which of three axes the components of the magnetic field have.
    pub fn curl_axes(&self, problem: &Problem) -> &'static [usize] {
        curl_axes(problem.dimension(), self.amplitude.components())
    }

    /// The components of the curl of the amplitude.
    fn curl(&self, problem: &Problem) -> Vec<(Combination, Expr)> {
        let curl = curl(problem, self.amplitude.field).into_iter();
        curl.map(|combination| {
            let parts = combination.iter();
            let value = sum(parts.map(|(slot, factor)| factor * self.amplitude.at(*slot)));
            (combination, value)
        })
        .collect()
    }

    fn components(&self) -> Vec<Expr> {
        let axes = 0..self.amplitude.components();
        axes.map(|i| self.amplitude.value(i)).collect()
    }

    /// Adds values for each component to the equation of the field.
    fn add_values(
        &self,
        problem: &mut Problem,
        region: Region,
        values: impl IntoIterator<Item = Expr>,
    ) -> Result<(), Error> {
        for (i, value) in values.into_iter().enumerate() {
            let test = self.amplitude.field.value_slot(i);
            self.amplitude.add_term(problem, region, test, &value)?;
        }
        Ok(())
    }

    /// Adds Maxwell's equations.
    ///
    /// The permeability has a value for each component of the curl and the
    /// permittivity one for each component of the field. Losses are a negative
    /// imaginary part of the permittivity, such as `-conductivity / ω`.
    pub fn add_propagation(
        &self,
        problem: &mut Problem,
        region: Region,
        permeability: &[Expr],
        permittivity: &[Expr],
    ) -> Result<(), Error> {
        for ((combination, curl), permeability) in self.curl(problem).iter().zip(permeability) {
            let strength = curl / permeability;
            for (test, factor) in combination {
                let term = factor * &strength;
                self.amplitude.add_term(problem, region, *test, &term)?;
            }
        }
        let square = -self.amplitude.angular_frequency.powi(2);
        let pairs = self.components().into_iter().zip(permittivity);
        let terms = pairs.map(|(value, permittivity)| square * permittivity * value);
        self.add_values(problem, region, terms)
    }

    /// The factor of currents in the equation.
    fn current_factor(&self) -> Expr {
        self.amplitude.angular_frequency * imaginary_unit()
    }

    /// Adds a current density in a volume, or a current per width on a surface.
    pub fn add_current(
        &self,
        problem: &mut Problem,
        region: Region,
        density: &[Expr],
    ) -> Result<(), Error> {
        let factor = self.current_factor();
        let terms = density.iter().map(|density| &factor * density);
        self.add_values(problem, region, terms)
    }

    /// Adds a boundary at which the tangential magnetic field is the electric one
    /// times an admittance.
    ///
    /// With that of the material, the root of permittivity by permeability, waves
    /// leave without a reflection if they hit the boundary at a right angle.
    pub fn add_admittance(
        &self,
        problem: &mut Problem,
        region: Region,
        admittance: &Expr,
    ) -> Result<(), Error> {
        let factor = self.current_factor() * admittance;
        let values = tangential(&self.components()).into_iter();
        self.add_values(problem, region, values.map(|value| &factor * value))
    }

    /// Adds a plane wave that enters through a boundary with an admittance.
    ///
    /// Without a direction, a unit vector, the wave enters at a right angle.
    pub fn add_incoming(
        &self,
        problem: &mut Problem,
        region: Region,
        admittance: &Expr,
        field: &[Expr],
        direction: Option<&[Expr]>,
    ) -> Result<(), Error> {
        let factor = -self.current_factor() * admittance;
        let values = entering(field, direction).into_iter();
        self.add_values(problem, region, values.map(|value| &factor * value))
    }

    /// The square of the amplitude of the electric field.
    pub fn squared_amplitude(&self) -> Expr {
        self.amplitude.square()
    }

    /// The real and the imaginary parts of the electric and of the magnetic field strength.
    ///
    /// Without a field for the imaginary part, they belong to the time of the solution, and
    /// are the amplitudes only at phase zero.
    pub fn amplitudes(
        &self,
        problem: &Problem,
        permeability: &Expr,
    ) -> Result<[[Vec<Expr>; 2]; 2], Error> {
        let factor = imaginary_unit() / (self.amplitude.angular_frequency * permeability);
        let magnetic = self.curl(problem).into_iter();
        let magnetic: Vec<Expr> = magnetic.map(|(_, curl)| &factor * curl).collect();
        let mut result: [[Vec<Expr>; 2]; 2] = Default::default();
        for (index, values) in [self.components(), magnetic].iter().enumerate() {
            for value in values {
                for (result, part) in result.iter_mut().zip(self.amplitude.parts(value)?) {
                    result[index].push(part);
                }
            }
        }
        Ok(result)
    }

    /// The flux of energy for each axis of the problem: its mean over time, or,
    /// without a field for the imaginary part, that at the time of the solution.
    pub fn energy_flux(&self, problem: &Problem, permeability: &Expr) -> Result<Vec<Expr>, Error> {
        let [now, other] = self.amplitudes(problem, permeability)?;
        let fluxes =
            [now, other].map(|[electric, magnetic]| energy_flux(problem, &electric, &magnetic));
        let [first, second] = fluxes;
        Ok(match self.amplitude.imaginary {
            None => first,
            Some(_) => first
                .iter()
                .zip(&second)
                .map(|(a, b)| 0.5 * (a + b))
                .collect(),
        })
    }
}

/// Factors for permeabilities and permittivities along three axes that make a
/// layer absorb waves without a reflection.
///
/// `stretch` contains complex factors by which lengths along the axes grow. The
/// permeability and the permittivity are multiplied by the same factors.
pub fn absorbing_factors(stretch: &[Expr; 3]) -> [Expr; 3] {
    std::array::from_fn(|i| &stretch[(i + 1) % 3] * &stretch[(i + 2) % 3] / &stretch[i])
}
