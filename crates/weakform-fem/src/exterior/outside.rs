//! Values in the space outside, far from the surface.

use std::f64::consts::PI;

use weakform_mesh::Point;
use weakform_symbolic::{Expr, Graph, Part, Slot, Symbol};

use super::kernel::Kernel;
use super::pairs::{Ball, Rules};
use super::panel::{FLUXES, Panel, Place, TRACES};
use super::sheet::Sheet;
use super::{PreparedExterior, Surface, extent, waves};
use crate::{Error, Problem, State};

/// Smallest distance from a panel compared to its size. The potential of a panel with a flux is
/// interpolated between the nodes of the trace, which fails nearby.
const NEAREST: f64 = 0.7;

/// Why there is no value at a position.
enum Failure {
    Enclosed,
    /// The position is closer to the surface than this.
    Near(f64),
}

fn place(point: Point) -> Place {
    Place {
        point,
        normal: [0.0; 3],
        weight: 1.0,
        traces: [0.0; TRACES],
        curls: [[0.0; 3]; TRACES],
        fluxes: [0.0; FLUXES],
        shares: [0.0; 3],
    }
}

impl Surface {
    /// The potential and its derivative along the normal for a source, with an imaginary part.
    fn source(&self, wavenumber: Option<f64>, x: &Place, y: &Place) -> [[f64; 2]; 2] {
        // Integrals over an angle do not contain the radius.
        let factor = match self.kernel.is_around_axis() {
            true => y.point[0],
            false => 1.0,
        };
        let [potential, dipole] = match wavenumber {
            Some(k) => {
                let values = waves::values(self.kernel, k, x, y);
                [values.potential, values.dipole]
            }
            None => {
                let values = self.kernel.at(x, y);
                [[values.potential, 0.0], [values.dipole, 0.0]]
            }
        };
        [potential, dipole.map(|part| factor * part)]
    }

    /// The potential for values and what leaves at the unknowns, both with an imaginary part.
    fn potential(
        &self,
        wavenumber: Option<f64>,
        values: &[[f64; 2]],
        leaving: &[[f64; 2]],
        point: Point,
    ) -> Result<[f64; 2], Failure> {
        let x = place(point);
        let rules = Rules::new(self.panels[0].is_line());
        // The product of the last values with the first ones.
        let add = |sum: &mut [f64; 2], factor: [f64; 2], value: [f64; 2]| {
            let product = waves::times(factor, value);
            sum[0] += product[0];
            sum[1] += product[1];
        };
        let mut sum = [0.0; 2];
        let mut angle = 0.0;
        let share = if self.kernel.is_around_axis() {
            1.0 / (2.0 * PI)
        } else {
            1.0
        };
        for panels in std::iter::once(&self.panels[..]).chain(self.images.chunks(self.panels.len()))
        {
            let mut is_done = vec![false; self.unknown_count];
            for panel in panels {
                let (distance, size) = Ball::new(panel).distance(point);
                if distance < NEAREST * size {
                    return Err(Failure::Near(NEAREST * size));
                }
                for y in rules.own(panel) {
                    let [single, dipole] = self.source(wavenumber, &x, &y);
                    let pairs = panel.unknowns.iter().zip(&y.traces);
                    let mut value = [0.0; 2];
                    for (&unknown, trace) in pairs {
                        value[0] += trace * values[unknown][0];
                        value[1] += trace * values[unknown][1];
                    }
                    add(&mut sum, dipole.map(|part| y.weight * part), value);
                    if matches!(self.kernel, Kernel::Current) {
                        // What leaves is the curl, which contains the potential divided by the
                        // radius in addition to the derivative along the normal.
                        let factor = y.weight * y.normal[0];
                        add(&mut sum, single.map(|part| factor * part), value);
                    } else {
                        let [_, plain] = self.source(None, &x, &y);
                        angle += y.weight * plain[0];
                    }
                }
                for (i, &unknown) in panel.unknowns.iter().enumerate() {
                    if !std::mem::replace(&mut is_done[unknown], true) {
                        let node = place(panel.node(i));
                        let [potential, _] = self.source(wavenumber, &x, &node);
                        let factor = share * panel.sign;
                        add(
                            &mut sum,
                            potential.map(|part| factor * part),
                            leaving[unknown],
                        );
                    }
                }
            }
        }
        // The surface seen from a point, as a share of all directions.
        if angle.abs() > 0.5 {
            return Err(Failure::Enclosed);
        }
        Ok(sum)
    }
}

impl PreparedExterior {
    /// The value at a position outside and its rate.
    fn value(&self, problem: &Problem, state: &State, point: Point) -> Result<[f64; 2], Failure> {
        let frequency = state.angular_frequency;
        let data = problem.data(self.field);
        let dofs = self.nodes.iter().map(|n| data.offset + n * data.stride);
        let [cos, sin] = [state.phase().cos(), state.phase().sin()];
        let incoming = |index: usize| match &self.incoming {
            Some([a, b]) => waves::times([a[index], b[index]], [cos, sin]),
            None => [self.distant, 0.0],
        };
        let values = dofs.enumerate().map(|(index, dof)| {
            let imaginary = match frequency {
                0.0 => 0.0,
                frequency => -state.rates[dof] / frequency,
            };
            let [a, b] = incoming(index);
            [state.values[dof] - a, imaginary - b]
        });
        let values: Vec<[f64; 2]> = values.collect();
        let factors = self.factors().expect("it was computed for the matrix");
        let count = values.len();
        let leaving = (0..count).map(|row| {
            let mut sum = [0.0; 2];
            for (part, matrix) in factors.leaving.iter().enumerate() {
                let Some(line) = matrix.get(row * count..(row + 1) * count) else {
                    continue;
                };
                for (factor, value) in line.iter().zip(&values) {
                    let factor = if part == 0 {
                        [*factor, 0.0]
                    } else {
                        [0.0, *factor]
                    };
                    let product = waves::times(factor, *value);
                    sum[0] += product[0];
                    sum[1] += product[1];
                }
            }
            sum
        });
        let leaving: Vec<[f64; 2]> = leaving.collect();
        let sum = self
            .surface
            .potential(self.wavenumber, &values, &leaving, point)?;
        let constant = factors.constant.iter().zip(&values);
        let constant: f64 = constant.map(|(factor, value)| factor * value[0]).sum();
        let wave = match &self.wave {
            Some(parts) => {
                let parts = parts.each_ref().map(|part| part.evaluate(point, 0.0));
                waves::times(parts, [cos, sin])
            }
            None => [self.distant + constant, 0.0],
        };
        Ok([sum[0] + wave[0], -frequency * (sum[1] + wave[1])])
    }
}

impl Problem {
    /// Evaluates a formula of fields, their gradients and the position outside of the mesh,
    /// where the fields continue there, see [`Problem::add_exterior`]. Gives `None` where they
    /// do not.
    pub fn evaluate_outside(
        &self,
        state: &State,
        expr: &Expr,
        position: Point,
    ) -> Result<Option<f64>, Error> {
        if self.exteriors.is_empty() {
            return Ok(None);
        }
        let mut graph = Graph::default();
        let root = graph.insert(&crate::harmonic::momentary(expr)?);
        let program = graph.compile(&[root]);
        self.prepare_exteriors()?;
        let mut inputs = Vec::new();
        for symbol in program.symbols() {
            inputs.push(match *symbol {
                Symbol::Coordinate(axis) => position[axis],
                Symbol::Time => state.time,
                Symbol::AngularFrequency => state.angular_frequency,
                Symbol::Disturbance => 0.0,
                Symbol::LoadShare => 1.0,
                Symbol::Own(_) => f64::NAN,
                Symbol::Field(slot) => match self.slot_outside(state, slot, position)? {
                    Some(value) => value,
                    None => return Ok(None),
                },
                _ => return Ok(None),
            });
        }
        let mut value = [0.0];
        program.evaluate(&inputs, &mut Vec::new(), &mut value);
        Ok(Some(value[0]))
    }

    fn slot_outside(
        &self,
        state: &State,
        slot: Slot,
        position: Point,
    ) -> Result<Option<f64>, Error> {
        let mut exteriors = self.exteriors.iter();
        let Some(exterior) = exteriors.find(|exterior| exterior.field.id() == slot.field) else {
            return Ok(None);
        };
        if let Some(sheet) = &exterior.sheet {
            return self.curl_outside(state, slot, position, (exterior, sheet));
        }
        let value = |point: Point| exterior.value(self, state, point);
        let result = match slot.part {
            Part::Value => value(position).map(|parts| parts[0]),
            Part::Rate => value(position).map(|parts| parts[1]),
            Part::Derivative(axis) | Part::DerivativeRate(axis) => {
                // The potential is smooth, with the distance from the surface as its length.
                let step = 1e-3
                    * extent(&exterior.surface.panels)
                        .min(exterior.wavenumber.map_or(f64::INFINITY, |k| 1.0 / k));
                let part = usize::from(slot.part.is_rate());
                let at = |factor: f64| {
                    let mut point = position;
                    point[axis] += factor * step;
                    value(point).map(|parts| parts[part])
                };
                (|| {
                    let near = at(1.0)? - at(-1.0)?;
                    let far = at(2.0)? - at(-2.0)?;
                    Ok((8.0 * near - far) / (12.0 * step))
                })()
            }
            _ => return Ok(None),
        };
        match result {
            Ok(value) => Ok(Some(value)),
            Err(Failure::Enclosed) => Ok(None),
            Err(Failure::Near(distance)) => Err(Error::Exchange(format!(
                "Position too close to the surface; minimum distance {distance:.2e} m"
            ))),
        }
    }

    /// The derivatives of a vector potential on edges. Only their differences count, so that
    /// each of them has half of the flux density.
    fn curl_outside(
        &self,
        state: &State,
        slot: Slot,
        position: Point,
        (exterior, sheet): (&PreparedExterior, &Sheet),
    ) -> Result<Option<f64>, Error> {
        let (Part::Derivative(axis) | Part::DerivativeRate(axis)) = slot.part else {
            return Ok(None);
        };
        let values = match slot.part.is_rate() {
            true => &state.rates,
            false => &state.values,
        };
        if axis == slot.component {
            return Ok(Some(0.0));
        }
        let [known, currents] = exterior.sheet_values(self, values);
        let flux = exterior
            .surface
            .flux_density(sheet, [&known, &currents], position);
        let sign = if (axis + 1) % 3 == slot.component {
            0.5
        } else {
            -0.5
        };
        Ok(flux.map(|flux| sign * flux[3 - axis - slot.component]))
    }
}

impl Panel {
    /// The position of a function of the trace.
    pub fn node(&self, index: usize) -> Point {
        let corners = self.corners.len();
        let mut shares = [0.0; 3];
        if index < corners {
            shares[index] = 1.0;
        } else {
            shares[index - corners] = 0.5;
            shares[(index - corners + 1) % corners] = 0.5;
        }
        self.point(shares)
    }
}

#[cfg(test)]
mod tests {
    use crate::exterior::tests::{exterior, outside, round};
    use crate::exterior::{Exterior, OuterWaves, waves::tests::outer};
    use crate::{Element, Oscillation, Problem};
    use weakform_mesh::{Point, box_mesh, rectangle_mesh};
    use weakform_symbolic::Expr;

    /// Sets the nodes of the first field to a function.
    fn set(problem: &Problem, state: &mut crate::State, value: impl Fn(Point) -> f64) {
        let field = problem.fields()[0];
        for (node, target) in state.values.iter_mut().enumerate() {
            *target = value(problem.element(field).node_position(problem.mesh(), node));
        }
    }

    #[test]
    fn potentials_are_known_far_from_the_surface() {
        // In a plane: 3 + x / r². In space: z / r³, also around an axis.
        let plane = Problem::new(round(
            &rectangle_mesh([-1.0; 2], [1.0; 2], [8; 2]),
            [0.0; 3],
        ));
        let space = Problem::new(round(&box_mesh([2.0; 3], [6; 3]), [1.0; 3]));
        let ring = rectangle_mesh([0.0, -1.0], [1.0, 1.0], [6, 12]);
        let ring = Problem::axisymmetric(round(&ring, [0.0; 3]));
        let formula = |[x, y, z]: Point| 3.0 + x / (x * x + y * y + z * z);
        let dipole = |[x, y, z]: Point| z / (x * x + y * y + z * z).powf(1.5);
        let turned = |[r, z, _]: Point| dipole([r, 0.0, z]);
        let moved = |[x, y, z]: Point| dipole([x - 1.0, y - 1.0, z - 1.0]);
        type Formula<'a> = &'a dyn Fn(Point) -> f64;
        let cases: [(Problem, Formula, Point, f64); 3] = [
            (plane, &formula, [2.0, 1.0, 0.0], 1e-4),
            (space, &moved, [1.5, 2.0, 4.0], 1e-2),
            (ring, &turned, [0.0, 2.0, 0.0], 1e-4),
        ];
        for (mut problem, formula, place, tolerance) in cases {
            let field = problem.add_field("u", 1, Element::Quadratic);
            let mut facets = outside(&problem);
            if problem.coordinates() == crate::Coordinates::Axisymmetric {
                facets.retain(|&(cell, facet)| {
                    problem.mesh().facet_normal(cell, facet).0[0] > -0.999
                });
            }
            problem.add_exterior(exterior(field, facets)).unwrap();
            let mut state = problem.zero_state();
            set(&problem, &mut state, |x| {
                if x == [0.0; 3] { 0.0 } else { formula(x) }
            });
            let at =
                |expr: &Expr, place: Point| problem.evaluate_outside(&state, expr, place).unwrap();
            let step = 1e-5;
            let mut next = place;
            next[1] += step;
            let slope = (formula(next) - formula(place)) / step;
            for (expr, expected) in [
                (field.value(0), formula(place)),
                (field.derivative(0, 1), slope),
            ] {
                let found = at(&expr, place).unwrap();
                println!("{found} {expected}");
                assert!((found - expected).abs() < tolerance * expected.abs().max(0.1));
            }
            assert!(at(&field.value(0), [0.1, 0.1, 0.0]).is_none() || tolerance > 1e-3);
        }
    }

    #[test]
    fn waves_are_known_far_from_the_surface() {
        // From the middle of a ball: exp(-i k r) / r
        let mesh = rectangle_mesh([0.0, -1.0], [1.0, 1.0], [6, 12]);
        let mut problem = Problem::axisymmetric(round(&mesh, [0.0; 3]));
        let field = problem.add_field("u", 1, Element::Quadratic);
        let mut facets = outside(&problem);
        facets.retain(|&(cell, facet)| problem.mesh().facet_normal(cell, facet).0[0] > -0.999);
        let k = std::f64::consts::PI;
        // A plane wave of the same size arrives in addition.
        let incoming = (-k * Expr::imaginary_unit() * Expr::coordinate(1)).exp();
        let exterior = Exterior {
            waves: Some(OuterWaves {
                wavenumber: k,
                incoming: Some(incoming),
            }),
            ..outer(field, facets, k)
        };
        problem.add_exterior(exterior).unwrap();
        let wave = |[r, z, _]: Point| {
            let distance = r.hypot(z).max(0.1);
            let (first, second) = (k * distance, k * z);
            [
                first.cos() / distance + second.cos(),
                -first.sin() / distance - second.sin(),
            ]
        };
        let mut parts = [problem.zero_state(), problem.zero_state()];
        for (part, state) in parts.iter_mut().enumerate() {
            set(&problem, state, |x| wave(x)[part]);
        }
        let [real, imaginary] = parts.map(|state| state.values);
        let solution = Oscillation::new(7.0, real, imaginary);
        for place in [[3.0, 1.0, 0.0], [0.0, 50.0, 0.0]] {
            for phase in [0.0_f64, 0.8] {
                let state = solution.at_phase(phase);
                let found = problem.evaluate_outside(&state, &field.value(0), place);
                let [a, b] = wave(place);
                let expected = a * phase.cos() - b * phase.sin();
                let found = found.unwrap().unwrap();
                assert!((found - expected).abs() < 1e-3, "{found} {expected}");
            }
        }
    }
}
