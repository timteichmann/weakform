//! Waves of a single frequency in the space outside.
//!
//! The amplitudes are complex, see [`crate::Oscillation`]. At the resonance frequencies of the
//! space inside, the integrals alone do not determine the flux at the surface. An additional
//! unknown on the surface does. It vanishes in the solution, and the matrix is still symmetric.

use std::f64::consts::PI;

use weakform_kernels::map;
use weakform_linalg::complex_symmetric_elimination;
use weakform_mesh::Point;

use super::bessel::bessel;
use super::kernel::{Around, Kernel};
use super::pairs::{Ball, Rules, Sum};
use super::panel::{FLUXES, Panel, Place, TRACES, dot};
use super::{BATCH, Factors, Surface, extent};

/// A real and an imaginary part.
type Complex = [f64; 2];

pub(super) fn times([a, b]: Complex, [c, d]: Complex) -> Complex {
    [a * c - b * d, a * d + b * c]
}

/// The potential of a source at one place at another place, for waves.
#[derive(Clone, Copy, Debug)]
pub(super) struct Values {
    pub potential: Complex,
    /// The one between currents along the surface.
    mutual: Complex,
    /// The potential times the product of both normal vectors.
    facing: Complex,
    /// The derivative of the potential along the normal at the source.
    pub dipole: Complex,
}

pub(super) fn values(kernel: Kernel, wavenumber: f64, x: &Place, y: &Place) -> Values {
    let k = wavenumber;
    let way: Point = std::array::from_fn(|i| x.point[i] - y.point[i]);
    let distance = dot(way, way).sqrt();
    let plain = |potential: Complex, slope: Complex| {
        let facing = dot(x.normal, y.normal);
        let along = dot(way, y.normal);
        Values {
            potential,
            mutual: potential,
            facing: potential.map(|part| part * facing),
            dipole: slope.map(|part| part * along),
        }
    };
    match kernel {
        Kernel::Plane(_) => {
            let [j0, y0, j1, y1] = bessel(k * distance);
            let factor = -k / (4.0 * distance);
            plain([-y0 / 4.0, -j0 / 4.0], [factor * y1, factor * j1])
        }
        Kernel::Space => {
            let (sin, cos) = (k * distance).sin_cos();
            let size = 1.0 / (4.0 * PI * distance);
            let potential = [size * cos, -size * sin];
            let square = distance * distance;
            plain(potential, times(potential, [1.0 / square, k / distance]))
        }
        Kernel::Ring => ring(k, x, y),
        Kernel::Current => unreachable!("sound has no direction"),
    }
}

/// Integrals over the angle. The first terms of the potential as a series of the distance are
/// known, and the rest is smooth.
fn ring(k: f64, x: &Place, y: &Place) -> Values {
    let ([r, z, _], [s, w, _]) = (x.point, y.point);
    let around = Around::new(x.point, y.point);
    let [first, second, third] = around.potentials;
    let height = (z - w).powi(2);
    // The square of the distance is the mean minus the product times the cosine.
    let mean = r * r + s * s + height;
    let twice = 2.0 * r * s;
    let half = k * k / 2.0;
    let mut potential = [first - half * (mean * first - twice * second), -k / 2.0];
    let mut mutual = [second - half * (mean * second - twice * third), 0.0];
    let along =
        |zero: f64, one: f64| -(y.normal[0] * (s * zero - r * one) + y.normal[1] * (w - z) * zero);
    let mut dipole = [around.dipole(x, y, 0) + half * along(first, second), 0.0];
    let count = 16 + (2.0 * k * r.min(s)).ceil() as usize;
    let weight = 2.0 * PI / count as f64 / (4.0 * PI);
    for i in 0..count {
        let cosine = (PI * (i as f64 + 0.5) / count as f64).cos();
        let square = mean - twice * cosine;
        let distance = square.sqrt();
        let phase = k * distance;
        let (sin, cos) = phase.sin_cos();
        let rest = [
            weight * (cos - 1.0 + phase * phase / 2.0) / distance,
            -weight * (sin - phase) / distance,
        ];
        // Minus the derivative by the distance, divided by it
        let slope = [
            weight * ((phase * sin + cos - 1.0) / square - half) / distance,
            weight * (phase * cos - sin) / (square * distance),
        ];
        let along = along(1.0, cosine);
        for part in 0..2 {
            potential[part] += rest[part];
            mutual[part] += rest[part] * cosine;
            dipole[part] += slope[part] * along;
        }
    }
    let [across, upwards] = [0, 1].map(|axis| x.normal[axis] * y.normal[axis]);
    Values {
        potential,
        mutual,
        facing: [0, 1].map(|part| across * mutual[part] + upwards * potential[part]),
        dipole,
    }
}

/// The part of the operators for two panels, see [`super::pairs::Block`].
struct Block {
    kernel: Kernel,
    wavenumber: f64,
    counts: (usize, usize),
    single: [[Complex; FLUXES]; FLUXES],
    double: [[Complex; TRACES]; FLUXES],
    steep: [[Complex; TRACES]; TRACES],
}

impl Sum for Block {
    fn add(&mut self, x: &Place, y: &Place) {
        let values = values(self.kernel, self.wavenumber, x, y);
        let weight = x.weight * y.weight * self.kernel.weight(x, y);
        let (traces, fluxes) = self.counts;
        for part in 0..2 {
            let single = weight * values.potential[part];
            let double = weight * values.dipole[part];
            for i in 0..fluxes {
                for (sum, value) in self.single[i].iter_mut().zip(&y.fluxes) {
                    sum[part] += single * x.fluxes[i] * value;
                }
                for (sum, value) in self.double[i].iter_mut().zip(&y.traces) {
                    sum[part] += double * x.fluxes[i] * value;
                }
            }
            let mutual = weight * values.mutual[part];
            let facing = -weight * self.wavenumber.powi(2) * values.facing[part];
            for i in 0..traces {
                let curl = x.curls[i].map(|value| mutual * value);
                let trace = facing * x.traces[i];
                for (j, sum) in self.steep[i].iter_mut().enumerate().take(traces) {
                    sum[part] += dot(curl, y.curls[j]) + trace * y.traces[j];
                }
            }
        }
    }
}

/// Dense operators with complex values, by rows. The numbers of columns are given.
struct Operators {
    single: Vec<Complex>,
    double: Vec<Complex>,
    steep: Vec<Complex>,
}

impl Surface {
    fn operators(&self, wavenumber: f64) -> Operators {
        let fluxes = self.panels[0].flux_count();
        let traces = self.panels[0].unknowns.len();
        let flux_count = self.panels.len() * fluxes;
        let count = self.unknown_count;
        let mut result = Operators {
            single: vec![[0.0; 2]; flux_count * flux_count],
            double: vec![[0.0; 2]; flux_count * count],
            steep: vec![[0.0; 2]; count * count],
        };
        let rules = Rules::new(self.panels[0].is_line());
        let sources: Vec<&Panel> = self.panels.iter().chain(&self.images).collect();
        let places = map(sources.len(), |i| rules.places(sources[i]));
        let balls: Vec<Ball> = sources.iter().map(|panel| Ball::new(panel)).collect();
        for start in (0..self.panels.len()).step_by(BATCH) {
            let rows = map(BATCH.min(self.panels.len() - start), |i| {
                let row = start + i;
                let mut single = vec![[0.0; 2]; fluxes * flux_count];
                let mut double = vec![[0.0; 2]; fluxes * count];
                let mut steep = vec![[0.0; 2]; traces * count];
                for (column, source) in sources.iter().enumerate() {
                    let mut block = Block {
                        kernel: self.kernel,
                        wavenumber,
                        counts: (traces, fluxes),
                        single: [[[0.0; 2]; FLUXES]; FLUXES],
                        double: [[[0.0; 2]; TRACES]; FLUXES],
                        steep: [[[0.0; 2]; TRACES]; TRACES],
                    };
                    rules.integrate(
                        [(&self.panels[row], &places[row]), (source, &places[column])],
                        [&balls[row], &balls[column]],
                        &mut block,
                    );
                    let place = column % self.panels.len() * fluxes;
                    let add = |target: &mut Complex, value: Complex| {
                        target[0] += value[0];
                        target[1] += value[1];
                    };
                    for k in 0..fluxes {
                        for j in 0..fluxes {
                            add(&mut single[k * flux_count + place + j], block.single[k][j]);
                        }
                        for (&unknown, &value) in source.unknowns.iter().zip(&block.double[k]) {
                            add(&mut double[k * count + unknown], value);
                        }
                    }
                    for (line, values) in steep.chunks_exact_mut(count).zip(&block.steep) {
                        for (&unknown, &value) in source.unknowns.iter().zip(values) {
                            add(&mut line[unknown], value);
                        }
                    }
                }
                (single, double, steep)
            });
            for (i, (single, double, steep)) in rows.into_iter().enumerate() {
                let row = start + i;
                result.single[row * fluxes * flux_count..][..single.len()].copy_from_slice(&single);
                result.double[row * fluxes * count..][..double.len()].copy_from_slice(&double);
                let lines = steep.chunks_exact(count).zip(&self.panels[row].unknowns);
                for (line, unknown) in lines {
                    let target = &mut result.steep[unknown * count..][..count];
                    for (sum, value) in target.iter_mut().zip(line) {
                        sum[0] += value[0];
                        sum[1] += value[1];
                    }
                }
            }
        }
        for (matrix, size) in [(&mut result.single, flux_count), (&mut result.steep, count)] {
            for row in 0..size {
                for column in row + 1..size {
                    let (above, below) = (row * size + column, column * size + row);
                    let mean = [0, 1].map(|part| (matrix[above][part] + matrix[below][part]) / 2.0);
                    (matrix[above], matrix[below]) = (mean, mean);
                }
            }
        }
        result
    }

    /// The products of the functions of the flux with those of the trace, and those of the
    /// trace with each other together with those of their gradients.
    fn masses(&self, stiffness: f64) -> [Vec<f64>; 2] {
        let fluxes = self.panels[0].flux_count();
        let count = self.unknown_count;
        let mut mixed = vec![0.0; self.panels.len() * fluxes * count];
        let mut own = vec![0.0; count * count];
        let rules = Rules::new(self.panels[0].is_line());
        for (row, panel) in self.panels.iter().enumerate() {
            for place in rules.own(panel) {
                let weight = place.weight * self.kernel.own_weight(&place);
                for (i, &unknown) in panel.unknowns.iter().enumerate() {
                    for k in 0..fluxes {
                        mixed[(row * fluxes + k) * count + unknown] +=
                            weight * place.fluxes[k] * place.traces[i];
                    }
                    for (j, other) in panel.unknowns.iter().enumerate() {
                        let steep = dot(place.curls[i], place.curls[j]);
                        let value = steep + stiffness * place.traces[i] * place.traces[j];
                        own[unknown * count + other] += weight * value;
                    }
                }
            }
        }
        [mixed, own]
    }

    /// What leaves for each unknown of the trace, like [`Surface::operator`], for waves with a
    /// number of radians per length.
    pub(super) fn wave_operator(&self, wavenumber: f64, has_slopes: bool) -> Option<Factors> {
        let count = self.unknown_count;
        let flux_count = self.panels.len() * self.panels[0].flux_count();
        // Any size of the additional unknown is right. This one suits the others.
        let own = wavenumber.max(1.0 / extent(&self.panels));
        let Operators {
            single,
            double,
            steep,
        } = self.operators(wavenumber);
        let [mixed, mass] = self.masses(own * own);
        // The additional unknown, the flux and the trace
        let (first, eliminated) = (count, count + flux_count);
        let size = eliminated + count;
        let mut matrix = [(); 2].map(|()| vec![0.0; size * size]);
        let mut set = |row: usize, column: usize, value: Complex| {
            for (part, value) in matrix.iter_mut().zip(value) {
                part[row * size + column] = value;
            }
        };
        for row in 0..count {
            for column in 0..count {
                let index = row * count + column;
                let [a, b] = steep[index];
                let square = own * own;
                set(row, column, [square * a, square * b + own * mass[index]]);
                set(row, eliminated + column, [own * b, -own * a]);
                set(eliminated + row, eliminated + column, [-a, -b]);
            }
        }
        for row in 0..flux_count {
            for column in 0..flux_count {
                let value = single[row * flux_count + column];
                set(first + row, first + column, value);
            }
            for column in 0..count {
                let index = row * count + column;
                let half = mixed[index] / 2.0;
                let [a, b] = double[index];
                set(first + row, eliminated + column, [half - a, -b]);
                set(column, first + row, [own * b, -own * (half + a)]);
            }
        }
        // Where images have the opposite sign, the trace vanishes in the plane between them.
        for unknown in self.vanishing() {
            for part in &mut matrix {
                for other in 0..size {
                    part[unknown * size + other] = 0.0;
                    part[other * size + unknown] = 0.0;
                }
            }
            matrix[0][unknown * size + unknown] = 1.0;
        }
        let diagonal = (0..size).map(|i| {
            let [a, b] = [0, 1].map(|part| matrix[part][i * size + i]);
            match a.hypot(b) {
                0.0 => 1.0,
                value => 1.0 / value.sqrt(),
            }
        });
        let scale: Vec<f64> = diagonal.collect();
        for part in &mut matrix {
            for (line, own) in part.chunks_exact_mut(size).zip(&scale) {
                for (value, factor) in line.iter_mut().zip(&scale) {
                    *value *= own * factor;
                }
            }
        }
        let result = complex_symmetric_elimination(matrix, size, eliminated, has_slopes)?;
        let leaving = result.remainder.map(|mut part| {
            for row in 0..count {
                for column in row..count {
                    let factor = scale[eliminated + row] * scale[eliminated + column];
                    let value = -part[row * count + column] / factor;
                    part[row * count + column] = value;
                    part[column * count + row] = value;
                }
            }
            part
        });
        let slopes = match result.solution {
            None => Default::default(),
            Some(parts) => parts.map(|part| {
                let rows = part.chunks_exact(count).zip(&scale).skip(first);
                let lines = rows.map(|(line, own)| {
                    let pairs = line.iter().zip(&scale[eliminated..]);
                    pairs.map(move |(value, other)| -value * own / other)
                });
                lines.flatten().collect()
            }),
        };
        Some(Factors {
            leaving,
            slopes,
            constant: Vec::new(),
        })
    }

    /// Unknowns in the planes of mirrors with the opposite sign.
    fn vanishing(&self) -> Vec<usize> {
        let mut vanishes = vec![false; self.unknown_count];
        let size = extent(&self.panels);
        // An image of a point at the same place
        for (index, image) in self.images.iter().enumerate() {
            let panel = &self.panels[index % self.panels.len()];
            for (i, &unknown) in panel.unknowns.iter().enumerate() {
                let (a, b) = (panel.node(i), image.node(i));
                let way = std::array::from_fn(|axis| a[axis] - b[axis]);
                if dot(way, way).sqrt() < 1e-9 * size && image.sign < 0.0 {
                    vanishes[unknown] = true;
                }
            }
        }
        (0..self.unknown_count)
            .filter(|&unknown| vanishes[unknown])
            .collect()
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::exterior::tests::{exterior, outside, round};
    use crate::exterior::{Exterior, Mirror, OuterWaves};
    use crate::{Element, Field, Problem};
    use weakform_mesh::{box_mesh, rectangle_mesh};

    #[test]
    fn rings_consist_of_points() {
        let place = |point: Point, normal: Point| Place {
            point,
            normal,
            weight: 1.0,
            traces: [0.0; TRACES],
            curls: [[0.0; 3]; TRACES],
            fluxes: [0.0; FLUXES],
            shares: [0.0; 3],
        };
        for (r, s, height, k) in [
            (1.0, 1.1, 0.2, 5.0),
            (0.01, 2.0, 1.0, 3.0),
            (3.0, 0.5, -4.0, 10.0),
            (1.0, 1.001, 0.001, 2.0),
        ] {
            let found = values(
                Kernel::Ring,
                k,
                &place([r, 0.0, 0.0], [0.8, -0.6, 0.0]),
                &place([s, height, 0.0], [0.6, 0.8, 0.0]),
            );
            const COUNT: usize = 40_000;
            let step = 2.0 * PI / COUNT as f64;
            let mut expected = [[0.0; 2]; 4];
            for i in 0..COUNT {
                let (sin, cos) = ((i as f64 + 0.5) * step).sin_cos();
                let part = values(
                    Kernel::Space,
                    k,
                    &place([r, 0.0, 0.0], [0.8, 0.0, -0.6]),
                    &place([s * cos, s * sin, height], [0.6 * cos, 0.6 * sin, 0.8]),
                );
                for j in 0..2 {
                    expected[0][j] += step * part.potential[j];
                    expected[1][j] += step * part.potential[j] * cos;
                    expected[2][j] += step * part.facing[j];
                    expected[3][j] += step * part.dipole[j];
                }
            }
            let found = [found.potential, found.mutual, found.facing, found.dipole];
            for (found, expected) in found.iter().zip(expected) {
                let size = expected[0].hypot(expected[1]);
                let error = (found[0] - expected[0]).hypot(found[1] - expected[1]);
                assert!(error < 1e-5 * size, "{r} {s} {k}: {found:?} {expected:?}");
            }
        }
    }

    /// Twice the integral of a potential at the surface times what leaves with it.
    fn product(problem: &Problem, field: Field, value: impl Fn(Point) -> f64) -> Complex {
        let exterior = &problem.exteriors[0];
        let element = problem.element(field);
        let nodes = exterior.nodes.iter();
        let values = nodes.map(|&node| value(element.node_position(problem.mesh(), node)));
        let values: Vec<f64> = values.collect();
        let factors = exterior.factors().unwrap();
        [0, 1].map(|part| {
            let rows = factors.leaving[part].chunks_exact(values.len());
            let rows = rows.zip(&values);
            rows.map(|(row, value)| value * weakform_linalg::dot(row, &values))
                .sum()
        })
    }

    fn check(found: Complex, expected: Complex, tolerance: f64, name: &str) {
        let size = expected[0].hypot(expected[1]);
        let error = (found[0] - expected[0]).hypot(found[1] - expected[1]) / size;
        println!("{name}: {found:?} {expected:?}, error {error:.1e}");
        assert!(error < tolerance, "{name}");
    }

    pub(in crate::exterior) fn outer(
        field: Field,
        facets: Vec<(usize, usize)>,
        wavenumber: f64,
    ) -> Exterior {
        Exterior {
            waves: Some(OuterWaves {
                wavenumber,
                incoming: None,
            }),
            ..exterior(field, facets)
        }
    }

    fn quotient(a: Complex, [c, d]: Complex) -> Complex {
        let square = c * c + d * d;
        times(a, [c / square, -d / square])
    }

    /// What leaves a ball with a radius of one: for the same value everywhere, and for that
    /// along an axis.
    fn from_ball(k: f64) -> [Complex; 2] {
        let slope = quotient([1.0, 0.0], [k, -1.0]);
        let first = [2.0 - k * slope[0], k - k * slope[1]];
        [[4.0 * PI, 4.0 * PI * k], first.map(|x| x * 4.0 * PI / 3.0)]
    }

    /// Also at the frequencies at which the space inside has a resonance.
    #[test]
    fn waves_leave_a_circle() {
        let mesh = rectangle_mesh([-1.0; 2], [1.0; 2], [8; 2]);
        let mut problem = Problem::new(round(&mesh, [0.0; 3]));
        let field = problem.add_field("u", 1, Element::Quadratic);
        for k in [0.01, 1.0, 2.404_825_557_695_773, 3.831_705_970_207_512, 6.0] {
            problem.exteriors.clear();
            let facets = outside(&problem);
            problem.add_exterior(outer(field, facets, k)).unwrap();
            let [j0, y0, j1, y1] = bessel(k);
            let ratio = quotient([j1, -y1], [j0, -y0]);
            let expected = ratio.map(|x| 2.0 * PI * k * x);
            check(
                product(&problem, field, |_| 1.0),
                expected,
                1e-3,
                &format!("{k}"),
            );
            // -k H1' / H1 = k (H1 / k - H0) / H1
            let ratio = quotient([j0, -y0], [j1, -y1]);
            let expected = [PI * (1.0 - k * ratio[0]), -PI * k * ratio[1]];
            check(
                product(&problem, field, |[x, ..]| x),
                expected,
                1e-3,
                &format!("{k}"),
            );
        }
    }

    #[test]
    fn waves_leave_a_ball() {
        let mesh = box_mesh([2.0; 3], [6; 3]);
        let mut problem = Problem::new(round(&mesh, [1.0; 3]));
        let field = problem.add_field("u", 1, Element::Quadratic);
        for k in [1.0, PI] {
            problem.exteriors.clear();
            let facets = outside(&problem);
            problem.add_exterior(outer(field, facets, k)).unwrap();
            let [constant, along] = from_ball(k);
            check(
                product(&problem, field, |_| 1.0),
                constant,
                1e-2,
                &format!("{k}"),
            );
            check(
                product(&problem, field, |[.., z]| z - 1.0),
                along,
                1e-2,
                &format!("{k}"),
            );
        }
    }

    #[test]
    fn waves_leave_a_ball_around_an_axis() {
        // The whole ball, and its upper half with a mirror.
        for (low, count, is_opposite) in [(-1.0, 12, false), (0.0, 6, false), (0.0, 6, true)] {
            let mesh = rectangle_mesh([0.0, low], [1.0, 1.0], [6, count]);
            let mut problem = Problem::axisymmetric(round(&mesh, [0.0; 3]));
            let field = problem.add_field("u", 1, Element::Quadratic);
            let mut facets = outside(&problem);
            facets.retain(|&(cell, facet)| {
                let (normal, _) = problem.mesh().facet_normal(cell, facet);
                normal[0] > -0.999 && (low < 0.0 || normal[1] > -0.999)
            });
            for k in [0.1, PI, 8.0] {
                problem.exteriors.clear();
                let mut exterior = outer(field, facets.clone(), k);
                let mut share = 1.0;
                if low == 0.0 {
                    share = 0.5;
                    exterior.mirrors.push(Mirror {
                        axis: 1,
                        position: 0.0,
                        is_opposite,
                    });
                }
                problem.add_exterior(exterior).unwrap();
                let expected = from_ball(k).map(|value| value.map(|x| share * x));
                let name = format!("{low} {is_opposite} {k}");
                if !is_opposite {
                    check(product(&problem, field, |_| 1.0), expected[0], 1e-3, &name);
                }
                if is_opposite || low < 0.0 {
                    check(
                        product(&problem, field, |[_, z, _]| z),
                        expected[1],
                        1e-3,
                        &name,
                    );
                }
            }
        }
    }
}
