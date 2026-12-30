//! Coordinates besides those in space, along which a field can also vary: the radius inside of
//! a grain, the size of droplets or the direction of light.
//!
//! A field has one component for each function along such a coordinate.

use std::f64::consts::{FRAC_PI_2, TAU};

use weakform_fem::gauss_points;

/// How much of a body lies at a distance from its middle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Line,
    Cylinder,
    Sphere,
}

impl Shape {
    /// The area at a distance from the middle, per length for a cylinder.
    pub fn area(self, position: f64) -> f64 {
        match self {
            Shape::Line => 1.0,
            Shape::Cylinder => TAU * position,
            Shape::Sphere => 2.0 * TAU * position * position,
        }
    }
}

/// Points for integrals with their weights.
pub type Weighted<P> = Vec<(P, f64)>;

/// Points for integrals over cells between ascending `ends`, exact for products of two
/// polynomials of a degree.
pub fn range_points(ends: &[f64], shape: Shape, degree: usize) -> Weighted<f64> {
    let cells = ends.windows(2);
    let points = cells.flat_map(|cell| {
        let size = cell[1] - cell[0];
        let points = gauss_points(degree + 2).into_iter();
        points.map(move |(place, weight)| {
            let position = cell[0] + size * place;
            (position, size * weight * shape.area(position))
        })
    });
    points.collect()
}

/// Polynomials in each of some cells of a line.
#[derive(Clone, Debug)]
pub struct Polynomials {
    ends: Vec<f64>,
    /// The places between 0 and 1 in a cell where one function is one and all others are zero.
    places: Vec<f64>,
    /// Whether values at the ends of cells belong to both.
    is_continuous: bool,
}

impl Polynomials {
    /// # Panics
    /// If the degree is not between 1 and 12 or there are no cells.
    pub fn new(ends: &[f64], degree: usize, is_continuous: bool) -> Self {
        assert!((1..=12).contains(&degree) && ends.len() > 1);
        Polynomials {
            ends: ends.to_vec(),
            places: lobatto_places(degree),
            is_continuous,
        }
    }

    fn degree(&self) -> usize {
        self.places.len() - 1
    }

    fn cells(&self) -> usize {
        self.ends.len() - 1
    }

    /// Whether values at the ends of cells belong to both.
    pub fn is_continuous(&self) -> bool {
        self.is_continuous
    }

    pub fn count(&self) -> usize {
        match self.is_continuous {
            true => self.cells() * self.degree() + 1,
            false => self.cells() * self.places.len(),
        }
    }

    fn number(&self, cell: usize, place: usize) -> usize {
        match self.is_continuous {
            true => cell * self.degree() + place,
            false => cell * self.places.len() + place,
        }
    }

    /// The position at which each function is one.
    pub fn nodes(&self) -> Vec<f64> {
        let mut nodes = vec![0.0; self.count()];
        for cell in 0..self.cells() {
            let [low, high] = [self.ends[cell], self.ends[cell + 1]];
            for (place, share) in self.places.iter().enumerate() {
                nodes[self.number(cell, place)] = low + (high - low) * share;
            }
        }
        nodes
    }

    /// Values and slopes of all functions at a position, which is taken from a given cell.
    pub fn at_in(&self, cell: usize, position: f64) -> [Vec<f64>; 2] {
        let [low, high] = [self.ends[cell], self.ends[cell + 1]];
        let share = (position - low) / (high - low);
        let mut result = [vec![0.0; self.count()], vec![0.0; self.count()]];
        let places = &self.places;
        for (i, own) in places.iter().enumerate() {
            let others = || places.iter().enumerate().filter(move |(k, _)| *k != i);
            let value: f64 = others().map(|(_, p)| (share - p) / (own - p)).product();
            let slope: f64 = others()
                .map(|(k, p)| {
                    let rest = others().filter(|(l, _)| *l != k);
                    let rest: f64 = rest.map(|(_, q)| (share - q) / (own - q)).product();
                    rest / (own - p)
                })
                .sum();
            let number = self.number(cell, i);
            result[0][number] = value;
            result[1][number] = slope / (high - low);
        }
        result
    }

    pub fn at(&self, position: f64) -> [Vec<f64>; 2] {
        let mut cells = 0..self.cells();
        let cell = cells.find(|&cell| position <= self.ends[cell + 1]);
        self.at_in(cell.unwrap_or(self.cells() - 1), position)
    }
}

/// Both ends of 0..1 and the places between them where the polynomial of Legendre of a degree is
/// largest or smallest.
fn lobatto_places(degree: usize) -> Vec<f64> {
    // The slope of the polynomial, up to a positive factor.
    let slope = |x: f64| {
        let (mut last, mut current) = (1.0, x);
        for n in 2..=degree {
            let n = n as f64;
            let next = ((2.0 * n - 1.0) * x * current - (n - 1.0) * last) / n;
            (last, current) = (current, next);
        }
        last - x * current
    };
    // All zeros are far enough apart to be separated by a fine grid.
    const STEPS: usize = 1001;
    let mut places = vec![0.0];
    for step in 0..STEPS {
        let [mut low, mut high] =
            [step, step + 1].map(|i| (2.0 * i as f64 / STEPS as f64 - 1.0).clamp(-1.0, 1.0));
        if step == 0 {
            low += 1e-9;
        } else if step == STEPS - 1 {
            high -= 1e-9;
        }
        if (slope(low) < 0.0) == (slope(high) < 0.0) {
            continue;
        }
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            match (slope(middle) < 0.0) == (slope(low) < 0.0) {
                true => low = middle,
                false => high = middle,
            }
        }
        places.push(0.25 * (low + high) + 0.5);
    }
    places.push(1.0);
    assert_eq!(places.len(), degree + 1);
    places
}

/// The part of unpolarized light that returns from the surface of a medium with a refractive
/// index to empty space, for the cosine of the angle inside.
pub fn reflectance(index: f64, cosine: f64) -> f64 {
    let sine = index * (1.0 - cosine * cosine).max(0.0).sqrt();
    if sine >= 1.0 {
        return 1.0;
    }
    let outside = (1.0 - sine * sine).sqrt();
    let across = (index * cosine - outside) / (index * cosine + outside);
    let along = (cosine - index * outside) / (cosine + index * outside);
    (across * across + along * along) / 2.0
}

/// Directions in space with the solid angles that they stand for.
///
/// In models with one or two dimensions, those that only differ in what the model leaves out
/// are taken together. `count` is the number around the last axis that the model does not leave
/// out, or along the axis in one dimension.
pub fn directions(dimension: usize, count: usize) -> Weighted<[f64; 3]> {
    if dimension == 1 {
        // Half of them on each side, because light often changes suddenly between them.
        let half = gauss_points(count.div_ceil(2));
        let forth = half
            .iter()
            .map(|&(x, weight)| ([x, 0.0, 0.0], TAU * weight));
        let back = half
            .iter()
            .map(|&(x, weight)| ([-x, 0.0, 0.0], TAU * weight));
        return forth.chain(back).collect();
    }
    // The part of the direction along the third axis. As between quadrants, light may change
    // suddenly between both sides, which walls often separate.
    let above = gauss_points(count.div_ceil(4));
    let along: Vec<(f64, f64)> = match dimension {
        2 => {
            // Points for the angle instead, on which what passes a wall depends smoothly. The
            // sum of all solid angles stays exact.
            let angles = above.iter().map(|&(x, weight)| (FRAC_PI_2 * x, weight));
            let parts = angles.map(|(angle, weight)| (angle.cos(), weight * angle.sin()));
            let parts: Vec<(f64, f64)> = parts.collect();
            let sum: f64 = parts.iter().map(|(_, weight)| weight).sum();
            parts
                .iter()
                .map(|(z, weight)| (*z, 2.0 * weight / sum))
                .collect()
        }
        _ => {
            let below = above.iter().map(|&(z, weight)| (-z, weight));
            below.chain(above.iter().copied()).collect()
        }
    };
    let quadrant = gauss_points(count.div_ceil(4));
    let mut result = Vec::new();
    for (z, weight) in along {
        let across = (1.0 - z * z).sqrt();
        for turn in 0..4 {
            for &(place, share) in &quadrant {
                let angle = FRAC_PI_2 * (f64::from(turn) + place);
                let direction = [across * angle.cos(), across * angle.sin(), z];
                result.push((direction, FRAC_PI_2 * weight * share));
            }
        }
    }
    result
}

/// Directions in a model with axial symmetry, with the parts away from the axis, along it and
/// around it.
///
/// Along a straight way, the direction turns outwards as seen from the axis, so that a part of
/// what each direction stands for passes on to the next one.
pub struct Around {
    pub directions: Weighted<[f64; 3]>,
    /// For each direction: others and factors, whose sum divided by the distance from the axis is
    /// what it loses by turning. It is exactly zero for all together, and balances what comes
    /// from the shape of the cells if radiation is the same in all directions.
    pub turning: Vec<Vec<(usize, f64)>>,
    /// Groups of directions that depend on each other, in one list for each angle to the axis
    /// and its opposite.
    pub groups: Vec<Vec<Vec<usize>>>,
}

/// The [`Around`] for a number of directions as in [`directions`].
///
/// The angle around the axis is divided into two halves, outwards and inwards, with polynomials
/// that jump between them. What passes on follows from the directions themselves, as with the usual
/// coefficients for differences.
pub fn directions_around(count: usize) -> Around {
    let nodes = gauss_points(count.div_ceil(4));
    let size = nodes.len();
    // Values of the polynomials that are one at one node and zero at the others.
    let basis = |i: usize, x: f64| -> f64 {
        let others = nodes.iter().enumerate().filter(|(k, _)| *k != i);
        let factors = others.map(|(_, (place, _))| (x - place) / (nodes[i].0 - place));
        factors.product()
    };
    let slope = |i: usize, x: f64| -> f64 {
        let others = || nodes.iter().enumerate().filter(|(k, _)| *k != i);
        let terms = others().map(|(k, (place, _))| {
            let rest = others().filter(|(l, _)| *l != k);
            let rest = rest.map(|(_, (other, _))| (x - other) / (nodes[i].0 - other));
            rest.product::<f64>() / (nodes[i].0 - place)
        });
        terms.sum()
    };
    let angles = nodes.iter().flat_map(|&(x, weight)| {
        let angle = FRAC_PI_2 * x;
        let weight = weight * angle.sin();
        [
            (angle.cos(), angle.sin(), weight),
            (-angle.cos(), angle.sin(), weight),
        ]
    });
    let angles: Vec<(f64, f64, f64)> = angles.collect();
    let all: f64 = angles.iter().map(|(.., weight)| weight).sum();
    let mut result = Around {
        directions: Vec::new(),
        turning: Vec::new(),
        groups: Vec::new(),
    };
    for (along, across, share) in angles {
        let first = result.directions.len();
        // The part away from the axis at an angle, and how much turns there: an integral of the
        // polynomial through the values at the nodes, which starts from zero.
        let outwards =
            |half: usize, node: usize| across * (FRAC_PI_2 * (half as f64 + nodes[node].0)).cos();
        let turned = |half: usize, x: f64| -> f64 {
            let part = |half: usize, x: f64| -> f64 {
                let inner = nodes.iter().map(|&(place, weight)| {
                    let values = (0..size).map(|i| outwards(half, i) * basis(i, x * place));
                    x * weight * values.sum::<f64>()
                });
                FRAC_PI_2 * inner.sum::<f64>()
            };
            match half {
                0 => part(0, x),
                _ => part(0, 1.0) + part(1, x),
            }
        };
        for half in 0..2 {
            for (node, (place, weight)) in nodes.iter().enumerate() {
                let angle = FRAC_PI_2 * (half as f64 + place);
                let around = across * angle.sin();
                // Both sides of the plane through the axis are the same.
                let weight = TAU * share / all * weight;
                result
                    .directions
                    .push(([outwards(half, node), along, around], weight));
                let mut losses: Vec<(usize, f64)> = Vec::new();
                for (other, (place, weight)) in nodes.iter().enumerate() {
                    // From the inside of this half, and what leaves at its lower end.
                    let inside = weight * turned(half, *place) * slope(node, *place);
                    let below = turned(half, 0.0) * basis(other, 0.0) * basis(node, 0.0);
                    losses.push((first + half * size + other, inside + below));
                }
                if half == 0 {
                    // What comes from the other half.
                    let arriving = turned(0, 1.0) * basis(node, 1.0);
                    let others = (0..size).map(|i| (first + size + i, -arriving * basis(i, 0.0)));
                    losses.extend(others);
                }
                let factor = 1.0 / (FRAC_PI_2 * nodes[node].1);
                losses.iter_mut().for_each(|(_, loss)| *loss *= factor);
                result.turning.push(losses);
            }
        }
        let group = |half: usize| (first + half * size..first + (half + 1) * size).collect();
        // Planes of symmetry across the axis turn each angle into its opposite, the next one.
        if along > 0.0 {
            result.groups.push(Vec::new());
        }
        let line = result.groups.last_mut().expect("begins with a new one");
        line.extend([group(0), group(1)]);
    }
    result
}

/// The [`directions`] in a medium with a refractive index. In one dimension, none of them stands
/// for light on both sides of the angle of total reflection.
pub fn directions_inside(dimension: usize, count: usize, index: f64) -> Weighted<[f64; 3]> {
    if dimension > 1 || index <= 1.0 {
        return directions(dimension, count);
    }
    let critical = (1.0 - 1.0 / (index * index)).sqrt();
    let mut result = Vec::new();
    for side in [1.0, -1.0] {
        for (start, end) in [(0.0, critical), (critical, 1.0)] {
            result.extend(
                gauss_points(count.div_ceil(4))
                    .into_iter()
                    .map(|(x, weight)| {
                        let cosine = start + (end - start) * x;
                        ([side * cosine, 0.0, 0.0], TAU * weight * (end - start))
                    }),
            );
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;

    #[test]
    fn turning_conserves_light() {
        for count in [4, 12, 24] {
            let Around {
                directions,
                turning,
                ..
            } = directions_around(count);
            let sum: f64 = directions.iter().map(|(_, weight)| weight).sum();
            assert!((sum - 4.0 * PI).abs() < 1e-12);
            // Uniform light stays the same.
            for ((direction, _), losses) in directions.iter().zip(&turning) {
                let sum: f64 = losses.iter().map(|(_, factor)| factor).sum();
                assert!((sum + direction[0]).abs() < 1e-12);
            }
            // Any other light is only passed on.
            let light = |i: usize| (i as f64 * 1.7).sin() + 2.0;
            let losses = directions
                .iter()
                .zip(&turning)
                .map(|((_, weight), losses)| {
                    let sum: f64 = losses.iter().map(|&(i, factor)| factor * light(i)).sum();
                    weight * sum
                });
            assert!(losses.sum::<f64>().abs() < 1e-12);
        }
    }

    #[test]
    fn surfaces_reflect_light() {
        // Perpendicular, at the angle of Brewster for one of the polarizations, and beyond the
        // critical angle.
        assert!((reflectance(1.5, 1.0) - 0.04).abs() < 1e-12);
        let cosine = 1.5 / (1.0_f64 + 1.5 * 1.5).sqrt();
        let across = (1.25_f64 / 3.25).powi(2);
        assert!((reflectance(1.5, cosine) - across / 2.0).abs() < 1e-12);
        assert_eq!(reflectance(1.5, 0.7), 1.0);
        assert!(reflectance(1.0, 0.3) < 1e-12);
        // The part of diffuse light that returns, integrated with a million points.
        let all = directions_inside(1, 64, 1.5);
        let part = |part: &dyn Fn(f64) -> f64| -> f64 {
            all.iter()
                .map(|(s, weight)| weight * s[0].abs() * part(s[0].abs()))
                .sum()
        };
        let returning = part(&|cosine| reflectance(1.5, cosine)) / part(&|_| 1.0);
        assert!((returning - 0.59635).abs() < 1e-3);
    }

    #[test]
    fn functions_represent_polynomials() {
        for (degree, is_continuous) in [(1, true), (3, false), (6, true), (12, true)] {
            let functions = Polynomials::new(&[1.0, 1.5, 3.0], degree, is_continuous);
            let power = degree as i32;
            let values: Vec<f64> = functions.nodes().iter().map(|x| x.powi(power)).collect();
            for position in [1.0, 1.2, 1.5, 2.7, 3.0] {
                let rows = functions.at(position);
                let [value, slope] =
                    rows.map(|row| row.iter().zip(&values).map(|(a, b)| a * b).sum::<f64>());
                let exact = position.powi(power);
                assert!((value / exact - 1.0).abs() < 1e-9, "{degree}: {value}");
                let exact = f64::from(power) * position.powi(power - 1);
                assert!((slope / exact - 1.0).abs() < 1e-8, "{degree}: {slope}");
            }
        }
        let volume: f64 = range_points(&[0.0, 1.0, 2.0], Shape::Sphere, 1)
            .iter()
            .map(|(_, weight)| weight)
            .sum();
        assert!((volume - 4.0 / 3.0 * PI * 8.0).abs() < 1e-12);
    }

    #[test]
    fn directions_fill_the_sphere() {
        for dimension in 1..=3 {
            let all = directions(dimension, 16);
            let integral = |f: &dyn Fn([f64; 3]) -> f64| -> f64 {
                all.iter().map(|&(s, weight)| weight * f(s)).sum()
            };
            assert!((integral(&|_| 1.0) - 4.0 * PI).abs() < 1e-12);
            for axis in 0..dimension {
                assert!(integral(&|s| s[axis]).abs() < 1e-12);
                let square = integral(&|s| s[axis] * s[axis]);
                assert!((square - 4.0 / 3.0 * PI).abs() < 1e-3);
                // What passes a wall, if light is the same in all directions.
                let passing = integral(&|s| s[axis].max(0.0));
                assert!((passing / PI - 1.0).abs() < 1e-2);
            }
        }
    }
}
