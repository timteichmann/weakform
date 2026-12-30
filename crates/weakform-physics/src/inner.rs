//! Coordinates besides those in space, along which a field can also vary: the radius inside of
//! a grain, the size of droplets or the direction of light.
//!
//! A field has one component for each function along such a coordinate.

use std::f64::consts::{PI, TAU};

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
    // The part of the direction along the third axis.
    let along: Vec<(f64, f64)> = match dimension {
        2 => {
            let points = gauss_points(count.div_ceil(4)).into_iter();
            points.map(|(z, weight)| (z, 2.0 * weight)).collect()
        }
        _ => {
            let points = gauss_points(count.div_ceil(2)).into_iter();
            points
                .map(|(z, weight)| (2.0 * z - 1.0, 2.0 * weight))
                .collect()
        }
    };
    let mut result = Vec::new();
    for (z, weight) in along {
        let across = (1.0 - z * z).sqrt();
        for step in 0..count {
            let angle = TAU * (step as f64 + 0.5) / count as f64;
            let direction = [across * angle.cos(), across * angle.sin(), z];
            result.push((direction, weight * 2.0 * PI / count as f64));
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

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
            let all = directions(dimension, 8);
            let integral = |f: &dyn Fn([f64; 3]) -> f64| -> f64 {
                all.iter().map(|&(s, weight)| weight * f(s)).sum()
            };
            assert!((integral(&|_| 1.0) - 4.0 * PI).abs() < 1e-12);
            for axis in 0..dimension {
                assert!(integral(&|s| s[axis]).abs() < 1e-12);
                let square = integral(&|s| s[axis] * s[axis]);
                assert!((square - 4.0 / 3.0 * PI).abs() < 1e-12);
            }
        }
    }
}
