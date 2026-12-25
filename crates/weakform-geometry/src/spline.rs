//! Curves and surfaces made of rational polynomials (NURBS).
//!
//! The basis functions follow from their recurrence, derivatives of rational functions and closest
//! points as usual.

use crate::Frame;
use crate::vector::{Point, add, distance, dot, norm, scale, sub};

/// Largest polynomial degree that is accepted.
const MAX_DEGREE: usize = 25;

/// Values of all basis functions that do not vanish somewhere, followed by zeros.
type Values = [f64; MAX_DEGREE + 1];

/// Piecewise polynomial basis functions of one parameter.
#[derive(Clone, Debug)]
struct Basis {
    degree: usize,
    knots: Vec<f64>,
}

impl Basis {
    /// Checks that the knots fit to a number of control points.
    fn new(degree: usize, knots: Vec<f64>, count: usize) -> Result<Self, String> {
        if degree == 0 || degree > MAX_DEGREE {
            return Err(format!("spline degree {degree} not supported"));
        }
        if count <= degree || knots.len() != count + degree + 1 {
            return Err("numbers of spline knots and points inconsistent".to_owned());
        }
        let increasing = knots.windows(2).all(|pair| pair[0] <= pair[1]);
        if !increasing || knots.iter().any(|knot| !knot.is_finite()) {
            return Err("spline knots not in increasing order".to_owned());
        }
        if knots[degree] >= knots[count] {
            return Err("empty spline parameter range".to_owned());
        }
        Ok(Basis { degree, knots })
    }

    fn range(&self) -> [f64; 2] {
        [
            self.knots[self.degree],
            self.knots[self.knots.len() - self.degree - 1],
        ]
    }

    /// Index of the first basis function that does not vanish at `t`, and the
    /// values and first two derivatives of all that do not.
    fn evaluate(&self, t: f64) -> (usize, [Values; 3]) {
        let (p, knots) = (self.degree, &self.knots);
        let last = knots.len() - p - 2;
        // The knot interval that contains the parameter.
        let span = (knots.partition_point(|&knot| knot <= t)).clamp(p + 1, last + 1) - 1;
        let span = (p..=span)
            .rev()
            .find(|&i| knots[i] < knots[i + 1])
            .unwrap_or(p);
        // The derivative of a function follows from two of the next lower degree.
        let differentiate = |values: &Values, degree: usize| -> Values {
            let mut result = [0.0; MAX_DEGREE + 1];
            for (i, value) in values.iter().enumerate().take(degree) {
                let width = knots[span + 1 + i] - knots[span + 1 + i - degree];
                let slope = degree as f64 * value / width;
                result[i] -= slope;
                result[i + 1] += slope;
            }
            result
        };
        // Functions of increasing degree `d`, of which there are d + 1.
        let mut values = [0.0; MAX_DEGREE + 1];
        values[0] = 1.0;
        let mut first = [0.0; MAX_DEGREE + 1];
        let mut second = [0.0; MAX_DEGREE + 1];
        for degree in 1..=p {
            if degree + 1 == p {
                second = differentiate(&differentiate(&values, degree), p);
            }
            if degree == p {
                first = differentiate(&values, p);
            }
            let mut next = [0.0; MAX_DEGREE + 1];
            for (i, value) in values.iter().enumerate().take(degree) {
                let low = knots[span + 1 + i - degree];
                let high = knots[span + 1 + i];
                let part = value / (high - low);
                next[i] += part * (high - t);
                next[i + 1] += part * (t - low);
            }
            values = next;
        }
        (span - p, [values, first, second])
    }

    /// Places between two pieces that may meet at an angle.
    fn joints(&self) -> Vec<f64> {
        let [low, high] = self.range();
        let mut joints: Vec<f64> = self
            .knots
            .windows(self.degree)
            .filter(|knots| knots[0] == knots[self.degree - 1])
            .map(|knots| knots[0])
            .filter(|&knot| knot > low && knot < high)
            .collect();
        joints.dedup();
        joints
    }

    /// Parameters spread over all polynomial pieces.
    fn samples(&self) -> Vec<f64> {
        let [low, high] = self.range();
        let pieces: Vec<[f64; 2]> = self
            .knots
            .windows(2)
            .map(|pair| [pair[0], pair[1]])
            .filter(|&[a, b]| a < b && a >= low && b <= high)
            .collect();
        let count = (self.degree + 1).max(3).max(12 / pieces.len());
        let mut samples: Vec<f64> = pieces
            .iter()
            .flat_map(|[a, b]| (0..count).map(move |i| a + (b - a) * i as f64 / count as f64))
            .collect();
        samples.push(high);
        samples
    }
}

/// A control point multiplied by its weight, followed by the weight.
type Weighted = [f64; 4];

fn weighted(points: &[Point], weights: Option<&[f64]>) -> Result<Vec<Weighted>, String> {
    if weights.is_some_and(|w| w.len() != points.len() || !w.iter().all(|&w| w > 0.0)) {
        return Err("positive weight per spline point required".to_owned());
    }
    let weight = |i: usize| weights.map_or(1.0, |weights| weights[i]);
    Ok(points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            [
                p[0] * weight(i),
                p[1] * weight(i),
                p[2] * weight(i),
                weight(i),
            ]
        })
        .collect())
}

fn split(value: Weighted) -> (Point, f64) {
    ([value[0], value[1], value[2]], value[3])
}

fn placed(points: &[Weighted], place: &Frame) -> Vec<Weighted> {
    let place = |point: &Weighted| {
        let (value, weight) = split(*point);
        let [x, y, z] = scale(place.global(scale(value, 1.0 / weight)), weight);
        [x, y, z, weight]
    };
    points.iter().map(place).collect()
}

/// Moves a parameter into a range, or to its closest end if the ends do not meet.
pub(crate) fn wrap(t: f64, [low, high]: [f64; 2], is_closed: bool) -> f64 {
    if is_closed && !(low..=high).contains(&t) {
        low + (t - low).rem_euclid(high - low)
    } else {
        t.clamp(low, high)
    }
}

/// A spline curve.
#[derive(Clone, Debug)]
pub struct SplineCurve {
    basis: Basis,
    points: Vec<Weighted>,
    is_closed: bool,
    samples: Vec<(f64, Point)>,
}

impl SplineCurve {
    /// Creates a curve from its degree, control points, knots and weights.
    ///
    /// Knots are repeated according to their multiplicity.
    pub fn new(
        degree: usize,
        points: &[Point],
        knots: Vec<f64>,
        weights: Option<&[f64]>,
    ) -> Result<Self, String> {
        let basis = Basis::new(degree, knots, points.len())?;
        let mut curve = SplineCurve {
            points: weighted(points, weights)?,
            is_closed: false,
            samples: Vec::new(),
            basis,
        };
        let parameters = curve.basis.samples();
        curve.samples = parameters.iter().map(|&t| (t, curve.point(t))).collect();
        let [start, end] = curve.range().map(|t| curve.point(t));
        curve.is_closed = distance(start, end) < 1e-7 * curve.size();
        Ok(curve)
    }

    pub(crate) fn placed(&self, place: &Frame) -> Self {
        let samples = self.samples.iter().map(|&(t, p)| (t, place.global(p)));
        SplineCurve {
            points: placed(&self.points, place),
            samples: samples.collect(),
            ..self.clone()
        }
    }

    fn size(&self) -> f64 {
        let first = self.samples[0].1;
        let distances = self.samples.iter().map(|(_, p)| distance(first, *p));
        distances.fold(0.0, f64::max)
    }

    /// The first and the last parameter.
    pub fn range(&self) -> [f64; 2] {
        self.basis.range()
    }

    /// Places where the direction of the curve can change suddenly.
    pub(crate) fn joints(&self) -> Vec<f64> {
        self.basis.joints()
    }

    /// Whether the curve ends where it starts.
    pub fn is_closed(&self) -> bool {
        self.is_closed
    }

    /// The point and its first two derivatives.
    pub fn evaluate(&self, t: f64) -> [Point; 3] {
        let t = wrap(t, self.range(), self.is_closed);
        let (first, functions) = self.basis.evaluate(t);
        let [a, da, dda] = functions.map(|values| {
            let mut sum = [0.0; 4];
            let values = &values[..=self.basis.degree];
            for (value, point) in values.iter().zip(&self.points[first..]) {
                for (s, x) in sum.iter_mut().zip(point) {
                    *s += value * x;
                }
            }
            split(sum)
        });
        let point = scale(a.0, 1.0 / a.1);
        let slope = scale(sub(da.0, scale(point, da.1)), 1.0 / a.1);
        let rest = add(scale(slope, 2.0 * da.1), scale(point, dda.1));
        [point, slope, scale(sub(dda.0, rest), 1.0 / a.1)]
    }

    pub fn point(&self, t: f64) -> Point {
        self.evaluate(t)[0]
    }

    /// The parameter of the closest point of the curve.
    pub fn project(&self, point: Point) -> f64 {
        let range = self.range();
        let mut starts: Vec<(f64, f64)> = self
            .samples
            .iter()
            .map(|&(t, p)| (distance(p, point), t))
            .collect();
        starts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let refine = |start: f64| {
            let mut t = start;
            for _ in 0..30 {
                let [p, d, dd] = self.evaluate(t);
                let offset = sub(point, p);
                // The curvature matters for points far from the curve, unless they are
                // beyond its center.
                let square = dot(d, d);
                let bent = square - dot(offset, dd);
                let slope = if bent > 0.1 * square { bent } else { square };
                let step = dot(offset, d) / slope.max(f64::MIN_POSITIVE);
                let next = wrap(t + step, range, self.is_closed);
                let done = (next - t).abs() < 1e-14 * (range[1] - range[0]);
                t = next;
                if done {
                    break;
                }
            }
            (distance(self.point(t), point), t)
        };
        let refined = starts.iter().take(4).map(|&(_, t)| refine(t));
        let best = refined.chain(starts.first().copied());
        best.min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or(range[0], |(_, t)| t)
    }
}

/// A point of a surface with the derivatives along both parameters.
#[derive(Clone, Copy, Debug)]
pub struct SurfacePoint {
    pub point: Point,
    /// Derivatives along the first and the second parameter.
    pub first: [Point; 2],
    /// Second derivatives: twice along the first, mixed, twice along the second.
    pub second: [Point; 3],
}

impl SurfacePoint {
    /// The smallest radius of curvature.
    ///
    /// From the mean and the Gaussian curvature.
    pub fn curvature_radius(&self) -> f64 {
        let [a, b] = self.first;
        let normal = crate::vector::cross(a, b);
        let area = norm(normal);
        let [l, m, n] = self.second.map(|d| dot(d, normal) / area);
        let (e, f, g) = (dot(a, a), dot(a, b), dot(b, b));
        // Mean and Gaussian curvature.
        let mean = (e * n - 2.0 * f * m + g * l) / (2.0 * area * area);
        let gauss = (l * n - m * m) / (area * area);
        let largest = mean.abs() + (mean * mean - gauss).max(0.0).sqrt();
        largest.recip()
    }
}

/// A spline surface.
#[derive(Clone, Debug)]
pub struct SplineSurface {
    bases: [Basis; 2],
    /// Points with the same first index follow each other.
    points: Vec<Weighted>,
}

impl SplineSurface {
    /// Creates a surface from degrees, control points, knots and weights.
    ///
    /// The second index of the points varies fastest.
    pub fn new(
        degrees: [usize; 2],
        points: &[Point],
        counts: [usize; 2],
        knots: [Vec<f64>; 2],
        weights: Option<&[f64]>,
    ) -> Result<Self, String> {
        if counts[0] * counts[1] != points.len() {
            return Err("spline surface points without grid structure".to_owned());
        }
        let [first, second] = knots;
        Ok(SplineSurface {
            bases: [
                Basis::new(degrees[0], first, counts[0])?,
                Basis::new(degrees[1], second, counts[1])?,
            ],
            points: weighted(points, weights)?,
        })
    }

    pub(crate) fn placed(&self, place: &Frame) -> Self {
        SplineSurface {
            bases: self.bases.clone(),
            points: placed(&self.points, place),
        }
    }

    /// Parameters along which the direction of the surface can change suddenly.
    pub(crate) fn joints(&self) -> [Vec<f64>; 2] {
        [0, 1].map(|axis| self.bases[axis].joints())
    }

    pub(crate) fn ranges(&self) -> [[f64; 2]; 2] {
        [self.bases[0].range(), self.bases[1].range()]
    }

    pub(crate) fn samples(&self) -> [Vec<f64>; 2] {
        [self.bases[0].samples(), self.bases[1].samples()]
    }

    pub fn evaluate(&self, [u, v]: [f64; 2]) -> SurfacePoint {
        let (first_u, along_u) = self.bases[0].evaluate(u);
        let (first_v, along_v) = self.bases[1].evaluate(v);
        let columns = self.points.len() / (self.bases[0].knots.len() - self.bases[0].degree - 1);
        // Sums with the values and derivatives along the second parameter.
        let mut rows = [[[0.0; 4]; 3]; 3];
        for row in 0..=self.bases[0].degree {
            let start = (first_u + row) * columns + first_v;
            let mut along = [[0.0; 4]; 3];
            let points = &self.points[start..=start + self.bases[1].degree];
            for (k, point) in points.iter().enumerate() {
                for (sum, values) in along.iter_mut().zip(&along_v) {
                    for (s, x) in sum.iter_mut().zip(point) {
                        *s += values[k] * x;
                    }
                }
            }
            for (sums, values) in rows.iter_mut().zip(&along_u) {
                for (sum, part) in sums.iter_mut().zip(&along) {
                    for (s, x) in sum.iter_mut().zip(part) {
                        *s += values[row] * x;
                    }
                }
            }
        }
        let sum = |i: usize, j: usize| split(rows[i][j]);
        let (value, w) = sum(0, 0);
        let point = scale(value, 1.0 / w);
        let quotient = |(value, _): (Point, f64), known: Point| scale(sub(value, known), 1.0 / w);
        let (du, dv) = (sum(1, 0), sum(0, 1));
        let first = [du, dv].map(|d| quotient(d, scale(point, d.1)));
        let twice = |d: (Point, f64), slope: (Point, f64), along: Point| {
            quotient(d, add(scale(along, 2.0 * slope.1), scale(point, d.1)))
        };
        let mixed = sum(1, 1);
        let cross_terms = add(scale(first[1], du.1), scale(first[0], dv.1));
        let second = [
            twice(sum(2, 0), du, first[0]),
            quotient(mixed, add(cross_terms, scale(point, mixed.1))),
            twice(sum(0, 2), dv, first[1]),
        ];
        SurfacePoint {
            point,
            first,
            second,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A quarter circle in the xy plane.
    fn quarter(radius: f64) -> SplineCurve {
        let points = [
            [radius, 0.0, 0.0],
            [radius, radius, 0.0],
            [0.0, radius, 0.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        SplineCurve::new(2, &points, knots, Some(&[1.0, 0.5_f64.sqrt(), 1.0])).unwrap()
    }

    #[test]
    fn rational_curve_is_a_circle() {
        let curve = quarter(2.0);
        for t in [0.0, 0.2, 0.5, 0.9, 1.0] {
            let [p, d, dd] = curve.evaluate(t);
            assert!((norm(p) - 2.0).abs() < 1e-14 && dot(p, d).abs() < 1e-13);
            let curvature = norm(crate::vector::cross(d, dd)) / norm(d).powi(3);
            assert!((curvature - 0.5).abs() < 1e-13);
            for outside in [1.3, 5.0].map(|factor| scale(p, factor)) {
                assert!((curve.project(outside) - t).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn derivatives_match_differences() {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.4, 0.7, 1.0, 1.0, 1.0, 1.0];
        let points: Vec<Point> = (0..6)
            .map(|i| {
                let x = f64::from(i);
                [x, (1.7 * x).sin(), (0.9 * x).cos()]
            })
            .collect();
        let weights = [1.0, 2.0, 0.7, 1.5, 1.0, 3.0];
        let curve = SplineCurve::new(3, &points, knots.clone(), Some(&weights)).unwrap();
        let h = 1e-5;
        for t in [0.1, 0.4 + 2.0 * h, 0.55, 0.93] {
            let [low, high] = [t - h, t + h].map(|t| curve.evaluate(t));
            for order in 0..2 {
                let slope = scale(sub(high[order], low[order]), 0.5 / h);
                assert!(distance(slope, curve.evaluate(t)[order + 1]) < 1e-6);
            }
        }

        let grid: Vec<Point> = points
            .iter()
            .flat_map(|p| {
                [
                    [p[0], p[1], 0.0],
                    [p[0] + 0.2, 1.0 + p[2], 1.0],
                    [p[2], 3.0, p[1]],
                ]
            })
            .collect();
        let weights: Vec<f64> = (0..18).map(|i| 1.0 + 0.1 * f64::from(i % 5)).collect();
        let second = vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0];
        let knots = [knots, second];
        let surface = SplineSurface::new([3, 2], &grid, [6, 3], knots, Some(&weights)).unwrap();
        let at = [0.33, 1.2];
        let exact = surface.evaluate(at);
        for axis in 0..2 {
            let [low, high] = [-h, h].map(|step| {
                let mut position = at;
                position[axis] += step;
                surface.evaluate(position)
            });
            let slope = |a: Point, b: Point| scale(sub(b, a), 0.5 / h);
            assert!(distance(slope(low.point, high.point), exact.first[axis]) < 1e-6);
            for other in 0..2 {
                let second = slope(low.first[other], high.first[other]);
                assert!(distance(second, exact.second[axis + other]) < 1e-5);
            }
        }
    }

    #[test]
    fn inconsistent_splines_are_errors() {
        let points = [[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let curve = |degree, knots: &[f64]| SplineCurve::new(degree, &points, knots.to_vec(), None);
        assert!(curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).is_ok());
        assert!(curve(0, &[0.0, 0.0, 0.0, 1.0]).is_err());
        assert!(curve(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).is_err());
        assert!(curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0]).is_err());
        assert!(curve(2, &[0.0, 0.0, 1.0, 0.5, 1.0, 1.0]).is_err());
        assert!(curve(2, &[0.0; 6]).is_err());
        let line = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0].to_vec();
        assert!(SplineCurve::new(2, &points, line, Some(&[1.0, 0.0, 1.0])).is_err());
    }
}
