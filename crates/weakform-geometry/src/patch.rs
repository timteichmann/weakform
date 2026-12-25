//! Surfaces of general shape, described by two parameters.

use std::f64::consts::TAU;

use crate::spline::{SplineSurface, SurfacePoint, wrap};
use crate::vector::{Point, add, cross, distance, dot, norm, scale, sub, unit};
use crate::{Curve, Frame};

/// How a surface arises.
#[derive(Clone, Debug)]
pub enum Shape {
    Spline(SplineSurface),
    /// A curve that is moved along a vector. The first parameter is that of the
    /// curve.
    Extrusion {
        curve: Curve,
        direction: Point,
    },
    /// A curve that is rotated around the z axis of a frame. The first parameter
    /// is the angle.
    Revolution {
        curve: Curve,
        frame: Frame,
    },
}

/// Moves the coordinate around a closed surface along the other one, so that lines along
/// the surface do not wind around it, as those of the parameters of swept pipes may.
#[derive(Clone, Debug)]
struct Twist {
    /// The parameter that runs around the surface.
    around: usize,
    /// Values of the other parameter with the shift there and its slope, which is linear
    /// in between.
    places: Vec<(f64, f64, f64)>,
}

impl Twist {
    /// The shift and its first two derivatives.
    fn at(&self, t: f64) -> [f64; 3] {
        let places = &self.places;
        let next = places.partition_point(|place| place.0 <= t);
        if next == 0 || next == places.len() {
            let end = places[next.saturating_sub(1)];
            return [end.1, end.2, 0.0];
        }
        let ((a, shift, slope), (b, _, last)) = (places[next - 1], places[next]);
        let bend = (last - slope) / (b - a);
        let along = t - a;
        let shift = shift + along * (slope + along * bend / 2.0);
        [shift, slope + along * bend, bend]
    }
}

/// A surface with plane coordinates that are proportional to its parameters, except for
/// the shift by a [`Twist`].
///
/// The coordinates are scaled so that they roughly agree with lengths.
#[derive(Clone, Debug)]
pub struct Patch {
    shape: Shape,
    ranges: [[f64; 2]; 2],
    /// Coordinates per parameter.
    stretch: [f64; 2],
    is_closed: [bool; 2],
    twist: Option<Twist>,
    /// Parameters and points spread over the surface.
    samples: Vec<([f64; 2], Point)>,
}

impl Patch {
    /// Prepares a surface.
    ///
    /// `extent` is the length over which an extrusion reaches to both sides of
    /// its curve; it has no meaning for other shapes.
    pub fn new(shape: Shape, extent: f64) -> Result<Self, String> {
        const COUNT: u32 = 16;
        let even = |[low, high]: [f64; 2]| -> Vec<f64> {
            (0..=COUNT)
                .map(|i| low + (high - low) * f64::from(i) / f64::from(COUNT))
                .collect()
        };
        let (ranges, parameters) = match &shape {
            Shape::Spline(surface) => (surface.ranges(), surface.samples()),
            Shape::Extrusion { direction, .. } => {
                if norm(*direction) == 0.0 {
                    return Err("extrusion direction missing".to_owned());
                }
                let reach = extent / norm(*direction);
                let ranges = [[0.0, 1.0], [-reach, reach]];
                (ranges, ranges.map(even))
            }
            Shape::Revolution { .. } => {
                let ranges = [[0.0, TAU], [0.0, 1.0]];
                (ranges, ranges.map(even))
            }
        };
        let mut patch = Patch {
            shape,
            ranges,
            stretch: [1.0; 2],
            is_closed: [false; 2],
            twist: None,
            samples: Vec::new(),
        };
        let mut lengths = [0.0; 2];
        for &u in &parameters[0] {
            for &v in &parameters[1] {
                let local = patch.evaluate([u, v]);
                for (sum, slope) in lengths.iter_mut().zip(local.first) {
                    *sum += norm(slope);
                }
                patch.samples.push(([u, v], local.point));
            }
        }
        if lengths.iter().any(|&sum| sum == 0.0 || !sum.is_finite()) {
            return Err("surface with zero area".to_owned());
        }
        let first = patch.samples[0].1;
        let distances = patch.samples.iter().map(|(_, p)| distance(first, *p));
        let size = distances.fold(0.0, f64::max);
        patch.is_closed = std::array::from_fn(|axis| {
            parameters[1 - axis].iter().all(|&other| {
                let [a, b] = patch.ranges[axis].map(|along| {
                    let mut position = [other; 2];
                    position[axis] = along;
                    patch.evaluate(position).point
                });
                distance(a, b) < 1e-7 * size
            })
        });
        patch.stretch = lengths.map(|sum| sum / patch.samples.len() as f64);
        patch.twist = patch.find_twist(&parameters);
        Ok(patch)
    }

    /// Finds out whether lines along a surface that is closed in one direction wind around it.
    fn find_twist(&self, parameters: &[Vec<f64>; 2]) -> Option<Twist> {
        /// Smallest slope of the lines that matters.
        const LEAST: f64 = 0.3;
        let around = match self.is_closed {
            [true, false] => 0,
            [false, true] => 1,
            _ => return None,
        };
        // Sharp edges have to stay straight lines.
        if !self.creases(around).is_empty() {
            return None;
        }
        let [low, high] = self.ranges[around];
        let slope = |t: f64| {
            let mut sums = [0.0; 2];
            for i in 0..8 {
                let mut position = [t; 2];
                position[around] = low + (high - low) * f64::from(i) / 8.0;
                let first = self.evaluate(position).first;
                sums[0] += dot(first[around], first[1 - around]);
                sums[1] += dot(first[around], first[around]);
            }
            if sums[1] > 0.0 {
                sums[0] / sums[1]
            } else {
                0.0
            }
        };
        let mut places: Vec<(f64, f64, f64)> = Vec::new();
        for pair in parameters[1 - around].windows(2) {
            places.extend(
                (0..4)
                    .map(|i| pair[0] + (pair[1] - pair[0]) * f64::from(i) / 4.0)
                    .map(|t| (t, 0.0, slope(t))),
            );
        }
        let end = self.ranges[1 - around][1];
        places.push((end, 0.0, slope(end)));
        for i in 1..places.len() {
            let (before, shift, first) = places[i - 1];
            places[i].1 = shift + (places[i].0 - before) * (first + places[i].2) / 2.0;
        }
        let steepest = places.iter().map(|place| place.2.abs()).fold(0.0, f64::max);
        let matters = steepest * self.stretch[around] > LEAST * self.stretch[1 - around];
        matters.then_some(Twist { around, places })
    }

    /// The parameters at a position.
    fn parameters(&self, position: [f64; 2]) -> [f64; 2] {
        let mut parameters = [0, 1].map(|i| position[i] / self.stretch[i]);
        if let Some(twist) = &self.twist {
            parameters[twist.around] -= twist.at(parameters[1 - twist.around])[0];
        }
        parameters
    }

    /// The position with the given parameters.
    fn position(&self, mut parameters: [f64; 2]) -> [f64; 2] {
        if let Some(twist) = &self.twist {
            let around = twist.around;
            let shifted = parameters[around] + twist.at(parameters[1 - around])[0];
            parameters[around] = wrap(shifted, self.ranges[around], true);
        }
        [0, 1].map(|i| parameters[i] * self.stretch[i])
    }

    pub(crate) fn placed(&self, place: &Frame) -> Self {
        let samples = self.samples.iter().map(|&(t, p)| (t, place.global(p)));
        Patch {
            shape: self.shape.placed(place),
            samples: samples.collect(),
            ..self.clone()
        }
    }

    /// The lowest and the highest value of both coordinates.
    pub fn limits(&self) -> [[f64; 2]; 2] {
        std::array::from_fn(|i| self.ranges[i].map(|end| end * self.stretch[i]))
    }

    /// Points spread over the whole surface.
    pub fn samples(&self) -> impl Iterator<Item = Point> + Clone {
        self.samples.iter().map(|sample| sample.1)
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    fn evaluate(&self, parameters: [f64; 2]) -> SurfacePoint {
        let [u, v]: [f64; 2] =
            std::array::from_fn(|i| wrap(parameters[i], self.ranges[i], self.is_closed[i]));
        match &self.shape {
            Shape::Spline(surface) => surface.evaluate([u, v]),
            Shape::Extrusion { curve, direction } => {
                let [point, slope, bend] = curve.evaluate(u);
                SurfacePoint {
                    point: add(point, scale(*direction, v)),
                    first: [slope, *direction],
                    second: [bend, [0.0; 3], [0.0; 3]],
                }
            }
            Shape::Revolution { curve, frame } => {
                let (sin, cos) = u.sin_cos();
                let turn = |[x, y, z]: Point| [x * cos - y * sin, x * sin + y * cos, z];
                let vector = |a: Point| frame.direction(a);
                let local = |a: Point| turn([dot(a, frame.x), dot(a, frame.y), dot(a, frame.z)]);
                let [point, slope, bend] = curve.evaluate(v);
                let (p, d, dd) = (turn(frame.local(point)), local(slope), local(bend));
                SurfacePoint {
                    point: frame.global(p),
                    first: [vector([-p[1], p[0], 0.0]), vector(d)],
                    second: [
                        vector([-p[0], -p[1], 0.0]),
                        vector([-d[1], d[0], 0.0]),
                        vector(dd),
                    ],
                }
            }
        }
    }

    /// The point with the given coordinates and its derivatives along them.
    pub fn at(&self, position: [f64; 2]) -> SurfacePoint {
        let [a, b] = self.stretch;
        let parameters = self.parameters(position);
        let mut local = self.evaluate(parameters);
        if let Some(twist) = &self.twist {
            let (around, along) = (twist.around, 1 - twist.around);
            let [_, slope, bend] = twist.at(parameters[along]);
            let first = local.first[around];
            let [own, mixed, other] = [
                local.second[2 * around],
                local.second[1],
                local.second[2 * along],
            ];
            local.first[along] = sub(local.first[along], scale(first, slope));
            local.second[1] = sub(mixed, scale(own, slope));
            let turned = sub(scale(own, slope * slope), scale(mixed, 2.0 * slope));
            local.second[2 * along] = add(other, sub(turned, scale(first, bend)));
        }
        local.first = [
            scale(local.first[0], 1.0 / a),
            scale(local.first[1], 1.0 / b),
        ];
        local.second = [
            scale(local.second[0], 1.0 / (a * a)),
            scale(local.second[1], 1.0 / (a * b)),
            scale(local.second[2], 1.0 / (b * b)),
        ];
        local
    }

    /// The normal at some coordinates. Where the surface shrinks to a point, it is the
    /// average of those around.
    pub(crate) fn normal(&self, position: [f64; 2]) -> Option<Point> {
        /// Smallest change of the position with the coordinates, which is usually about 1.
        const LEAST: f64 = 1e-9;
        let [a, b] = self.at(position).first;
        let lengths = [norm(a), norm(b)];
        if lengths[0].min(lengths[1]) > LEAST {
            return unit(cross(a, b));
        }
        let around = usize::from(lengths[1] < lengths[0]);
        let limits = self.limits();
        let [low, high] = limits[1 - around];
        let step = 1e-4 * (high - low);
        let sum = (0..8).fold([0.0; 3], |sum, i| {
            let mut near = position;
            near[around] =
                limits[around][0] + (limits[around][1] - limits[around][0]) * f64::from(i) / 8.0;
            near[1 - around] += if position[1 - around] < (low + high) / 2.0 {
                step
            } else {
                -step
            };
            let [a, b] = self.at(near).first;
            add(sum, unit(cross(a, b)).unwrap_or_default())
        });
        unit(sum)
    }

    /// Distances after which the coordinates repeat.
    pub fn periods(&self) -> [Option<f64>; 2] {
        std::array::from_fn(|i| {
            let [low, high] = self.ranges[i];
            self.is_closed[i].then(|| (high - low) * self.stretch[i])
        })
    }

    /// Coordinates of the closest point of the surface.
    ///
    /// If several points are about equally close, the one that is closest to
    /// `near` in the chart is chosen.
    pub fn project(&self, point: Point, near: Option<[f64; 2]>) -> [f64; 2] {
        let expected = near;
        let near = near.map(|near| self.parameters(near));
        let [width, height] = self.limits().map(|[low, high]| high - low);
        let size = norm(point) + width + height;
        if let Some(near) = near {
            // A point on the surface close to the expected place needs no search.
            let (gap, [u, v]) = self.refine(point, near);
            let is_close = |i: usize, value: f64| {
                let [low, high] = self.ranges[i];
                (value - near[i]).abs() < 0.1 * (high - low)
            };
            if gap < 1e-11 * size && is_close(0, u) && is_close(1, v) {
                return self.position([u, v]);
            }
        }
        // The closest samples, in order.
        const STARTS: usize = 4;
        let mut starts = [(f64::INFINITY, [0.0; 2], [0.0; 3]); STARTS];
        for &(parameters, p) in &self.samples {
            let gap = distance(p, point);
            // Where the surface shrinks to a point, many samples are the same and would
            // displace those that show the way.
            let is_known = |start: &(f64, [f64; 2], Point)| {
                start.0.is_finite() && distance(start.2, p) < 1e-9 * size
            };
            if gap < starts[STARTS - 1].0 && !starts.iter().any(is_known) {
                let place = starts.partition_point(|start| start.0 <= gap);
                starts[place..].rotate_right(1);
                starts[place] = (gap, parameters, p);
            }
        }
        let starts = starts.into_iter().filter(|start| start.0.is_finite());
        let starts = starts.map(|(gap, parameters, _)| (gap, parameters));
        let given = near.map(|near| (distance(self.evaluate(near).point, point), near));
        let found: Vec<(f64, [f64; 2])> = starts
            .chain(given)
            .flat_map(|start| [self.refine(point, start.1), start])
            .collect();
        let closest = found.iter().map(|f| f.0).fold(f64::INFINITY, f64::min);
        let limit = closest + 1e-9 * size;
        let from_near = |parameters: [f64; 2]| {
            expected.map_or(0.0, |expected| {
                let position = self.position(parameters);
                let periods = self.periods();
                let [across, along] = [0, 1].map(|i| {
                    let offset = position[i] - expected[i];
                    periods[i].map_or(offset, |period| offset - (offset / period).round() * period)
                });
                across.hypot(along)
            })
        };
        let [u, v] = found
            .iter()
            .filter(|f| f.0 <= limit)
            .map(|f| f.1)
            .min_by(|a, b| from_near(*a).total_cmp(&from_near(*b)))
            .unwrap_or([self.ranges[0][0], self.ranges[1][0]]);
        self.position([u, v])
    }

    /// Moves parameters to the closest point of the surface nearby.
    fn refine(&self, point: Point, start: [f64; 2]) -> (f64, [f64; 2]) {
        let mut position = start;
        for _ in 0..40 {
            let local = self.evaluate(position);
            let [a, b] = local.first;
            let offset = sub(point, local.point);
            let (e, f, g) = (dot(a, a), dot(a, b), dot(b, b));
            let (r, s) = (dot(offset, a), dot(offset, b));
            // The curvature of the surface matters for points far from it, unless they
            // are beyond its center.
            let [k, l, m] = local.second.map(|second| dot(offset, second));
            let (e, f, g) = if (e - k) * (g - m) - (f - l) * (f - l) > 1e-3 * e * g && e > k {
                (e - k, f - l, g - m)
            } else {
                (e, f, g)
            };
            let determinant = e * g - f * f;
            let step = if determinant > 1e-14 * e * g {
                [(g * r - f * s) / determinant, (e * s - f * r) / determinant]
            } else {
                // The surface degenerates, so it moves along one parameter only.
                [
                    if e > g { r / e } else { 0.0 },
                    if e > g || g == 0.0 { 0.0 } else { s / g },
                ]
            };
            let next: [f64; 2] = std::array::from_fn(|i| {
                wrap(position[i] + step[i], self.ranges[i], self.is_closed[i])
            });
            let done = (0..2).all(|i| {
                let [low, high] = self.ranges[i];
                (next[i] - position[i]).abs() < 1e-14 * (high - low)
            });
            position = next;
            if done {
                break;
            }
        }
        (distance(self.evaluate(position).point, point), position)
    }

    /// Coordinates along an axis at which the surface has a sharp edge.
    pub fn creases(&self, axis: usize) -> Vec<f64> {
        /// Smallest change of the direction of the surface, as the sine of an angle.
        const SHARP: f64 = 0.1;
        let of_curve = |curve: &Curve| match curve {
            Curve::Spline { curve, start, end } => {
                let joints = curve.joints().into_iter();
                let parameters = joints.map(|t| (t - start) / (end - start));
                parameters.filter(|t| *t > 0.0 && *t < 1.0).collect()
            }
            _ => Vec::new(),
        };
        let mut places = match (&self.shape, axis) {
            (Shape::Spline(surface), _) => std::mem::take(&mut surface.joints()[axis]),
            (Shape::Extrusion { curve, .. }, 0) | (Shape::Revolution { curve, .. }, 1) => {
                of_curve(curve)
            }
            _ => Vec::new(),
        };
        let [low, high] = self.ranges[axis];
        if self.is_closed[axis] {
            places.push(low);
        }
        let shift = 1e-7 * (high - low);
        let normal = |place: f64, other: f64| {
            let mut position = [other; 2];
            position[axis] = place;
            let [a, b] = self.evaluate(position).first;
            unit(cross(a, b))
        };
        let [first, last] = self.ranges[1 - axis];
        places.retain(|&place| {
            // Just before the first place is the last one of a closed surface.
            let before = if place == low { high } else { place } - shift;
            (1..16).any(|i| {
                let other = first + (last - first) * f64::from(i) / 16.0;
                let normals = [before, place + shift].map(|place| normal(place, other));
                let [Some(a), Some(b)] = normals else {
                    return false;
                };
                norm(cross(a, b)) > SHARP || dot(a, b) < 0.0
            })
        });
        places
            .into_iter()
            .map(|place| place * self.stretch[axis])
            .collect()
    }

    /// Coordinates at the two ends of a direction if the surface shrinks to a
    /// point there.
    pub fn poles(&self, axis: usize) -> [Option<f64>; 2] {
        let points = self.samples.iter().map(|&(parameters, _)| parameters);
        let across: Vec<f64> = points.map(|parameters| parameters[1 - axis]).collect();
        let size = self.stretch[1 - axis] * (self.ranges[1 - axis][1] - self.ranges[1 - axis][0]);
        self.ranges[axis].map(|end| {
            let at = |other: f64| {
                let mut position = [other; 2];
                position[axis] = end;
                self.evaluate(position).point
            };
            let first = at(across[0]);
            let shrinks = across.iter().all(|&t| distance(at(t), first) < 1e-7 * size);
            shrinks.then(|| end * self.stretch[axis])
        })
    }
}

/// The metric, as described for [`Chart::metric`](crate::Chart::metric), of
/// coordinates along which a surface has the given derivatives.
///
/// `usual` is the size that these have on most of the surface.
pub(crate) fn metric([first, second]: [Point; 2], usual: f64) -> [f64; 3] {
    // Where the surface degenerates, lengths must not vanish completely.
    let floor = 1e-3 * usual;
    let a = norm(first).max(floor);
    let area = norm(cross(first, second));
    [a, dot(first, second) / a, (area / a).max(floor)]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tube along z whose circles are turned against each other by half a radian each.
    fn twisted_tube() -> Patch {
        let half = 0.5_f64.sqrt();
        let square = [
            [1, 0],
            [1, 1],
            [0, 1],
            [-1, 1],
            [-1, 0],
            [-1, -1],
            [0, -1],
            [1, -1],
            [1, 0],
        ];
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (i, corner) in square.iter().enumerate() {
            for ring in 0..9 {
                let (sin, cos) = (0.5 * f64::from(ring)).sin_cos();
                let [x, y] = corner.map(f64::from);
                points.push([x * cos - y * sin, x * sin + y * cos, 0.5 * f64::from(ring)]);
                weights.push(if i % 2 == 0 { 1.0 } else { half });
            }
        }
        let around = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(f64::from).to_vec();
        let along = [0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 8].map(f64::from).to_vec();
        let surface = SplineSurface::new([2, 1], &points, [9, 9], [around, along], Some(&weights));
        Patch::new(Shape::Spline(surface.unwrap()), 1.0).unwrap()
    }

    #[test]
    fn projection_does_not_depend_on_the_knots() {
        let points: Vec<Point> = (0..9)
            .map(|i| [i / 3, i % 3].map(f64::from))
            .map(|[x, y]| [x, y, x * y * 0.3])
            .collect();
        for width in [1.0, 1e-8] {
            let knots = [0.0, 0.0, 0.0, width, width, width].to_vec();
            let surface = SplineSurface::new([2, 2], &points, [3, 3], [knots.clone(), knots], None);
            let patch = Patch::new(Shape::Spline(surface.unwrap()), 0.0).unwrap();
            let point = patch.at([0.7, 0.8]).point;
            let found = patch.project(point, Some([1.9, 0.1]));
            assert!(distance(patch.at(found).point, point) < 1e-12, "{found:?}");
        }
    }

    #[test]
    fn coordinates_do_not_wind_around_a_tube() {
        let patch = twisted_tube();
        let period = patch.periods()[0].unwrap();
        let [_, [low, high]] = patch.limits();
        for i in 0..20 {
            let position = [
                period * 0.05 * f64::from(i),
                low + (high - low) * (0.02 + 0.047 * f64::from(i)),
            ];
            let local = patch.at(position);
            let [a, b] = local.first;
            // The parameters themselves wind around it at an angle of 45 degrees.
            assert!(dot(a, b).abs() < 0.15 * norm(a) * norm(b));
            // The derivatives are those of the points.
            for axis in 0..2 {
                let step = 1e-6;
                let [before, after] = [-step, step].map(|step| {
                    let mut near = position;
                    near[axis] += step;
                    patch.at(near).point
                });
                let slope = scale(sub(after, before), 0.5 / step);
                assert!(distance(slope, local.first[axis]) < 1e-6);
            }
            let found = patch.project(local.point, None);
            let offset = found[0] - position[0];
            assert!((offset - (offset / period).round() * period).abs() < 1e-9);
            assert!((found[1] - position[1]).abs() < 1e-9);
        }
    }
}
