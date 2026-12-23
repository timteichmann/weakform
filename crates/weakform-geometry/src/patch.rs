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

/// A surface with plane coordinates that are proportional to its parameters.
///
/// The coordinates are scaled so that they roughly agree with lengths.
#[derive(Clone, Debug)]
pub struct Patch {
    shape: Shape,
    ranges: [[f64; 2]; 2],
    /// Coordinates per parameter.
    stretch: [f64; 2],
    is_closed: [bool; 2],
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
                    return Err("an extrusion needs a direction".to_owned());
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
            return Err("a surface has no area".to_owned());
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
        Ok(patch)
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
                let vector = |a: Point| {
                    let sum = add(scale(frame.x, a[0]), scale(frame.y, a[1]));
                    add(sum, scale(frame.z, a[2]))
                };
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
        let mut local = self.evaluate([position[0] / a, position[1] / b]);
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
        let near = near.map(|[u, v]| [u / self.stretch[0], v / self.stretch[1]]);
        let size = norm(point) + self.stretch[0] + self.stretch[1];
        if let Some(near) = near {
            // A point on the surface close to the expected place needs no search.
            let (gap, [u, v]) = self.refine(point, near);
            let is_close = |i: usize, value: f64| {
                let [low, high] = self.ranges[i];
                (value - near[i]).abs() < 0.1 * (high - low)
            };
            if gap < 1e-11 * size && is_close(0, u) && is_close(1, v) {
                return [u * self.stretch[0], v * self.stretch[1]];
            }
        }
        // The closest samples, in order.
        const STARTS: usize = 4;
        let mut starts = [(f64::INFINITY, [0.0; 2]); STARTS];
        for &(parameters, p) in &self.samples {
            let gap = distance(p, point);
            if gap < starts[STARTS - 1].0 {
                let place = starts.partition_point(|start| start.0 <= gap);
                starts[place..].rotate_right(1);
                starts[place] = (gap, parameters);
            }
        }
        let starts = starts.into_iter().filter(|start| start.0.is_finite());
        let given = near.map(|near| (distance(self.evaluate(near).point, point), near));
        let found: Vec<(f64, [f64; 2])> = starts
            .chain(given)
            .flat_map(|start| [self.refine(point, start.1), start])
            .collect();
        let closest = found.iter().map(|f| f.0).fold(f64::INFINITY, f64::min);
        let limit = closest + 1e-9 * size;
        let from_near = |[u, v]: [f64; 2]| {
            near.map_or(0.0, |near| {
                let axis = |i: usize, value: f64| {
                    let [low, high] = self.ranges[i];
                    let period = high - low;
                    let offset = value - near[i];
                    let turns = if self.is_closed[i] {
                        (offset / period).round()
                    } else {
                        0.0
                    };
                    (offset - turns * period) * self.stretch[i]
                };
                axis(0, u).hypot(axis(1, v))
            })
        };
        let [u, v] = found
            .iter()
            .filter(|f| f.0 <= limit)
            .map(|f| f.1)
            .min_by(|a, b| from_near(*a).total_cmp(&from_near(*b)))
            .unwrap_or([self.ranges[0][0], self.ranges[1][0]]);
        [u * self.stretch[0], v * self.stretch[1]]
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
pub(crate) fn metric([first, second]: [Point; 2]) -> [f64; 3] {
    // Where the surface degenerates, lengths must not vanish completely.
    const FLOOR: f64 = 1e-3;
    let a = norm(first).max(FLOOR);
    let area = norm(cross(first, second));
    [a, dot(first, second) / a, (area / a).max(FLOOR)]
}
