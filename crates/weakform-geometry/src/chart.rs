//! Plane coordinates on surfaces.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use crate::patch::{Patch, metric};
use crate::vector::{Point, add, scale};
use crate::{Frame, Surface};

/// Plane coordinates on a surface.
///
/// Except for [`Chart::Patch`], they preserve angles: small shapes on the
/// surface look the same in the chart except for their size.
#[derive(Clone, Debug)]
pub enum Chart {
    Plane(Frame),
    /// Unrolled, with the arc length and the height as coordinates.
    Cylinder {
        frame: Frame,
        radius: f64,
    },
    /// The angle around the axis and the logarithm of the radius.
    Cone(Cone),
    /// Like [`Chart::Cone`], but in polar coordinates around the tip.
    ConeTip {
        cone: Cone,
        /// The radius that has a distance of 1 from the origin.
        reference: f64,
    },
    /// Projection from the point where the z axis leaves the sphere.
    Sphere {
        frame: Frame,
        radius: f64,
    },
    Torus {
        frame: Frame,
        major: f64,
        minor: f64,
        /// Whether the first coordinate runs around the tube instead of the axis.
        around_tube: bool,
    },
    /// Coordinates proportional to the parameters of a surface.
    Patch {
        patch: Arc<Patch>,
        /// Whether the first coordinate belongs to the second parameter.
        turned: bool,
    },
    /// Polar coordinates around a point to which one side of a patch shrinks.
    PatchPole {
        patch: Arc<Patch>,
        turned: bool,
        /// The second coordinate in [`Chart::Patch`] at the pole.
        pole: f64,
        /// Whether that coordinate grows towards the pole.
        is_upper: bool,
    },
}

/// A cone around the z axis of a frame.
#[derive(Clone, Copy, Debug)]
pub struct Cone {
    pub frame: Frame,
    /// Radius at the origin of the frame.
    pub radius: f64,
    /// Angle between the axis and the surface. The radius grows along the axis.
    pub half_angle: f64,
}

impl Cone {
    pub fn tip(&self) -> Point {
        let height = -self.radius / self.half_angle.tan();
        self.frame.global([0.0, 0.0, height])
    }

    /// Distance from the axis at the height of a point; negative beyond the tip.
    pub fn radius_at(&self, point: Point) -> f64 {
        self.radius + self.frame.local(point)[2] * self.half_angle.tan()
    }

    fn point(&self, radius: f64, angle: f64) -> Point {
        let (sin, cos) = angle.sin_cos();
        let height = (radius - self.radius) / self.half_angle.tan();
        self.frame.global([radius * cos, radius * sin, height])
    }
}

/// Converts the angle around the tube of a torus to a coordinate for which the
/// chart preserves angles.
fn tube_coordinate(major: f64, minor: f64, angle: f64) -> f64 {
    let half = angle / 2.0;
    let root = (major * major - minor * minor).sqrt();
    let turned = ((major - minor).sqrt() * half.sin()).atan2((major + minor).sqrt() * half.cos());
    2.0 * minor / root * turned
}

fn tube_angle(major: f64, minor: f64, coordinate: f64) -> f64 {
    let root = (major * major - minor * minor).sqrt();
    let turned = coordinate * root / (2.0 * minor);
    2.0 * ((major + minor).sqrt() * turned.sin()).atan2((major - minor).sqrt() * turned.cos())
}

impl Chart {
    /// The chart of a surface that suits most of its parts.
    pub fn new(surface: &Surface) -> Self {
        match *surface {
            Surface::Patch(ref patch) => Chart::Patch {
                patch: Arc::clone(patch),
                turned: false,
            },
            Surface::Plane(frame) => Chart::Plane(frame),
            Surface::Cylinder { frame, radius } => Chart::Cylinder { frame, radius },
            Surface::Cone(cone) => Chart::Cone(cone),
            Surface::Sphere { frame, radius } => Chart::Sphere { frame, radius },
            Surface::Torus {
                frame,
                major,
                minor,
            } => Chart::Torus {
                frame,
                major,
                minor,
                around_tube: false,
            },
        }
    }

    /// The point with the given chart coordinates.
    pub fn point(&self, [u, v]: [f64; 2]) -> Point {
        match self {
            Chart::Patch { patch, turned } => patch.at(turn_back([u, v], *turned)).point,
            Chart::PatchPole { patch, .. } => patch.at(self.patch_position([u, v])).point,
            Chart::Plane(frame) => frame.global([u, v, 0.0]),
            Chart::Cylinder { frame, radius } => {
                let (sin, cos) = (u / radius).sin_cos();
                frame.global([radius * cos, radius * sin, v])
            }
            Chart::Cone(cone) => cone.point((v * cone.half_angle.sin()).exp(), u),
            Chart::ConeTip { cone, reference } => {
                let radius = reference * u.hypot(v).powf(cone.half_angle.sin());
                cone.point(radius, v.atan2(u))
            }
            Chart::Sphere { frame, radius } => {
                let square = u * u + v * v;
                let factor = 2.0 * radius / (1.0 + square);
                frame.global([factor * u, factor * v, radius - factor])
            }
            Chart::Torus {
                frame,
                major,
                minor,
                around_tube,
            } => {
                let (around, along) = if *around_tube { (-v, u) } else { (u, v) };
                let (sin, cos) = tube_angle(*major, *minor, along).sin_cos();
                let distance = major + minor * cos;
                frame.global([
                    distance * around.cos(),
                    distance * around.sin(),
                    minor * sin,
                ])
            }
        }
    }

    /// Chart coordinates of the closest point of the surface.
    pub fn coordinates(&self, point: Point) -> [f64; 2] {
        match self {
            Chart::Patch { patch, turned } => turn(patch.project(point, None), *turned),
            Chart::PatchPole {
                patch,
                turned,
                pole,
                ..
            } => {
                let [around, along] = turn(patch.project(point, None), *turned);
                let angle = around * TAU / self.circumference();
                let distance = (along - pole).abs();
                [distance * angle.cos(), distance * angle.sin()]
            }
            Chart::Plane(frame) => {
                let [x, y, _] = frame.local(point);
                [x, y]
            }
            Chart::Cylinder { frame, radius } => {
                let [x, y, z] = frame.local(point);
                [radius * y.atan2(x), z]
            }
            Chart::Cone(cone) => {
                let [x, y, _] = cone.frame.local(point);
                let radius = cone.radius_at(point).max(f64::MIN_POSITIVE);
                [y.atan2(x), radius.ln() / cone.half_angle.sin()]
            }
            Chart::ConeTip { cone, reference } => {
                let [x, y, _] = cone.frame.local(point);
                let radius = cone.radius_at(point).max(0.0) / reference;
                let distance = radius.powf(1.0 / cone.half_angle.sin());
                let (sin, cos) = y.atan2(x).sin_cos();
                [distance * cos, distance * sin]
            }
            Chart::Sphere { frame, .. } => {
                let [x, y, z] = frame.local(point);
                let rest = x.hypot(y).hypot(z) - z;
                [x / rest, y / rest]
            }
            Chart::Torus {
                frame,
                major,
                minor,
                around_tube,
            } => {
                let [x, y, z] = frame.local(point);
                let around = y.atan2(x);
                let along = tube_coordinate(*major, *minor, z.atan2(x.hypot(y) - major));
                if *around_tube {
                    [along, -around]
                } else {
                    [around, along]
                }
            }
        }
    }

    /// Like [`Chart::coordinates`], choosing the periodic image closest to `near`.
    pub fn coordinates_near(&self, point: Point, near: [f64; 2]) -> [f64; 2] {
        let position = match self {
            Chart::Patch { patch, turned } => {
                let near = turn_back(near, *turned);
                turn(patch.project(point, Some(near)), *turned)
            }
            _ => self.coordinates(point),
        };
        let periods = self.periods();
        std::array::from_fn(|i| match periods[i] {
            Some(period) => position[i] + ((near[i] - position[i]) / period).round() * period,
            None => position[i],
        })
    }

    /// Distances after which the coordinates repeat.
    pub fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Chart::Patch { patch, turned } => {
                let [first, second] = patch.periods();
                if *turned {
                    [second, first]
                } else {
                    [first, second]
                }
            }
            Chart::Plane(_)
            | Chart::ConeTip { .. }
            | Chart::Sphere { .. }
            | Chart::PatchPole { .. } => [None, None],
            Chart::Cylinder { radius, .. } => [Some(TAU * radius), None],
            Chart::Cone(_) => [Some(TAU), None],
            Chart::Torus {
                major,
                minor,
                around_tube,
                ..
            } => {
                let tube = 2.0 * tube_coordinate(*major, *minor, PI);
                if *around_tube {
                    [Some(tube), Some(TAU)]
                } else {
                    [Some(TAU), Some(tube)]
                }
            }
        }
    }

    /// Converts small distances in the chart to lengths on the surface.
    ///
    /// The length of `[u, v]` is that of the vector `[a u + b v, c v]`, where the
    /// result is `[a, b, c]`.
    pub fn metric(&self, position: [f64; 2]) -> [f64; 3] {
        let scale = match self {
            Chart::Patch { patch, turned } => {
                let [first, second] = patch.at(turn_back(position, *turned)).first;
                return metric(if *turned {
                    [second, scale(first, -1.0)]
                } else {
                    [first, second]
                });
            }
            Chart::PatchPole {
                patch,
                turned,
                is_upper,
                ..
            } => {
                let [x, y] = position;
                // At the pole itself all directions around it are the same point.
                let distance = x.hypot(y).max(1e-9 * self.circumference());
                let (sin, cos) = y.atan2(x).sin_cos();
                let position = self.patch_position([distance * cos, distance * sin]);
                let [first, second] = patch.at(position).first;
                let (around, along) = if *turned {
                    (second, scale(first, -1.0))
                } else {
                    (first, second)
                };
                let around = scale(around, self.circumference() / (TAU * distance));
                let along = scale(along, if *is_upper { -1.0 } else { 1.0 });
                return metric([
                    add(scale(along, cos), scale(around, -sin)),
                    add(scale(along, sin), scale(around, cos)),
                ]);
            }
            Chart::Plane(_) | Chart::Cylinder { .. } => 1.0,
            Chart::Cone(cone) => (position[1] * cone.half_angle.sin()).exp(),
            Chart::ConeTip { cone, reference } => {
                let distance = position[0].hypot(position[1]);
                reference * distance.powf(cone.half_angle.sin() - 1.0)
            }
            Chart::Sphere { radius, .. } => {
                let square = position[0].powi(2) + position[1].powi(2);
                2.0 * radius / (1.0 + square)
            }
            Chart::Torus {
                major,
                minor,
                around_tube,
                ..
            } => {
                let along = position[usize::from(!around_tube)];
                major + minor * tube_angle(*major, *minor, along).cos()
            }
        };
        [scale, 0.0, scale]
    }

    /// Coordinates in the patch that this chart belongs to.
    ///
    /// # Panics
    /// If the chart does not belong to a patch.
    pub fn patch_position(&self, position: [f64; 2]) -> [f64; 2] {
        match self {
            Chart::Patch { turned, .. } => turn_back(position, *turned),
            Chart::PatchPole {
                turned,
                pole,
                is_upper,
                ..
            } => {
                let [x, y] = position;
                let around = y.atan2(x) * self.circumference() / TAU;
                let distance = x.hypot(y);
                let along = if *is_upper {
                    pole - distance
                } else {
                    pole + distance
                };
                turn_back([around, along], *turned)
            }
            _ => panic!("only patches have parameters"),
        }
    }

    /// The period of the coordinate around the pole of a patch.
    fn circumference(&self) -> f64 {
        match self {
            Chart::PatchPole { patch, turned, .. } => {
                patch.periods()[usize::from(*turned)].expect("the patch closes around its pole")
            }
            _ => TAU,
        }
    }

    /// The same chart in polar coordinates around a pole of its patch.
    ///
    /// `upwards` tells on which side the pole lies if there are two. Returns
    /// `None` if there is none.
    pub fn around_pole(&self, upwards: bool) -> Option<Self> {
        let Chart::Patch { patch, turned } = self else {
            return None;
        };
        patch.periods()[usize::from(*turned)]?;
        let [low, high] = if *turned {
            // The second coordinate is the negative first parameter.
            let [low, high] = patch.poles(0);
            [high.map(|x| -x), low.map(|x| -x)]
        } else {
            patch.poles(1)
        };
        let (pole, is_upper) = match (low, high) {
            (Some(low), Some(high)) if upwards => (high.max(low), true),
            (Some(low), _) => (low, false),
            (None, Some(high)) => (high, true),
            (None, None) => return None,
        };
        Some(Chart::PatchPole {
            patch: Arc::clone(patch),
            turned: *turned,
            pole,
            is_upper,
        })
    }
}

/// Rotates coordinates by a quarter turn, so that they change their roles.
fn turn([u, v]: [f64; 2], turned: bool) -> [f64; 2] {
    if turned { [v, -u] } else { [u, v] }
}

fn turn_back([u, v]: [f64; 2], turned: bool) -> [f64; 2] {
    if turned { [-v, u] } else { [u, v] }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vector::{distance, dot, norm, sub};

    #[test]
    fn charts_are_inverted_and_preserve_angles() {
        let frame = Frame::new([1.0, 2.0, 3.0], [1.0, 1.0, 0.2], Some([0.0, 1.0, 0.0])).unwrap();
        let cone = Cone {
            frame,
            radius: 0.7,
            half_angle: 0.6,
        };
        let torus = |around_tube| Chart::Torus {
            frame,
            major: 2.0,
            minor: 1.2,
            around_tube,
        };
        for chart in &[
            Chart::Plane(frame),
            Chart::Cylinder { frame, radius: 2.0 },
            Chart::Cone(cone),
            Chart::ConeTip {
                cone,
                reference: 0.5,
            },
            Chart::Sphere { frame, radius: 1.5 },
            torus(false),
            torus(true),
        ] {
            for position in [[1.3, -0.4], [0.2, 0.9], [-1.1, 0.3]] {
                let point = chart.point(position);
                let back = chart.coordinates(point);
                assert!(
                    distance(chart.point(back), point) < 1e-12,
                    "{chart:?} {back:?}"
                );
                let near = chart.coordinates_near(point, position);
                assert!((0..2).all(|i| (near[i] - position[i]).abs() < 1e-12));
                let step = 1e-5;
                let [a, b] = [[step, 0.0], [0.0, step]].map(|s| {
                    let moved = chart.point([position[0] + s[0], position[1] + s[1]]);
                    let back = chart.point([position[0] - s[0], position[1] - s[1]]);
                    sub(moved, back).map(|x| x / (2.0 * step))
                });
                let [scale, _, _] = chart.metric(position);
                assert!((norm(a) / scale - 1.0).abs() < 1e-7, "{chart:?}");
                assert!((norm(b) / scale - 1.0).abs() < 1e-7, "{chart:?}");
                assert!(dot(a, b).abs() < 1e-7 * scale * scale, "{chart:?}");
            }
        }
    }

    #[test]
    fn coordinates_repeat_after_a_period() {
        let frame = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        for around_tube in [false, true] {
            let chart = Chart::Torus {
                frame,
                major: 3.0,
                minor: 1.0,
                around_tube,
            };
            let [Some(first), Some(second)] = chart.periods() else {
                panic!("a torus is closed in both directions");
            };
            let start = chart.point([0.3, 0.4]);
            for moved in [[0.3 + first, 0.4], [0.3, 0.4 + second]] {
                assert!(distance(chart.point(moved), start) < 1e-12);
            }
        }
    }
}
