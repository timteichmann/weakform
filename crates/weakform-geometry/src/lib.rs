//! Solids described by their bounding faces, edges and vertices.

mod chart;
pub mod hash;
mod patch;
mod placement;
mod repair;
mod sketch;
mod spline;
pub mod vector;

pub use chart::{Chart, Cone};
pub use patch::{Patch, Shape};
pub use repair::Repairs;
pub use sketch::Sketch;
pub use spline::{SplineCurve, SplineSurface, SurfacePoint};

use std::sync::Arc;

use vector::{Point, add, cross, dot, norm, scale, sub, unit};

/// A right-handed orthonormal coordinate system.
#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub origin: Point,
    pub x: Point,
    pub y: Point,
    pub z: Point,
}

impl Frame {
    /// Creates a frame from its z axis and an approximate x axis.
    ///
    /// Without a usable x axis an arbitrary perpendicular one is chosen.
    /// Returns `None` if the z axis has no direction.
    pub fn new(origin: Point, z: Point, x: Option<Point>) -> Option<Self> {
        let z = unit(z)?;
        let reject = |v: Point| sub(v, scale(z, dot(v, z)));
        let x = x
            .and_then(unit)
            .map(reject)
            .filter(|&v| norm(v) > 1e-9)
            .or_else(|| {
                let smallest = (0..3).min_by(|&a, &b| z[a].abs().total_cmp(&z[b].abs()))?;
                let mut axis = [0.0; 3];
                axis[smallest] = 1.0;
                Some(reject(axis))
            })
            .and_then(unit)?;
        Some(Frame {
            origin,
            x,
            y: cross(z, x),
            z,
        })
    }

    /// Coordinates of a point in this frame.
    pub fn local(&self, point: Point) -> Point {
        let offset = sub(point, self.origin);
        [
            dot(offset, self.x),
            dot(offset, self.y),
            dot(offset, self.z),
        ]
    }

    pub fn global(&self, point: Point) -> Point {
        add(self.origin, self.direction(point))
    }
}

/// An infinite or closed surface that carries faces.
///
/// Surfaces of revolution are given by a frame whose z axis is their axis. Their
/// normal points away from it, and that of a torus away from the inside of the tube.
#[derive(Clone, Debug)]
pub enum Surface {
    /// The xy plane of the frame, with the z axis as its normal.
    Plane(Frame),
    Cylinder {
        frame: Frame,
        radius: f64,
    },
    Cone(Cone),
    Sphere {
        frame: Frame,
        radius: f64,
    },
    Torus {
        frame: Frame,
        /// Distance of the center of the tube from the axis.
        major: f64,
        /// Radius of the tube, which must be smaller.
        minor: f64,
    },
    /// A surface of general shape.
    Patch(Arc<Patch>),
}

impl Surface {
    pub fn kind(&self) -> &'static str {
        match self {
            Surface::Plane(_) => "plane",
            Surface::Cylinder { .. } => "cylinder",
            Surface::Cone(_) => "cone",
            Surface::Sphere { .. } => "sphere",
            Surface::Torus { .. } => "torus",
            Surface::Patch(patch) => match patch.shape() {
                Shape::Spline(_) => "spline",
                Shape::Extrusion { .. } => "extrusion",
                Shape::Revolution { .. } => "revolution",
            },
        }
    }

    /// The closest point of the surface.
    pub fn project(&self, point: Point) -> Point {
        if let Surface::Sphere { frame, radius } = self {
            // No chart covers the whole sphere.
            let direction = unit(sub(point, frame.origin)).unwrap_or(frame.z);
            return add(frame.origin, scale(direction, *radius));
        }
        let chart = Chart::new(self);
        chart.point(chart.coordinates(point))
    }

    /// The distance from the surface, positive on the side to which the normal
    /// points, and the normal at the closest point.
    pub fn signed_distance(&self, point: Point) -> (f64, Point) {
        // The distance from the axis with the direction away from it.
        let radial = |frame: &Frame, x: f64, y: f64| {
            let distance = x.hypot(y);
            let direction = if distance > 0.0 {
                add(scale(frame.x, x / distance), scale(frame.y, y / distance))
            } else {
                frame.x
            };
            (distance, direction)
        };
        match self {
            Surface::Plane(frame) => (frame.local(point)[2], frame.z),
            Surface::Cylinder { frame, radius } => {
                let [x, y, _] = frame.local(point);
                let (distance, direction) = radial(frame, x, y);
                (distance - radius, direction)
            }
            Surface::Cone(cone) => {
                let [x, y, _] = cone.frame.local(point);
                let (distance, direction) = radial(&cone.frame, x, y);
                let (sin, cos) = cone.half_angle.sin_cos();
                let normal = sub(scale(direction, cos), scale(cone.frame.z, sin));
                ((distance - cone.radius_at(point)) * cos, normal)
            }
            Surface::Sphere { frame, radius } => {
                let offset = sub(point, frame.origin);
                (norm(offset) - radius, unit(offset).unwrap_or(frame.z))
            }
            Surface::Torus {
                frame,
                major,
                minor,
            } => {
                let [x, y, z] = frame.local(point);
                let (distance, direction) = radial(frame, x, y);
                let offset = add(scale(direction, distance - major), scale(frame.z, z));
                (norm(offset) - minor, unit(offset).unwrap_or(direction))
            }
            Surface::Patch(patch) => {
                let position = patch.project(point, None);
                let offset = sub(point, patch.at(position).point);
                let normal = patch
                    .normal(position)
                    .or_else(|| unit(offset))
                    .unwrap_or([0.0, 0.0, 1.0]);
                (norm(offset).copysign(dot(offset, normal)), normal)
            }
        }
    }

    /// The smallest radius of curvature at a point, if the surface is curved.
    pub fn curvature_radius(&self, point: Point) -> Option<f64> {
        match self {
            Surface::Plane(_) => None,
            Surface::Cylinder { radius, .. } | Surface::Sphere { radius, .. } => Some(*radius),
            Surface::Cone(cone) => Some(cone.radius_at(point).max(0.0) / cone.half_angle.cos()),
            Surface::Torus {
                frame,
                major,
                minor,
            } => {
                let [x, y, _] = frame.local(point);
                let distance = x.hypot(y);
                // The radius of curvature in the direction around the axis.
                let around = distance * minor / (distance - major).abs();
                Some(around.min(*minor))
            }
            Surface::Patch(patch) => Some(patch.at(patch.project(point, None)).curvature_radius()),
        }
    }
}

/// A curve segment with a parameter from 0 at its start to 1 at its end.
#[derive(Clone, Debug)]
pub enum Curve {
    Line {
        start: Point,
        end: Point,
    },
    /// The points `center + cos(a) x + sin(a) y`, which form an ellipse.
    Arc {
        center: Point,
        x: Point,
        y: Point,
        start_angle: f64,
        sweep: f64,
    },
    /// A straight line in the chart of a surface.
    OnSurface {
        chart: Chart,
        start: [f64; 2],
        end: [f64; 2],
    },
    /// A part of a spline between two parameters.
    Spline {
        curve: Arc<SplineCurve>,
        start: f64,
        end: f64,
    },
}

impl Curve {
    pub fn point(&self, t: f64) -> Point {
        match self {
            Curve::Line { start, end } => add(scale(*start, 1.0 - t), scale(*end, t)),
            Curve::Arc {
                center,
                x,
                y,
                start_angle,
                sweep,
            } => {
                let (sin, cos) = (start_angle + t * sweep).sin_cos();
                add(*center, add(scale(*x, cos), scale(*y, sin)))
            }
            Curve::Spline { curve, start, end } => curve.point(start * (1.0 - t) + end * t),
            Curve::OnSurface { chart, start, end } => {
                chart.point([0, 1].map(|i| start[i] * (1.0 - t) + end[i] * t))
            }
        }
    }

    /// Arc length, accurate to a small fraction for curved lines.
    pub fn length(&self) -> f64 {
        const STEPS: usize = 64;
        match self {
            Curve::Line { start, end } => norm(sub(*end, *start)),
            _ => (0..STEPS)
                .map(|i| {
                    let [a, b] = [i, i + 1].map(|i| self.point(i as f64 / STEPS as f64));
                    norm(sub(b, a))
                })
                .sum(),
        }
    }

    /// The point with its first two derivatives.
    ///
    /// Derivatives of curves on surfaces are approximate.
    pub fn evaluate(&self, t: f64) -> [Point; 3] {
        match self {
            Curve::Line { start, end } => [self.point(t), sub(*end, *start), [0.0; 3]],
            Curve::Arc {
                center,
                x,
                y,
                start_angle,
                sweep,
            } => {
                let (sin, cos) = (start_angle + t * sweep).sin_cos();
                let offset = add(scale(*x, cos), scale(*y, sin));
                let turned = add(scale(*x, -sin), scale(*y, cos));
                [
                    add(*center, offset),
                    scale(turned, *sweep),
                    scale(offset, -sweep * sweep),
                ]
            }
            Curve::Spline { curve, start, end } => {
                let factor = end - start;
                let [point, first, second] = curve.evaluate(start * (1.0 - t) + end * t);
                [point, scale(first, factor), scale(second, factor * factor)]
            }
            Curve::OnSurface { .. } => {
                const STEP: f64 = 1e-4;
                let [a, b, c] = [t - STEP, t, t + STEP].map(|t| self.point(t));
                let bend = add(sub(a, b), sub(c, b));
                [
                    b,
                    scale(sub(c, a), 0.5 / STEP),
                    scale(bend, 1.0 / (STEP * STEP)),
                ]
            }
        }
    }

    /// The radius of curvature, which is infinite where the curve is straight.
    pub fn curvature_radius(&self, t: f64) -> f64 {
        let [_, first, second] = self.evaluate(t);
        norm(first).powi(3) / norm(cross(first, second))
    }
}

#[derive(Clone, Debug)]
pub struct Edge {
    pub curve: Curve,
    /// Indices of the start and end vertex; equal for closed edges.
    pub vertices: [usize; 2],
    /// Length of mesh edges here if it is smaller than elsewhere.
    pub mesh_size: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
pub struct EdgeUse {
    pub edge: usize,
    /// Whether the edge is traversed from its end to its start.
    pub reversed: bool,
}

#[derive(Clone, Debug)]
pub struct Face {
    pub name: String,
    pub surface: Surface,
    /// Closed boundary loops, or none if the face is a closed surface.
    ///
    /// On spheres and tori they must run counterclockwise around the face as
    /// seen from the tip of the normal of the surface, because a loop alone does
    /// not tell its two sides apart. Elsewhere their direction does not matter.
    pub loops: Vec<Vec<EdgeUse>>,
    /// Largest elements on the face, if they should be smaller than elsewhere.
    pub mesh_size: Option<f64>,
}

/// One of several bodies, given by the indices of all faces around it.
#[derive(Clone, Debug)]
pub struct Body {
    pub name: String,
    pub faces: Vec<usize>,
}

/// One or more bodies; within each body every edge is used exactly twice.
#[derive(Clone, Debug, Default)]
pub struct Solid {
    pub vertices: Vec<Point>,
    pub edges: Vec<Edge>,
    pub faces: Vec<Face>,
    /// The bodies of an assembly, which have separate faces even where they
    /// touch. Without any, all faces belong to a single body.
    pub bodies: Vec<Body>,
}

impl Solid {
    /// Approximate length of the diagonal of the bounding box.
    pub fn diagonal(&self) -> f64 {
        // Vertices alone do not suffice: a disc may have a single one per circle.
        let points: Vec<Point> = self
            .edges
            .iter()
            .flat_map(|edge| (0..=8).map(|i| edge.curve.point(f64::from(i) / 8.0)))
            .chain(self.faces.iter().flat_map(|face| {
                // Closed surfaces have no edges.
                let (frame, x, z) = match &face.surface {
                    Surface::Sphere { frame, radius } => (frame, *radius, *radius),
                    Surface::Torus {
                        frame,
                        major,
                        minor,
                    } => (frame, major + minor, *minor),
                    Surface::Patch(patch) if face.loops.is_empty() => {
                        return patch.samples().collect();
                    }
                    _ => return Vec::new(),
                };
                if !face.loops.is_empty() {
                    return Vec::new();
                }
                let corners = [-1.0, 1.0].map(|s| {
                    [[s * x, 0.0, 0.0], [0.0, s * x, 0.0], [0.0, 0.0, s * z]]
                        .map(|p| frame.global(p))
                });
                corners.concat()
            }))
            .collect();
        norm(std::array::from_fn(|axis| {
            let values = points.iter().map(|p| p[axis]);
            values.clone().fold(f64::NEG_INFINITY, f64::max) - values.fold(f64::INFINITY, f64::min)
        }))
    }

    /// Checks that loops are closed and that faces form a watertight boundary.
    pub fn validate(&self) -> Result<(), String> {
        if self.faces.is_empty() {
            return Err("solid without faces".to_owned());
        }
        if self.bodies.is_empty() {
            return self.validate_body(self.faces.iter());
        }
        let mut owned = vec![false; self.faces.len()];
        for body in &self.bodies {
            for &face in &body.faces {
                if std::mem::replace(&mut owned[face], true) {
                    let name = &self.faces[face].name;
                    return Err(format!("{name} in two bodies"));
                }
            }
            self.validate_body(body.faces.iter().map(|&face| &self.faces[face]))
                .map_err(|message| format!("{}: {message}", body.name))?;
        }
        match owned.iter().position(|&owned| !owned) {
            Some(face) => Err(format!("{} not in any body", self.faces[face].name)),
            None => Ok(()),
        }
    }

    fn validate_body<'a>(&self, faces: impl Iterator<Item = &'a Face>) -> Result<(), String> {
        let mut uses = vec![0; self.edges.len()];
        for face in faces {
            for boundary in &face.loops {
                if boundary.is_empty() {
                    return Err(format!("empty boundary loop in {}", face.name));
                }
                for (index, current) in boundary.iter().enumerate() {
                    uses[current.edge] += 1;
                    let next = boundary[(index + 1) % boundary.len()];
                    if self.end(*current, 1) != self.end(next, 0) {
                        return Err(format!("gap in boundary loop of {}", face.name));
                    }
                }
            }
        }
        let Some(edge) = uses.iter().position(|&count| count != 0 && count != 2) else {
            return Ok(());
        };
        let count = uses[edge];
        let [x, y, z] = self.edges[edge].curve.point(0.5);
        let place = format!("at edge near {x:.4}, {y:.4}, {z:.4}");
        Err(if count % 2 == 0 {
            format!("zero thickness {place}: parts touch only along edge")
        } else {
            format!("boundary not watertight {place}: used {count} times instead of 2")
        })
    }

    fn end(&self, edge_use: EdgeUse, side: usize) -> usize {
        let side = if edge_use.reversed { 1 - side } else { side };
        self.edges[edge_use.edge].vertices[side]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diagonal_includes_curved_edges() {
        let circle = Curve::Arc {
            center: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            start_angle: 0.0,
            sweep: std::f64::consts::TAU,
        };
        let solid = Solid {
            vertices: vec![[1.0, 0.0, 0.0]],
            edges: vec![Edge {
                curve: circle,
                vertices: [0, 0],
                mesh_size: None,
            }],
            faces: Vec::new(),
            bodies: Vec::new(),
        };
        assert!((solid.diagonal() - 8.0_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn distances_agree_with_the_closest_point() {
        let frame = Frame::new([1.0, 2.0, 3.0], [1.0, 1.0, 0.2], None).unwrap();
        let place = Frame::rotation([1.0, 2.0, -1.0], 0.7).unwrap();
        let curve = Curve::Arc {
            center: [0.0, 0.0, 1.0],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 2.0, 0.0],
            start_angle: 0.0,
            sweep: 1.0,
        };
        let shape = Shape::Extrusion {
            curve,
            direction: [0.1, 0.0, 1.0],
        };
        for surface in [
            Surface::Plane(frame),
            Surface::Cylinder { frame, radius: 2.0 },
            Surface::Sphere { frame, radius: 1.5 },
            Surface::Torus {
                frame,
                major: 2.0,
                minor: 0.5,
            },
            Surface::Cone(Cone {
                frame,
                radius: 2.0,
                half_angle: 0.4,
            }),
            Surface::Patch(Arc::new(Patch::new(shape, 3.0).unwrap())),
        ] {
            let point = [0.8, 1.1, 0.9];
            let (distance, normal) = surface.signed_distance(point);
            let foot = sub(point, scale(normal, distance));
            assert!(norm(sub(surface.project(foot), foot)) < 1e-12);
            assert!(norm(sub(surface.project(point), foot)) < 1e-12);
            let (moved, turned) = surface.placed(&place).signed_distance(place.global(point));
            assert!((moved - distance).abs() < 1e-12);
            assert!(norm(sub(turned, place.direction(normal))) < 1e-12);
        }
    }

    #[test]
    fn frame_without_x_axis_is_orthonormal() {
        let frame = Frame::new([0.0; 3], [0.0, 0.0, -5.0], None).unwrap();
        assert!((dot(cross(frame.x, frame.y), frame.z) - 1.0).abs() < 1e-14);
        assert!(Frame::new([0.0; 3], [0.0; 3], None).is_none());
    }
}
