//! Moves and turns shapes.

use std::sync::Arc;

use crate::vector::{Point, add, scale, sub};
use crate::{Chart, Cone, Curve, Frame, Patch, Shape, Solid, SplineCurve, SplineSurface, Surface};

impl Frame {
    /// The frame that does not change anything.
    pub fn identity() -> Self {
        Frame {
            origin: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        }
    }

    /// A turn by an angle around an axis through the origin of the coordinates.
    ///
    /// Returns `None` if the axis has no direction.
    pub fn rotation(axis: Point, angle: f64) -> Option<Self> {
        let around = Frame::new([0.0; 3], axis, None)?;
        let (sin, cos) = angle.sin_cos();
        let turn = |point: Point| {
            let [x, y, z] = around.local(point);
            around.global([x * cos - y * sin, x * sin + y * cos, z])
        };
        let identity = Frame::identity();
        Some(Frame {
            origin: [0.0; 3],
            x: turn(identity.x),
            y: turn(identity.y),
            z: turn(identity.z),
        })
    }

    /// A direction given by its components in this frame.
    pub fn direction(&self, direction: Point) -> Point {
        sub(self.global(direction), self.origin)
    }

    /// The place of something within this frame.
    pub fn place(&self, inner: &Frame) -> Frame {
        Frame {
            origin: self.global(inner.origin),
            x: self.turn(inner.x),
            y: self.turn(inner.y),
            z: self.turn(inner.z),
        }
    }

    /// Like [`Frame::direction`], without rounding errors from the origin.
    fn turn(&self, [x, y, z]: Point) -> Point {
        add(add(scale(self.x, x), scale(self.y, y)), scale(self.z, z))
    }
}

impl Chart {
    fn placed(&self, place: &Frame) -> Self {
        let mut chart = self.clone();
        match &mut chart {
            Chart::Plane(frame)
            | Chart::Cylinder { frame, .. }
            | Chart::Sphere { frame, .. }
            | Chart::Torus { frame, .. } => *frame = place.place(frame),
            Chart::Cone(cone) | Chart::ConeTip { cone, .. } => {
                cone.frame = place.place(&cone.frame);
            }
            Chart::Patch { patch, .. }
            | Chart::PatchPole { patch, .. }
            | Chart::PatchBall { patch, .. } => {
                *patch = Arc::new(patch.placed(place));
            }
        }
        chart
    }
}

impl Curve {
    /// The curve after its coordinates are taken as those within a frame.
    pub fn placed(&self, place: &Frame) -> Self {
        match self {
            Curve::Line { start, end } => Curve::Line {
                start: place.global(*start),
                end: place.global(*end),
            },
            Curve::Arc {
                center,
                x,
                y,
                start_angle,
                sweep,
            } => Curve::Arc {
                center: place.global(*center),
                x: place.turn(*x),
                y: place.turn(*y),
                start_angle: *start_angle,
                sweep: *sweep,
            },
            Curve::OnSurface { chart, start, end } => Curve::OnSurface {
                chart: chart.placed(place),
                start: *start,
                end: *end,
            },
            Curve::Spline { curve, start, end } => Curve::Spline {
                curve: Arc::new(SplineCurve::placed(curve, place)),
                start: *start,
                end: *end,
            },
        }
    }
}

impl Shape {
    pub(crate) fn placed(&self, place: &Frame) -> Self {
        match self {
            Shape::Spline(surface) => Shape::Spline(SplineSurface::placed(surface, place)),
            Shape::Extrusion { curve, direction } => Shape::Extrusion {
                curve: curve.placed(place),
                direction: place.turn(*direction),
            },
            Shape::Revolution { curve, frame } => Shape::Revolution {
                curve: curve.placed(place),
                frame: place.place(frame),
            },
        }
    }
}

impl Surface {
    /// The surface after its coordinates are taken as those within a frame.
    pub fn placed(&self, place: &Frame) -> Self {
        match self {
            Surface::Plane(frame) => Surface::Plane(place.place(frame)),
            Surface::Cylinder { frame, radius } => Surface::Cylinder {
                frame: place.place(frame),
                radius: *radius,
            },
            Surface::Cone(cone) => Surface::Cone(Cone {
                frame: place.place(&cone.frame),
                ..*cone
            }),
            Surface::Sphere { frame, radius } => Surface::Sphere {
                frame: place.place(frame),
                radius: *radius,
            },
            Surface::Torus {
                frame,
                major,
                minor,
            } => Surface::Torus {
                frame: place.place(frame),
                major: *major,
                minor: *minor,
            },
            Surface::Patch(patch) => Surface::Patch(Arc::new(Patch::placed(patch, place))),
        }
    }
}

impl Solid {
    /// The solid after its coordinates are taken as those within a frame.
    pub fn placed(&self, place: &Frame) -> Self {
        let mut solid = self.clone();
        for vertex in &mut solid.vertices {
            *vertex = place.global(*vertex);
        }
        for edge in &mut solid.edges {
            edge.curve = edge.curve.placed(place);
        }
        for face in &mut solid.faces {
            face.surface = face.surface.placed(place);
        }
        solid
    }
}
