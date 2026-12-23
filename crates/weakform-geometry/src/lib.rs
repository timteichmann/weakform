//! Solids described by their bounding faces, edges and vertices.

mod sketch;
pub mod vector;

pub use sketch::Sketch;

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

    pub fn global(&self, [x, y, z]: Point) -> Point {
        let in_plane = add(scale(self.x, x), scale(self.y, y));
        add(self.origin, add(in_plane, scale(self.z, z)))
    }
}

/// A surface with a chart: plane coordinates that preserve lengths and angles.
#[derive(Clone, Copy, Debug)]
pub enum Surface {
    /// The xy plane of the frame.
    Plane(Frame),
    /// A cylinder around the z axis of the frame.
    Cylinder { frame: Frame, radius: f64 },
}

impl Surface {
    pub fn kind(&self) -> &'static str {
        match self {
            Surface::Plane(_) => "plane",
            Surface::Cylinder { .. } => "cylinder",
        }
    }

    /// The point with the given chart coordinates.
    pub fn point(&self, [u, v]: [f64; 2]) -> Point {
        match self {
            Surface::Plane(frame) => frame.global([u, v, 0.0]),
            Surface::Cylinder { frame, radius } => {
                let (sin, cos) = (u / radius).sin_cos();
                frame.global([radius * cos, radius * sin, v])
            }
        }
    }

    /// Chart coordinates of the closest point of the surface.
    pub fn chart(&self, point: Point) -> [f64; 2] {
        match self {
            Surface::Plane(frame) => {
                let [x, y, _] = frame.local(point);
                [x, y]
            }
            Surface::Cylinder { frame, radius } => {
                let [x, y, z] = frame.local(point);
                [radius * y.atan2(x), z]
            }
        }
    }

    /// Like [`Surface::chart`], choosing the periodic image closest to `near`.
    pub fn chart_near(&self, point: Point, near: [f64; 2]) -> [f64; 2] {
        let [u, v] = self.chart(point);
        match self.period() {
            Some(period) => [u + ((near[0] - u) / period).round() * period, v],
            None => [u, v],
        }
    }

    /// Distance after which the first chart coordinate repeats.
    pub fn period(&self) -> Option<f64> {
        match self {
            Surface::Plane(_) => None,
            Surface::Cylinder { radius, .. } => Some(std::f64::consts::TAU * radius),
        }
    }

    /// The smallest radius of curvature, if the surface is curved.
    pub fn curvature_radius(&self) -> Option<f64> {
        match self {
            Surface::Plane(_) => None,
            Surface::Cylinder { radius, .. } => Some(*radius),
        }
    }
}

/// A curve segment with a parameter from 0 at its start to 1 at its end.
#[derive(Clone, Copy, Debug)]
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
        surface: Surface,
        start: [f64; 2],
        end: [f64; 2],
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
            Curve::OnSurface {
                surface,
                start,
                end,
            } => surface.point([0, 1].map(|i| start[i] * (1.0 - t) + end[i] * t)),
        }
    }

    /// Arc length, accurate to a small fraction for strongly curved ellipses.
    pub fn length(&self) -> f64 {
        const STEPS: usize = 64;
        match self {
            Curve::Line { start, end } => norm(sub(*end, *start)),
            Curve::OnSurface { start, end, .. } => (end[0] - start[0]).hypot(end[1] - start[1]),
            Curve::Arc { .. } => (0..STEPS)
                .map(|i| {
                    let [a, b] = [i, i + 1].map(|i| self.point(i as f64 / STEPS as f64));
                    norm(sub(b, a))
                })
                .sum(),
        }
    }

    /// The smallest radius of curvature, if the curve is curved.
    pub fn curvature_radius(&self) -> Option<f64> {
        match self {
            Curve::Line { .. } => None,
            Curve::Arc { x, y, .. } => {
                let (a, b) = (norm(*x), norm(*y));
                Some(a.min(b).powi(2) / a.max(b))
            }
            Curve::OnSurface { surface, .. } => surface.curvature_radius(),
        }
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
    /// Closed boundary loops. Their orientation carries no meaning.
    pub loops: Vec<Vec<EdgeUse>>,
}

/// A connected solid; every edge is used exactly twice.
#[derive(Clone, Debug, Default)]
pub struct Solid {
    pub vertices: Vec<Point>,
    pub edges: Vec<Edge>,
    pub faces: Vec<Face>,
}

impl Solid {
    /// Approximate length of the diagonal of the bounding box.
    pub fn diagonal(&self) -> f64 {
        // Vertices alone do not suffice: a disc may have a single one per circle.
        let points: Vec<Point> = self
            .edges
            .iter()
            .flat_map(|edge| (0..=8).map(|i| edge.curve.point(f64::from(i) / 8.0)))
            .collect();
        norm(std::array::from_fn(|axis| {
            let values = points.iter().map(|p| p[axis]);
            values.clone().fold(f64::NEG_INFINITY, f64::max) - values.fold(f64::INFINITY, f64::min)
        }))
    }

    /// Checks that loops are closed and that faces form a watertight boundary.
    pub fn validate(&self) -> Result<(), String> {
        if self.faces.is_empty() {
            return Err("the solid has no faces".to_owned());
        }
        let mut uses = vec![0; self.edges.len()];
        for face in &self.faces {
            for boundary in &face.loops {
                if boundary.is_empty() {
                    return Err(format!("{} has an empty boundary loop", face.name));
                }
                for (index, current) in boundary.iter().enumerate() {
                    uses[current.edge] += 1;
                    let next = boundary[(index + 1) % boundary.len()];
                    if self.end(*current, 1) != self.end(next, 0) {
                        return Err(format!("{} has a boundary loop with a gap", face.name));
                    }
                }
            }
        }
        match uses.iter().find(|&&count| count != 2) {
            Some(count) => Err(format!(
                "the boundary is not watertight: an edge is used {count} times instead of twice"
            )),
            None => Ok(()),
        }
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
    fn charts_are_inverted_and_preserve_length() {
        let frame = Frame::new([1.0, 2.0, 3.0], [1.0, 1.0, 0.2], Some([0.0, 1.0, 0.0])).unwrap();
        for surface in [
            Surface::Plane(frame),
            Surface::Cylinder { frame, radius: 2.0 },
        ] {
            let chart = [1.3, -0.4];
            let back = surface.chart(surface.point(chart));
            assert!((0..2).all(|i| (back[i] - chart[i]).abs() < 1e-12));
            for step in [[1e-5, 0.0], [0.0, 1e-5]] {
                let moved = surface.point([chart[0] + step[0], chart[1] + step[1]]);
                let distance = norm(sub(moved, surface.point(chart)));
                assert!((distance - 1e-5).abs() < 1e-10);
            }
        }
    }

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
        };
        assert!((solid.diagonal() - 8.0_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn frame_without_x_axis_is_orthonormal() {
        let frame = Frame::new([0.0; 3], [0.0, 0.0, -5.0], None).unwrap();
        assert!((dot(cross(frame.x, frame.y), frame.z) - 1.0).abs() < 1e-14);
        assert!(Frame::new([0.0; 3], [0.0; 3], None).is_none());
    }
}
