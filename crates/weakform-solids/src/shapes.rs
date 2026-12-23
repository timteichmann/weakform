//! Simple solids.

use std::f64::consts::TAU;

use weakform_geometry::vector::{Point, add, norm, scale};
use weakform_geometry::{Body, Cone, Curve, Edge, EdgeUse, Face, Frame, Solid, Surface};

fn single(name: &str, vertices: Vec<Point>, edges: Vec<Edge>, faces: Vec<Face>) -> Solid {
    let body = Body {
        name: name.to_owned(),
        faces: (0..faces.len()).collect(),
    };
    Solid {
        vertices,
        edges,
        faces,
        bodies: vec![body],
    }
}

fn edge(curve: Curve, vertices: [usize; 2]) -> Edge {
    Edge {
        curve,
        vertices,
        mesh_size: None,
    }
}

/// A box between two corners, with faces called `NAME_x_min`, `NAME_x_max`, ...
///
/// Returns `None` if it has no volume.
pub fn block(name: &str, low: Point, high: Point) -> Option<Solid> {
    if !(0..3).all(|i| low[i] < high[i]) {
        return None;
    }
    let corner = |index: usize| {
        std::array::from_fn(|axis| {
            if index >> axis & 1 == 0 {
                low[axis]
            } else {
                high[axis]
            }
        })
    };
    let vertices: Vec<Point> = (0..8).map(corner).collect();
    let mut edges = Vec::new();
    for axis in 0..3 {
        for start in (0..8).filter(|index| index >> axis & 1 == 0) {
            let ends = [start, start | 1 << axis];
            let [start, end] = ends.map(|vertex| vertices[vertex]);
            edges.push(edge(Curve::Line { start, end }, ends));
        }
    }
    let mut faces = Vec::new();
    for axis in 0..3 {
        for side in 0..2 {
            let (first, second) = ((axis + 1) % 3, (axis + 2) % 3);
            let base = side << axis;
            let path = [
                base,
                base | 1 << first,
                base | 1 << first | 1 << second,
                base | 1 << second,
            ];
            let uses = (0..4).map(|i| {
                let ends = [path[i], path[(i + 1) % 4]];
                let find =
                    |edge: &Edge| edge.vertices == ends || edge.vertices == [ends[1], ends[0]];
                let edge = edges.iter().position(find).expect("corners are connected");
                EdgeUse {
                    edge,
                    reversed: edges[edge].vertices != ends,
                }
            });
            let mut normal = [0.0; 3];
            normal[axis] = if side == 0 { -1.0 } else { 1.0 };
            let frame = Frame::new(vertices[base], normal, None)?;
            let end = ["min", "max"][side];
            faces.push(Face {
                name: format!("{name}_{}_{end}", ["x", "y", "z"][axis]),
                surface: Surface::Plane(frame),
                loops: vec![uses.collect()],
                mesh_size: None,
            });
        }
    }
    Some(single(name, vertices, edges, faces))
}

/// A cylinder that extends from the center of its bottom along a vector.
///
/// Its faces are called `NAME_bottom`, `NAME_top` and `NAME_side`. Returns `None` if it
/// has no volume.
pub fn cylinder(name: &str, base: Point, axis: Point, radius: f64) -> Option<Solid> {
    cone(name, base, axis, [radius; 2])
}

/// Like [`cylinder`], but with different radii at the bottom and at the top.
pub fn cone(name: &str, base: Point, axis: Point, radii: [f64; 2]) -> Option<Solid> {
    let is_valid = radii.iter().all(|&r| r >= 0.0 && r.is_finite()) && radii != [0.0; 2];
    let height = norm(axis);
    if !is_valid || !height.is_finite() {
        return None;
    }
    let frame = Frame::new(base, axis, None)?;
    let top = add(base, axis);
    let (mut vertices, mut edges, mut faces) = (Vec::new(), Vec::new(), Vec::new());
    let mut rings = Vec::new();
    for (index, (center, radius)) in [base, top].into_iter().zip(radii).enumerate() {
        if radius == 0.0 {
            continue;
        }
        let x = scale(frame.x, radius);
        vertices.push(add(center, x));
        let circle = Curve::Arc {
            center,
            x,
            y: scale(frame.y, radius),
            start_angle: 0.0,
            sweep: TAU,
        };
        edges.push(edge(circle, [vertices.len() - 1; 2]));
        let normal = scale(frame.z, if index == 0 { -1.0 } else { 1.0 });
        rings.push(vec![EdgeUse {
            edge: edges.len() - 1,
            reversed: index == 1,
        }]);
        faces.push(Face {
            name: format!("{name}_{}", ["bottom", "top"][index]),
            surface: Surface::Plane(Frame::new(center, normal, None)?),
            loops: vec![vec![EdgeUse {
                edge: edges.len() - 1,
                reversed: index == 0,
            }]],
            mesh_size: None,
        });
    }
    let [low, high] = radii;
    let surface = if low == high {
        Surface::Cylinder { frame, radius: low }
    } else {
        // The radius has to grow along the axis.
        let (center, axis) = if high > low {
            (base, axis)
        } else {
            (top, scale(axis, -1.0))
        };
        Surface::Cone(Cone {
            frame: Frame::new(center, axis, Some(frame.x))?,
            radius: low.min(high),
            half_angle: ((high - low).abs() / height).atan(),
        })
    };
    faces.push(Face {
        name: format!("{name}_side"),
        surface,
        loops: rings,
        mesh_size: None,
    });
    Some(single(name, vertices, edges, faces))
}

/// A ball with a single face called `NAME_surface`.
///
/// Returns `None` if it has no volume.
pub fn sphere(name: &str, center: Point, radius: f64) -> Option<Solid> {
    let frame = Frame::new(center, [0.0, 0.0, 1.0], None)?;
    let surface = Surface::Sphere { frame, radius };
    (radius > 0.0 && radius.is_finite()).then(|| closed(name, surface))
}

/// A ring around an axis, given by the distance of the center of its tube from the axis
/// and by the radius of the tube. It has a single face called `NAME_surface`.
///
/// Returns `None` if the tube reaches the axis or if there is no volume.
pub fn torus(name: &str, center: Point, axis: Point, major: f64, minor: f64) -> Option<Solid> {
    let frame = Frame::new(center, axis, None)?;
    let surface = Surface::Torus {
        frame,
        major,
        minor,
    };
    (minor > 0.0 && minor < major && major.is_finite()).then(|| closed(name, surface))
}

fn closed(name: &str, surface: Surface) -> Solid {
    let face = Face {
        name: format!("{name}_surface"),
        surface,
        loops: Vec::new(),
        mesh_size: None,
    };
    single(name, Vec::new(), Vec::new(), vec![face])
}
