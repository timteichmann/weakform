//! Simplification of the boundary of a solid before it is meshed.

use std::f64::consts::TAU;
use std::sync::Arc;

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{Point, dot, norm, scale};
use weakform_geometry::{Chart, Curve, Edge, EdgeUse, Frame, Patch, Solid, Surface};

use crate::intersect::{lies_on, pierce};
use crate::join::{join, same_closed_surface};
use crate::open::open;

/// A face, or a part of one or of several that touch.
#[derive(Clone, Debug)]
pub struct Part {
    /// Indices of the faces in the solid.
    pub faces: Vec<usize>,
    pub surface: Surface,
    pub loops: Vec<Vec<EdgeUse>>,
}

/// The boundary of a solid without edges that only cut a closed surface open.
pub struct Prepared {
    pub vertices: Vec<Point>,
    pub edges: Vec<Edge>,
    /// Index of each edge in the solid, if it is part of it.
    pub origins: Vec<Option<usize>>,
    pub parts: Vec<Part>,
}

/// Removes edges that a loop runs along in both directions.
///
/// What remains may be several loops, or none if the face is a closed surface.
fn remove_seams(edges: Vec<EdgeUse>) -> Vec<Vec<EdgeUse>> {
    let pair = (0..edges.len()).find_map(|i| {
        let partner =
            |j: &usize| edges[*j].edge == edges[i].edge && edges[*j].reversed != edges[i].reversed;
        (i + 1..edges.len()).find(partner).map(|j| (i, j))
    });
    let Some((i, j)) = pair else {
        return vec![edges];
    };
    let inner = edges[i + 1..j].to_vec();
    let outer = [&edges[..i], &edges[j + 1..]].concat();
    [inner, outer]
        .into_iter()
        .filter(|part| !part.is_empty())
        .flat_map(remove_seams)
        .collect()
}

/// Simplifies a solid and connects its bodies where they touch.
pub fn prepare(solid: &Solid) -> Result<Prepared, String> {
    let result = simplify(solid);
    let size = solid.diagonal();
    if solid.bodies.len() < 2 {
        return open(result, 1e-6 * size);
    }
    let mut body_of = vec![0; solid.faces.len()];
    for (index, body) in solid.bodies.iter().enumerate() {
        body.faces.iter().for_each(|&face| body_of[face] = index);
    }
    open(join(result, &body_of, size)?, 1e-6 * size)
}

/// The curve that divides a closed surface.
fn closed_curve(surface: &Surface) -> Option<Curve> {
    let circle = |center: Point, x: Point, y: Point| Curve::Arc {
        center,
        x,
        y,
        start_angle: 0.0,
        sweep: TAU,
    };
    match surface {
        // The equator, between two halves.
        Surface::Sphere { frame, radius } => Some(circle(
            frame.origin,
            scale(frame.x, *radius),
            scale(frame.y, *radius),
        )),
        Surface::Torus {
            frame,
            major,
            minor,
        } => Some(circle(
            frame.global([*major, 0.0, 0.0]),
            scale(frame.x, *minor),
            scale(frame.z, *minor),
        )),
        Surface::Patch(patch) => ring(patch),
        _ => None,
    }
}

/// The same closed surface in different positions, beginning with its own.
fn turned_surfaces(surface: &Surface) -> impl Iterator<Item = Surface> {
    let mut surfaces = vec![surface.clone()];
    let (Surface::Sphere { frame, .. } | Surface::Torus { frame, .. }) = surface else {
        return surfaces.into_iter();
    };
    for step in 1..6 {
        let mut turned = surface.clone();
        let axis = match turned {
            Surface::Torus { .. } => [0.0, 0.0, 1.0],
            _ => [1.0, 0.6, 0.3],
        };
        let turn = Frame::rotation(axis, 0.5 * f64::from(step));
        let place = turn.map_or(*frame, |turn| frame.place(&turn));
        if let Surface::Sphere { frame, .. } | Surface::Torus { frame, .. } = &mut turned {
            *frame = place;
        }
        surfaces.push(turned);
    }
    surfaces.into_iter()
}

/// Whether a circle runs along a surface somewhere, but not everywhere.
fn is_tangent(circle: &Curve, surface: &Surface) -> bool {
    let near = 1e-2 * circle.length() / TAU;
    if lies_on(circle, surface, 1e-6 * near) {
        return false;
    }
    let places = pierce(circle, surface, near).into_iter();
    places.map(|place| place.parameter).any(|t| {
        let [point, slope, _] = circle.evaluate(t);
        let normal = surface.signed_distance(point).1;
        dot(slope, normal).abs() < 0.1 * norm(slope)
    })
}

/// A curve around a surface that is closed on all sides.
fn ring(patch: &Arc<Patch>) -> Option<Curve> {
    let is_closed = |axis: usize| {
        let has_poles = patch.poles(axis).iter().all(Option::is_some);
        patch.periods()[axis].is_some() || has_poles
    };
    let around = (0..2).find(|&axis| patch.periods()[axis].is_some())?;
    if !is_closed(1 - around) {
        return None;
    }
    let limits = patch.limits();
    let ends = [0, 1].map(|end| {
        let mut position = limits.map(|[low, high]| (low + high) / 2.0);
        position[around] = limits[around][end];
        position
    });
    Some(Curve::OnSurface {
        chart: Chart::Patch {
            patch: Arc::clone(patch),
            turned: false,
        },
        start: ends[0],
        end: ends[1],
    })
}

pub(crate) fn simplify(solid: &Solid) -> Prepared {
    let mut result = Prepared {
        vertices: solid.vertices.clone(),
        edges: solid.edges.clone(),
        origins: (0..solid.edges.len()).map(Some).collect(),
        parts: Vec::new(),
    };
    for (index, face) in solid.faces.iter().enumerate() {
        let loops: Vec<_> = face.loops.iter().cloned().flat_map(remove_seams).collect();
        if loops.is_empty() {
            let others = solid
                .bodies
                .iter()
                .filter(|body| !body.faces.contains(&index));
            let others = others.flat_map(|body| &body.faces);
            let others = others.map(|&face| &solid.faces[face].surface).collect();
            result.add_closed(index, &face.surface, others);
        } else {
            result.parts.push(Part {
                faces: vec![index],
                surface: face.surface.clone(),
                loops,
            });
        }
    }
    result.remove_unused();
    result
}

impl Prepared {
    /// Divides a closed surface by an additional circle, which should not touch the others.
    fn add_closed(&mut self, face: usize, surface: &Surface, others: Vec<&Surface>) {
        // Touching surfaces are divided at the same place.
        let mut known = self.parts.iter().map(|part| &part.surface);
        let same = known
            .find(|known| same_closed_surface(known, surface))
            .cloned();
        let surface = same.unwrap_or_else(|| {
            let is_free = |turned: &Surface| {
                let circle = closed_curve(turned);
                circle.is_some_and(|circle| {
                    let others = others.iter();
                    let mut others = others.filter(|other| !same_closed_surface(other, surface));
                    !others.any(|other| is_tangent(&circle, other))
                })
            };
            let mut turned = turned_surfaces(surface);
            turned.find(is_free).unwrap_or_else(|| surface.clone())
        });
        let curve = closed_curve(&surface);
        let Some(curve) = curve else {
            // The mesher reports faces that have no boundary.
            self.parts.push(Part {
                faces: vec![face],
                surface,
                loops: Vec::new(),
            });
            return;
        };
        let is_ring = match &surface {
            Surface::Patch(patch) => !patch.periods().contains(&None),
            Surface::Torus { .. } => true,
            _ => false,
        };
        self.vertices.push(curve.point(0.0));
        let vertex = self.vertices.len() - 1;
        self.edges.push(Edge {
            curve,
            vertices: [vertex; 2],
            mesh_size: None,
        });
        self.origins.push(None);
        let [forward, backward] = [false, true].map(|reversed| {
            vec![EdgeUse {
                edge: self.edges.len() - 1,
                reversed,
            }]
        });
        let loops = if is_ring {
            vec![vec![forward, backward]]
        } else {
            vec![vec![forward], vec![backward]]
        };
        self.parts.extend(loops.into_iter().map(|loops| Part {
            faces: vec![face],
            surface: surface.clone(),
            loops,
        }));
    }

    pub(crate) fn remove_unused(&mut self) {
        let (mut edges, mut origins) = (Vec::new(), Vec::new());
        let mut edge_indices = HashMap::default();
        let uses = self.parts.iter_mut().flat_map(|part| &mut part.loops);
        for edge_use in uses.flatten() {
            edge_use.edge = *edge_indices.entry(edge_use.edge).or_insert_with(|| {
                edges.push(self.edges[edge_use.edge].clone());
                origins.push(self.origins[edge_use.edge]);
                edges.len() - 1
            });
        }
        let mut vertices = Vec::new();
        let mut vertex_indices = HashMap::default();
        for vertex in edges.iter_mut().flat_map(|edge| &mut edge.vertices) {
            *vertex = *vertex_indices.entry(*vertex).or_insert_with(|| {
                vertices.push(self.vertices[*vertex]);
                vertices.len() - 1
            });
        }
        self.edges = edges;
        self.origins = origins;
        self.vertices = vertices;
    }
}
