//! Connects the bodies of an assembly where they touch.
//!
//! Faces of different bodies on the same surface are divided along the edges of
//! each other, so that the common area becomes a part that belongs to both.

use std::collections::BTreeSet;

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale};
use weakform_geometry::{Edge, EdgeUse, Surface};

use crate::curves::{Bounds, closest, crossings, samples};
use crate::prepare::{Part, Prepared};
use crate::region::{Region, divide};

/// The faces of several bodies while they are connected.
pub(crate) struct Joiner {
    pub vertices: Vec<Point>,
    pub edges: Vec<Edge>,
    pub origins: Vec<Option<usize>>,
    pub parts: Vec<Part>,
    /// Edges inside of each part that divide it.
    pub inner: Vec<BTreeSet<usize>>,
    /// Points closer than this are the same.
    pub tolerance: f64,
}

/// Divides faces of different bodies that touch, and merges what they share.
///
/// `body_of` tells the body of each face of the solid.
pub(crate) fn join(prepared: Prepared, body_of: &[usize], size: f64) -> Result<Prepared, String> {
    let joiner = Joiner::new(prepared, body_of, 1e-6 * size);
    Ok(joiner.divide(body_of, false)?.0)
}

impl Joiner {
    pub fn unconnected(prepared: Prepared, tolerance: f64) -> Self {
        Joiner {
            vertices: prepared.vertices,
            edges: prepared.edges,
            origins: prepared.origins,
            inner: vec![BTreeSet::new(); prepared.parts.len()],
            parts: prepared.parts,
            tolerance,
        }
    }

    /// Makes bodies share the vertices and edges in which they touch.
    pub fn new(prepared: Prepared, body_of: &[usize], tolerance: f64) -> Self {
        let mut joiner = Joiner::unconnected(prepared, tolerance);
        joiner.merge_vertices();
        joiner.connect_edges();
        let splits = joiner.crossing_edges(body_of);
        joiner.split_edges(splits);
        joiner.merge_edges();
        joiner.merge_equal_parts(body_of);
        joiner.inner = vec![BTreeSet::new(); joiner.parts.len()];
        joiner
    }

    /// Divides edges at vertices that lie on them, and merges equal ones.
    pub fn connect_edges(&mut self) {
        let splits = self.vertices_on_edges();
        self.split_edges(splits);
        self.merge_edges();
    }

    /// Merges equal vertices. None are left over, as new curves end at any vertex.
    fn merge_vertices(&mut self) {
        let mut merged: Vec<Point> = Vec::new();
        let mut places = Vec::new();
        for &point in &self.vertices {
            let same = |&other: &Point| distance(other, point) <= self.tolerance;
            places.push(merged.iter().position(same).unwrap_or_else(|| {
                merged.push(point);
                merged.len() - 1
            }));
        }
        self.vertices = merged;
        for vertex in self.edges.iter_mut().flat_map(|edge| &mut edge.vertices) {
            *vertex = places[*vertex];
        }
        self.remove_short_edges();
    }

    /// Removes edges that are too short to have two different ends.
    fn remove_short_edges(&mut self) {
        let is_short = |edge: &Edge| {
            edge.vertices[0] == edge.vertices[1] && edge.curve.length() <= 10.0 * self.tolerance
        };
        let is_short: Vec<bool> = self.edges.iter().map(is_short).collect();
        if !is_short.contains(&true) {
            return;
        }
        self.parts.retain_mut(|part| {
            // Without a boundary, it would be a closed surface.
            let was_closed = part.loops.is_empty();
            for boundary in &mut part.loops {
                boundary.retain(|edge| !is_short[edge.edge]);
            }
            part.loops.retain(|boundary| !boundary.is_empty());
            was_closed || !part.loops.is_empty()
        });
    }

    /// Vertices that lie inside of edges, with their parameters, for each edge.
    fn vertices_on_edges(&self) -> Vec<Vec<(f64, usize)>> {
        let used: BTreeSet<usize> = self.edges.iter().flat_map(|edge| edge.vertices).collect();
        let find = |edge: &Edge| {
            let bounds = Bounds::of_curve(&edge.curve, self.tolerance);
            let inside =
                |&v: &usize| !edge.vertices.contains(&v) && bounds.contains(self.vertices[v]);
            let candidates = used.iter().copied().filter(inside);
            candidates
                .filter_map(|v| {
                    let (t, gap) = closest(&edge.curve, self.vertices[v]);
                    (gap <= self.tolerance && t > 0.0 && t < 1.0).then_some((t, v))
                })
                .collect()
        };
        self.edges.iter().map(find).collect()
    }

    /// Points where edges of different bodies cross, with parameters, for each edge.
    fn crossing_edges(&mut self, body_of: &[usize]) -> Vec<Vec<(f64, usize)>> {
        let mut bodies: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); self.edges.len()];
        for part in &self.parts {
            for edge in part.loops.iter().flatten() {
                bodies[edge.edge].extend(part.faces.iter().map(|&face| body_of[face]));
            }
        }
        let curve_bounds = |edge: &Edge| Bounds::of_curve(&edge.curve, self.tolerance);
        let bounds: Vec<Bounds> = self.edges.iter().map(curve_bounds).collect();
        let mut splits = vec![Vec::new(); self.edges.len()];
        for a in 0..self.edges.len() {
            for b in 0..a {
                // Edges that belong to the same bodies only meet at vertices.
                if bodies[a].is_empty()
                    || bodies[b].is_empty()
                    || !bodies[a].is_disjoint(&bodies[b])
                    || !bounds[a].overlaps(&bounds[b])
                {
                    continue;
                }
                let found = crossings(&self.edges[a].curve, &self.edges[b].curve, self.tolerance);
                for [s, t] in found {
                    let vertex = self.vertex_at(self.edges[a].curve.point(s));
                    for (edge, t) in [(a, s), (b, t)] {
                        let known = splits[edge].iter().any(|&(_, v)| v == vertex);
                        if !known && !self.edges[edge].vertices.contains(&vertex) {
                            splits[edge].push((t, vertex));
                        }
                    }
                }
            }
        }
        splits
    }

    /// The vertex at a point, which is added if there is none yet.
    pub fn vertex_at(&mut self, point: Point) -> usize {
        // Crossings are less precise than vertices.
        let near = |&other: &Point| distance(other, point) <= 10.0 * self.tolerance;
        self.vertices.iter().position(near).unwrap_or_else(|| {
            self.vertices.push(point);
            self.vertices.len() - 1
        })
    }

    /// Divides edges at parameters with vertices and returns the pieces of each one.
    pub fn split_edges(&mut self, splits: Vec<Vec<(f64, usize)>>) -> Vec<Vec<EdgeUse>> {
        let edges = std::mem::take(&mut self.edges);
        let origins = std::mem::take(&mut self.origins);
        let mut pieces: Vec<Vec<EdgeUse>> = Vec::new();
        for ((edge, origin), mut inner) in edges.into_iter().zip(origins).zip(splits) {
            inner.sort_by(|a, b| a.0.total_cmp(&b.0));
            inner.insert(0, (0.0, edge.vertices[0]));
            inner.push((1.0, edge.vertices[1]));
            let mut uses = Vec::new();
            for ends in inner.windows(2) {
                let ((from, start), (to, end)) = (ends[0], ends[1]);
                uses.push(EdgeUse {
                    edge: self.edges.len(),
                    reversed: false,
                });
                self.edges.push(Edge {
                    curve: if inner.len() == 2 {
                        edge.curve.clone()
                    } else {
                        edge.curve.part(from, to)
                    },
                    vertices: [start, end],
                    mesh_size: edge.mesh_size,
                });
                self.origins.push(origin);
            }
            pieces.push(uses);
        }
        self.replace_edges(&pieces);
        pieces
    }

    /// Replaces every edge in the loops of all parts by a chain of edges.
    fn replace_edges(&mut self, chains: &[Vec<EdgeUse>]) {
        for path in self.parts.iter_mut().flat_map(|part| &mut part.loops) {
            *path = path
                .iter()
                .flat_map(|current| {
                    let mut chain = chains[current.edge].clone();
                    if current.reversed {
                        chain.reverse();
                        chain.iter_mut().for_each(|e| e.reversed = !e.reversed);
                    }
                    chain
                })
                .collect();
        }
        for (part, inner) in self.parts.iter().zip(&mut self.inner) {
            let own: HashSet<usize> = part.loops.iter().flatten().map(|e| e.edge).collect();
            let edges = inner.iter().flat_map(|&edge| &chains[edge]);
            let edges = edges.map(|current| current.edge);
            *inner = edges.filter(|edge| !own.contains(edge)).collect();
        }
    }

    /// Makes all parts use the same edge where several ones coincide.
    pub fn merge_edges(&mut self) {
        let mut by_ends: HashMap<[usize; 2], Vec<usize>> = HashMap::default();
        let mut replacements = Vec::with_capacity(self.edges.len());
        for (index, edge) in self.edges.iter().enumerate() {
            let [start, end] = edge.vertices;
            let others = by_ends.entry([start.min(end), start.max(end)]).or_default();
            // Different circles can have two points in common.
            let points = [0.5, 0.25, 0.75].map(|t| edge.curve.point(t));
            let same = |&&other: &&usize| {
                let curve = &self.edges[other].curve;
                points
                    .iter()
                    .all(|&p| closest(curve, p).1 <= self.tolerance)
            };
            let replacement = match others.iter().find(same) {
                Some(&other) => {
                    let other_edge = &self.edges[other];
                    let reversed = if start == end {
                        let quarter = edge.curve.point(0.25);
                        let gap = |t| distance(other_edge.curve.point(t), quarter);
                        gap(0.75) < gap(0.25)
                    } else {
                        other_edge.vertices[0] != start
                    };
                    EdgeUse {
                        edge: other,
                        reversed,
                    }
                }
                None => {
                    others.push(index);
                    EdgeUse {
                        edge: index,
                        reversed: false,
                    }
                }
            };
            replacements.push(vec![replacement]);
        }
        self.replace_edges(&replacements);
    }

    fn edge_points(&self, part: &Part) -> Vec<Point> {
        let uses = part.loops.iter().flatten();
        uses.flat_map(|edge| samples(&self.edges[edge.edge].curve))
            .collect()
    }

    /// Whether two parts lie on the same surface.
    pub fn on_same_surface(&self, a: &Part, b: &Part) -> bool {
        if a.surface.kind() != b.surface.kind() {
            return false;
        }
        let near = |surface: &Surface, point: Point| {
            distance(surface.project(point), point) <= 2.0 * self.tolerance
        };
        let points = [a, b].map(|part| self.edge_points(part));
        if !points[0].iter().all(|&p| near(&b.surface, p))
            || !points[1].iter().all(|&p| near(&a.surface, p))
        {
            return false;
        }
        // Different curved surfaces can meet in all edges, but not between them.
        points.iter().all(|points| {
            let sum = points.iter().fold([0.0; 3], |sum, &p| add(sum, p));
            let middle = scale(sum, 1.0 / points.len() as f64);
            match a.surface {
                Surface::Plane(_) => true,
                // The middle can lie on the axis, from where the way out is not known.
                Surface::Cylinder { .. } => points.iter().all(|&point| {
                    let [p, q] = [a, b].map(|part| part.surface.signed_distance(point).1);
                    dot(p, q).abs() > 1.0 - 1e-6
                }),
                _ => {
                    let [p, q] = [a, b].map(|part| part.surface.project(middle));
                    distance(p, q) <= 4.0 * self.tolerance
                }
            }
        })
    }

    /// Merges parts with the same boundary on the same surface.
    fn merge_equal_parts(&mut self, body_of: &[usize]) {
        let key = |part: &Part| -> Vec<(usize, bool)> {
            // On closed surfaces the direction tells the two sides of a loop apart.
            let directed = matches!(part.surface, Surface::Sphere { .. } | Surface::Torus { .. });
            let uses = part.loops.iter().flatten();
            let mut key: Vec<_> = uses.map(|e| (e.edge, directed && e.reversed)).collect();
            key.sort_unstable();
            key
        };
        let mut known: HashMap<Vec<(usize, bool)>, Vec<usize>> = HashMap::default();
        let mut merged: Vec<Part> = Vec::new();
        for part in std::mem::take(&mut self.parts) {
            let others = known.entry(key(&part)).or_default();
            let same = |&&other: &&usize| {
                let other: &Part = &merged[other];
                let differs = |&face: &usize| {
                    let body = |&other: &usize| body_of[other] != body_of[face];
                    other.faces.iter().all(body)
                };
                part.faces.iter().all(differs) && self.on_same_surface(other, &part)
            };
            match others.iter().find(same) {
                Some(&other) => merged[other].faces.extend(part.faces),
                None => {
                    others.push(merged.len());
                    merged.push(part);
                }
            }
        }
        self.parts = merged;
    }

    /// The loops of a part as seen from the tip of the normal of an equal surface.
    fn loops_on(&self, part: &Part, surface: &Surface) -> Vec<Vec<EdgeUse>> {
        let mut loops = part.loops.clone();
        let Some(edge) = loops.first().and_then(|path| path.first()) else {
            return loops;
        };
        let point = self.edges[edge.edge].curve.point(0.4);
        let [a, b] = [&part.surface, surface].map(|surface| surface.signed_distance(point).1);
        if dot(a, b) < 0.0 {
            for path in &mut loops {
                path.reverse();
                path.iter_mut().for_each(|e| e.reversed = !e.reversed);
            }
        }
        loops
    }

    /// Divides parts along those of other bodies on the same surface and along the
    /// edges inside of them.
    ///
    /// Only if `with_samples` is set, all results come with points inside.
    pub fn divide(
        self,
        body_of: &[usize],
        with_samples: bool,
    ) -> Result<(Prepared, Vec<Vec<Point>>), String> {
        let bounds: Vec<Bounds> = self
            .parts
            .iter()
            .map(|part| {
                let uses = part.loops.iter().flatten();
                let boxes: Vec<Bounds> = uses
                    .map(|e| Bounds::of_curve(&self.edges[e.edge].curve, self.tolerance))
                    .collect();
                Bounds::new(boxes.iter().flat_map(|b| [&b.low, &b.high]), 0.0)
            })
            .collect();
        let mut taken = vec![false; self.parts.len()];
        let mut result = Vec::new();
        let mut samples = Vec::new();
        for first in 0..self.parts.len() {
            if std::mem::replace(&mut taken[first], true) {
                continue;
            }
            let mut group = vec![first];
            let mut next = 0;
            while next < group.len() {
                let current = group[next];
                next += 1;
                for other in first + 1..self.parts.len() {
                    if !taken[other]
                        && bounds[current].overlaps(&bounds[other])
                        && self.on_same_surface(&self.parts[current], &self.parts[other])
                    {
                        taken[other] = true;
                        group.push(other);
                    }
                }
            }
            let parts = || group.iter().map(|&part| &self.parts[part]);
            let bodies: HashSet<usize> = parts()
                .flat_map(|part| &part.faces)
                .map(|&face| body_of[face])
                .collect();
            let inner: HashSet<usize> = group
                .iter()
                .flat_map(|&part| self.inner[part].iter().copied())
                .collect();
            if !with_samples && inner.is_empty() && (bodies.len() < 2 || group.len() < 2) {
                result.extend(parts().cloned());
                continue;
            }
            let surface = &self.parts[first].surface;
            let regions = parts()
                .map(|part| {
                    let loops = self.loops_on(part, surface);
                    Region::new(surface, &loops, &self.edges, self.tolerance)
                })
                .collect::<Result<Vec<_>, _>>()?;
            for area in divide(&regions, &inner, &self.edges, self.tolerance)? {
                let faces = area.members.iter().flat_map(|&member| {
                    let faces = &self.parts[group[member]].faces;
                    faces.iter().copied()
                });
                result.push(Part {
                    faces: faces.collect(),
                    surface: surface.clone(),
                    loops: area.loops,
                });
                samples.push(area.samples);
            }
        }
        let mut prepared = Prepared {
            vertices: self.vertices,
            edges: self.edges,
            origins: self.origins,
            parts: result,
        };
        prepared.remove_unused();
        Ok((prepared, samples))
    }
}

/// Whether two closed surfaces are the same, so that they can be divided alike.
pub(crate) fn same_closed_surface(a: &Surface, b: &Surface) -> bool {
    let near = |p: Point, q: Point, size: f64| distance(p, q) <= 1e-6 * size;
    match (a, b) {
        (
            Surface::Sphere { frame, radius },
            Surface::Sphere {
                frame: other,
                radius: other_radius,
            },
        ) => {
            near(frame.origin, other.origin, *radius)
                && (radius - other_radius).abs() <= 1e-6 * radius
        }
        (
            Surface::Torus {
                frame,
                major,
                minor,
            },
            Surface::Torus {
                frame: other,
                major: other_major,
                minor: other_minor,
            },
        ) => {
            near(frame.origin, other.origin, *major)
                && norm(cross(frame.z, other.z)) <= 1e-6
                && (major - other_major).abs() <= 1e-6 * major
                && (minor - other_minor).abs() <= 1e-6 * major
        }
        _ => false,
    }
}
