//! Repair of solids whose faces do not meet exactly.
//!
//! Programs write faces that only touch within some tolerance, each with vertices and edges
//! of its own, or with tiny edges and narrow faces in between. These are united here, so that
//! every edge belongs to two faces again.

use std::collections::{BTreeMap, HashSet};

use crate::vector::{Point, add, cross, distance, dot, norm, scale, sub};
use crate::{Curve, Edge, EdgeUse, Face, Frame, Solid, Surface};

/// Gaps that are closed, relative to the size of the solid, in the order of the attempts.
const TOLERANCES: [f64; 7] = [1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3];
/// Parts of divided edges are at least this long relative to the tolerance. Shorter ones only
/// show that ends are further apart than the tolerance.
const SHORTEST_PART: f64 = 10.0;
/// Edges shorter than this, relative to the size of the solid, are removed in any case.
const TINY: f64 = 1e-5;
/// Points at which curves are compared.
const SAMPLES: usize = 32;

/// What was changed to make a solid watertight.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Repairs {
    /// Gaps up to this size were closed.
    pub tolerance: f64,
    pub united_vertices: usize,
    pub united_edges: usize,
    /// Edges that others end at.
    pub divided_edges: usize,
    /// Edges shorter than the tolerance.
    pub removed_edges: usize,
    /// The names of faces narrower than the tolerance.
    pub removed_faces: Vec<String>,
    /// The names of flat faces that close openings.
    pub added_faces: Vec<String>,
}

impl Repairs {
    /// A line for each kind of change.
    pub fn notes(&self) -> Vec<String> {
        let mut notes = Vec::new();
        let gap = format!("{:.1e} m", self.tolerance);
        let mut count = |number: usize, what: &str| {
            if number > 0 {
                notes.push(format!("Repair: {number} {what}, tolerance {gap}"));
            }
        };
        count(self.united_vertices, "vertices united");
        count(self.united_edges, "edges united");
        count(self.divided_edges, "edges divided");
        count(self.removed_edges, "short edges removed");
        for (names, what) in [
            (&self.removed_faces, "Narrow faces removed"),
            (&self.added_faces, "Openings closed"),
        ] {
            if !names.is_empty() {
                notes.push(format!("Repair: {what}: {}", names.join(", ")));
            }
        }
        notes
    }
}

impl Curve {
    /// The part between two parameters.
    pub fn part(&self, from: f64, to: f64) -> Curve {
        let mix = |a: f64, b: f64, t: f64| a * (1.0 - t) + b * t;
        match self {
            Curve::Line { .. } => Curve::Line {
                start: self.point(from),
                end: self.point(to),
            },
            Curve::Arc {
                center,
                x,
                y,
                start_angle,
                sweep,
            } => Curve::Arc {
                center: *center,
                x: *x,
                y: *y,
                start_angle: start_angle + from * sweep,
                sweep: (to - from) * sweep,
            },
            Curve::Spline { curve, start, end } => Curve::Spline {
                curve: curve.clone(),
                start: mix(*start, *end, from),
                end: mix(*start, *end, to),
            },
            Curve::OnSurface { chart, start, end } => {
                let point = |t: f64| [0, 1].map(|i| mix(start[i], end[i], t));
                Curve::OnSurface {
                    chart: chart.clone(),
                    start: point(from),
                    end: point(to),
                }
            }
        }
    }

    /// The parameter of the nearest point and its distance.
    fn nearest(&self, target: Point) -> (f64, f64) {
        let points: Vec<Point> = (0..=SAMPLES)
            .map(|i| self.point(i as f64 / SAMPLES as f64))
            .collect();
        let mut best = (0.0, f64::INFINITY);
        for i in 0..SAMPLES {
            let along = sub(points[i + 1], points[i]);
            let length = dot(along, along);
            let part = if length > 0.0 {
                (dot(sub(target, points[i]), along) / length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t = (i as f64 + part) / SAMPLES as f64;
            for _ in 0..4 {
                let [point, slope, _] = self.evaluate(t);
                let square = dot(slope, slope);
                if square > 0.0 {
                    t = (t + dot(sub(target, point), slope) / square).clamp(0.0, 1.0);
                }
            }
            let gap = distance(self.point(t), target);
            if gap < best.1 {
                best = (t, gap);
            }
        }
        best
    }
}

impl Solid {
    /// Closes small gaps and removes tiny edges with the narrow faces between them.
    ///
    /// The smallest tolerance that suffices is used. If none does, the result is the error for
    /// the solid as it is.
    pub fn repaired(self) -> Result<(Solid, Repairs), String> {
        let size = self.diagonal();
        let Err(message) = self.validate() else {
            // Edges of this length would only force tiny cells.
            let tiny = TINY * size;
            if self.edges.iter().any(|edge| edge.curve.length() < tiny)
                && let Some(repaired) = self.without_short_edges(tiny)
            {
                return Ok(repaired);
            }
            // Where a solid touches itself, several vertices can have the same place.
            let mut repair = Repair::new(&self, TOLERANCES[0] * size);
            for body in repair.bodies() {
                repair.unite_vertices(body);
            }
            if repair.repairs.united_vertices > 0 {
                let (solid, repairs) = repair.finish();
                if solid.validate().is_ok() {
                    return Ok((solid, repairs));
                }
            }
            return Ok((self, Repairs::default()));
        };
        let mut best: Option<(usize, f64)> = None;
        for tolerance in TOLERANCES.map(|part| part * size) {
            let mut repair = Repair::new(&self, tolerance);
            repair.run(false);
            let open = repair.bodies().map(|body| repair.open_edges(body).len());
            let count = open.sum();
            let is_doubtful = repair.is_doubtful;
            let (solid, repairs) = repair.finish();
            if !is_doubtful && solid.validate().is_ok() {
                return Ok((solid, repairs));
            }
            if best.is_none_or(|(least, _)| count < least) {
                best = Some((count, tolerance));
            }
        }
        // Only what no tolerance closes is an opening. Otherwise, faces that miss each other
        // would get counterparts of their own.
        if let Some((_, tolerance)) = best {
            let mut repair = Repair::new(&self, tolerance);
            repair.run(true);
            let (solid, repairs) = repair.finish();
            if solid.validate().is_ok() {
                return Ok((solid, repairs));
            }
        }
        Err(message)
    }
}

impl Solid {
    /// Removes edges shorter than a tolerance from a valid solid, where this is possible.
    ///
    /// Low steps and thin layers have such edges as well. Without them, surfaces would have to
    /// meet that do not, so these edges stay.
    fn without_short_edges(&self, tolerance: f64) -> Option<(Solid, Repairs)> {
        let mut before = vec![0.0_f64; self.vertices.len()];
        for (vertex, gap) in self.gaps() {
            before[vertex] = before[vertex].max(gap);
        }
        let mut kept: HashSet<usize> = HashSet::new();
        loop {
            let mut repair = Repair::new(self, tolerance);
            repair.kept.clone_from(&kept);
            repair.run(false);
            let united = std::mem::take(&mut repair.united);
            let (solid, repairs) = repair.finish();
            let mut largest = before.clone();
            for (&vertex, &target) in &united {
                largest[target] = largest[target].max(before[vertex]);
            }
            let is_wider = |&(vertex, gap): &(usize, f64)| gap > largest[vertex] + 0.1 * tolerance;
            let gaps = solid.gaps().filter(is_wider);
            let wrong: HashSet<usize> = gaps.map(|(vertex, _)| vertex).collect();
            if wrong.is_empty() {
                let is_changed = repairs.united_vertices + repairs.removed_edges > 0;
                return (is_changed && solid.validate().is_ok()).then_some((solid, repairs));
            }
            let count = kept.len();
            let parts = united.iter().filter(|(_, target)| wrong.contains(target));
            kept.extend(parts.flat_map(|(&vertex, &target)| [vertex, target]));
            if kept.len() == count {
                return None;
            }
        }
    }

    /// The distances of vertices from the surfaces of their faces.
    fn gaps(&self) -> impl Iterator<Item = (usize, f64)> {
        self.faces.iter().flat_map(|face| {
            let edges = face.loops.iter().flatten();
            let vertices = edges.flat_map(|edge| self.edges[edge.edge].vertices);
            vertices.map(|vertex| {
                let point = self.vertices[vertex];
                (vertex, distance(face.surface.project(point), point))
            })
        })
    }
}

struct Repair {
    solid: Solid,
    tolerance: f64,
    repairs: Repairs,
    is_removed: Vec<bool>,
    /// The body that each face belongs to.
    bodies: Vec<usize>,
    /// Whether ends of edges almost meet, so that the tolerance is too small.
    is_doubtful: bool,
    /// Vertices that are not united with others.
    kept: HashSet<usize>,
    /// The vertices that others were replaced by.
    united: BTreeMap<usize, usize>,
}

impl Repair {
    fn new(solid: &Solid, tolerance: f64) -> Self {
        let mut bodies = vec![0; solid.faces.len()];
        for (index, body) in solid.bodies.iter().enumerate() {
            for &face in &body.faces {
                bodies[face] = index;
            }
        }
        Repair {
            solid: solid.clone(),
            tolerance,
            repairs: Repairs {
                tolerance,
                ..Repairs::default()
            },
            is_removed: vec![false; solid.faces.len()],
            bodies,
            is_doubtful: false,
            kept: HashSet::new(),
            united: BTreeMap::new(),
        }
    }

    fn bodies(&self) -> std::ops::Range<usize> {
        0..self.solid.bodies.len().max(1)
    }

    fn run(&mut self, closes: bool) {
        for body in self.bodies() {
            self.unite_vertices(body);
            self.remove_short_edges(body);
            self.divide_edges(body);
            self.unite_edges(body);
            self.remove_narrow_faces(body);
            if closes {
                self.close_openings(body);
            }
            self.move_vertices(body);
        }
        self.match_bodies();
    }

    fn finish(self) -> (Solid, Repairs) {
        let mut solid = self.solid;
        let mut numbers = Vec::with_capacity(solid.faces.len());
        let mut next = 0;
        for &is_removed in &self.is_removed {
            numbers.push((!is_removed).then_some(next));
            next += usize::from(!is_removed);
        }
        let mut is_removed = self.is_removed.iter();
        solid.faces.retain(|_| is_removed.next() == Some(&false));
        for (index, body) in solid.bodies.iter_mut().enumerate() {
            let own = (0..numbers.len()).filter(|&face| self.bodies[face] == index);
            body.faces = own.filter_map(|face| numbers[face]).collect();
        }
        (solid, self.repairs)
    }

    fn faces(&self, body: usize) -> Vec<usize> {
        let faces = 0..self.solid.faces.len();
        faces
            .filter(|&face| self.bodies[face] == body && !self.is_removed[face])
            .collect()
    }

    /// The edges of a body with the number of their uses.
    fn uses(&self, body: usize) -> BTreeMap<usize, usize> {
        let mut uses = BTreeMap::new();
        for face in self.faces(body) {
            for edge_use in self.solid.faces[face].loops.iter().flatten() {
                *uses.entry(edge_use.edge).or_insert(0) += 1;
            }
        }
        uses
    }

    /// Edges that belong to a single face.
    fn open_edges(&self, body: usize) -> Vec<usize> {
        let uses = self.uses(body).into_iter();
        uses.filter(|(_, count)| *count == 1)
            .map(|(edge, _)| edge)
            .collect()
    }

    fn unite_vertices(&mut self, body: usize) {
        let edges: Vec<usize> = self.uses(body).into_keys().collect();
        let mut vertices: Vec<usize> = edges
            .iter()
            .flat_map(|&edge| self.solid.edges[edge].vertices)
            .collect();
        vertices.sort_unstable();
        vertices.dedup();
        vertices.retain(|vertex| !self.kept.contains(vertex));
        let points = &self.solid.vertices;
        vertices.sort_by(|&a, &b| points[a][0].total_cmp(&points[b][0]));
        let mut targets: BTreeMap<usize, usize> = BTreeMap::new();
        for (index, &vertex) in vertices.iter().enumerate() {
            if targets.contains_key(&vertex) {
                continue;
            }
            for &other in &vertices[index + 1..] {
                if points[other][0] - points[vertex][0] > self.tolerance {
                    break;
                }
                if distance(points[vertex], points[other]) <= self.tolerance {
                    targets.entry(other).or_insert(vertex);
                }
            }
        }
        self.repairs.united_vertices += targets.len();
        for edge in edges {
            let edge = &mut self.solid.edges[edge];
            for vertex in &mut edge.vertices {
                if let Some(&target) = targets.get(vertex) {
                    *vertex = target;
                }
            }
            if let Curve::Line { start, end } = &mut edge.curve {
                [*start, *end] = edge.vertices.map(|vertex| self.solid.vertices[vertex]);
            }
        }
        self.united.extend(targets);
    }

    /// Replaces an edge by others in all loops, given in its direction.
    fn replace(&mut self, body: usize, old: usize, new: &[EdgeUse]) {
        for face in self.faces(body) {
            for boundary in &mut self.solid.faces[face].loops {
                if !boundary.iter().any(|own| own.edge == old) {
                    continue;
                }
                let mut result = Vec::with_capacity(boundary.len() + new.len());
                for &own in boundary.iter() {
                    if own.edge != old {
                        result.push(own);
                    } else if own.reversed {
                        let parts = new.iter().rev();
                        result.extend(parts.map(|part| EdgeUse {
                            reversed: !part.reversed,
                            ..*part
                        }));
                    } else {
                        result.extend(new);
                    }
                }
                *boundary = result;
            }
        }
    }

    fn remove_short_edges(&mut self, body: usize) {
        for edge in self.uses(body).into_keys() {
            let [a, b] = self.solid.edges[edge].vertices;
            if a == b && self.solid.edges[edge].curve.length() <= 2.0 * self.tolerance {
                self.replace(body, edge, &[]);
                self.repairs.removed_edges += 1;
            }
        }
        for face in self.faces(body) {
            let loops = &mut self.solid.faces[face].loops;
            let had_loops = !loops.is_empty();
            loops.retain(|boundary| !boundary.is_empty());
            if had_loops && loops.is_empty() {
                self.remove_face(face);
            }
        }
    }

    fn remove_face(&mut self, face: usize) {
        self.is_removed[face] = true;
        let name = self.solid.faces[face].name.clone();
        self.repairs.removed_faces.push(name);
    }

    /// Divides open edges at vertices of others that lie on them.
    fn divide_edges(&mut self, body: usize) {
        let open = self.open_edges(body);
        let mut vertices: Vec<usize> = open
            .iter()
            .flat_map(|&edge| self.solid.edges[edge].vertices)
            .collect();
        vertices.sort_unstable();
        vertices.dedup();
        for edge in open {
            let Edge {
                curve,
                vertices: ends,
                mesh_size,
            } = self.solid.edges[edge].clone();
            let bounds = bounds(&curve, self.tolerance);
            let mut cuts: Vec<(f64, usize)> = Vec::new();
            for &vertex in vertices.iter().filter(|vertex| !ends.contains(vertex)) {
                let point = self.solid.vertices[vertex];
                if (0..3).any(|i| point[i] < bounds[0][i] || point[i] > bounds[1][i]) {
                    continue;
                }
                let (t, gap) = curve.nearest(point);
                if gap <= self.tolerance {
                    let place = curve.point(t);
                    let ends = [curve.point(0.0), curve.point(1.0)];
                    let [first, second] = ends.map(|end| distance(place, end));
                    if first.min(second) < SHORTEST_PART * self.tolerance {
                        self.is_doubtful = true;
                    } else {
                        cuts.push((t, vertex));
                    }
                }
            }
            if cuts.is_empty() {
                continue;
            }
            cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut parts = Vec::new();
            let mut last = (0.0, ends[0]);
            for next in cuts.into_iter().chain([(1.0, ends[1])]) {
                let part = match &curve {
                    Curve::Line { .. } => Curve::Line {
                        start: self.solid.vertices[last.1],
                        end: self.solid.vertices[next.1],
                    },
                    _ => curve.part(last.0, next.0),
                };
                parts.push(EdgeUse {
                    edge: self.solid.edges.len(),
                    reversed: false,
                });
                self.solid.edges.push(Edge {
                    curve: part,
                    vertices: [last.1, next.1],
                    mesh_size,
                });
                last = next;
            }
            self.replace(body, edge, &parts);
            self.repairs.divided_edges += 1;
        }
    }

    /// Whether two edges run along each other, and if so whether in opposite directions.
    fn compare(&self, first: usize, second: usize) -> Option<bool> {
        let [a, b] = [first, second].map(|edge| &self.solid.edges[edge]);
        let is_reversed = if a.vertices[0] != a.vertices[1] {
            if a.vertices == b.vertices {
                false
            } else if a.vertices == [b.vertices[1], b.vertices[0]] {
                true
            } else {
                return None;
            }
        } else {
            if a.vertices != b.vertices {
                return None;
            }
            let quarter = a.curve.point(0.25);
            b.curve.nearest(quarter).0 > 0.5
        };
        // Vertices were moved by up to the tolerance as well.
        let limit = 2.0 * self.tolerance;
        let is_along = |a: &Curve, b: &Curve| {
            let mut points = (1..8).map(|i| a.point(f64::from(i) / 8.0));
            points.all(|point| b.nearest(point).1 <= limit)
        };
        (is_along(&a.curve, &b.curve) && is_along(&b.curve, &a.curve)).then_some(is_reversed)
    }

    fn unite_edges(&mut self, body: usize) {
        let open = self.open_edges(body);
        let mut by_ends: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
        for edge in open {
            let [a, b] = self.solid.edges[edge].vertices;
            by_ends.entry([a.min(b), a.max(b)]).or_default().push(edge);
        }
        for mut edges in by_ends.into_values() {
            while let Some(edge) = edges.pop() {
                let found = edges
                    .iter()
                    .enumerate()
                    .find_map(|(index, &other)| Some((index, self.compare(edge, other)?)));
                if let Some((index, reversed)) = found {
                    let other = edges.swap_remove(index);
                    self.replace(
                        body,
                        edge,
                        &[EdgeUse {
                            edge: other,
                            reversed,
                        }],
                    );
                    self.repairs.united_edges += 1;
                }
            }
        }
    }

    /// Removes faces between two edges that run along each other.
    fn remove_narrow_faces(&mut self, body: usize) {
        for face in self.faces(body) {
            let [boundary] = &self.solid.faces[face].loops[..] else {
                continue;
            };
            let [first, second] = boundary[..] else {
                continue;
            };
            if first.edge != second.edge {
                let Some(reversed) = self.compare(first.edge, second.edge) else {
                    continue;
                };
                let new = EdgeUse {
                    edge: second.edge,
                    reversed,
                };
                self.remove_face(face);
                self.replace(body, first.edge, &[new]);
            } else if self.solid.edges[first.edge].vertices[0]
                != self.solid.edges[first.edge].vertices[1]
            {
                self.remove_face(face);
            }
        }
    }

    /// Moves vertices to the place where the surfaces of their faces meet.
    fn move_vertices(&mut self, body: usize) {
        const STEPS: usize = 200;
        let mut around: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for face in self.faces(body) {
            for own in self.solid.faces[face].loops.iter().flatten() {
                for vertex in self.solid.edges[own.edge].vertices {
                    let faces = around.entry(vertex).or_default();
                    if !faces.contains(&face) {
                        faces.push(face);
                    }
                }
            }
        }
        for (vertex, faces) in around {
            let start = self.solid.vertices[vertex];
            let mut point = start;
            for _ in 0..STEPS {
                let last = point;
                for &face in &faces {
                    point = self.solid.faces[face].surface.project(point);
                }
                if distance(point, last) <= 1e-6 * self.tolerance {
                    break;
                }
            }
            // Surfaces that touch may meet somewhere else.
            if distance(point, start) <= 2.0 * self.tolerance {
                self.solid.vertices[vertex] = point;
            }
        }
        for edge in self.uses(body).into_keys() {
            let edge = &self.solid.edges[edge];
            let start = edge.curve.point(0.0);
            // A vertex could be anywhere on a closed edge.
            if edge.vertices[0] == edge.vertices[1]
                && distance(start, self.solid.vertices[edge.vertices[0]]) <= 2.0 * self.tolerance
            {
                self.solid.vertices[edge.vertices[0]] = start;
            }
        }
    }

    /// Gives vertices of bodies that touch the same position, and lines the ends of theirs.
    fn match_bodies(&mut self) {
        let mut owners: BTreeMap<usize, usize> = BTreeMap::new();
        let mut edges = Vec::new();
        for body in self.bodies() {
            for edge in self.uses(body).into_keys() {
                edges.push(edge);
                for vertex in self.solid.edges[edge].vertices {
                    owners.insert(vertex, body);
                }
            }
        }
        let points = &self.solid.vertices;
        let mut vertices: Vec<usize> = owners.keys().copied().collect();
        vertices.sort_by(|&a, &b| points[a][0].total_cmp(&points[b][0]));
        let mut moves: BTreeMap<usize, Point> = BTreeMap::new();
        for (index, &vertex) in vertices.iter().enumerate() {
            if moves.contains_key(&vertex) {
                continue;
            }
            for &other in &vertices[index + 1..] {
                if points[other][0] - points[vertex][0] > self.tolerance {
                    break;
                }
                let gap = distance(points[vertex], points[other]);
                if owners[&vertex] != owners[&other] && gap <= self.tolerance {
                    moves.entry(other).or_insert(points[vertex]);
                }
            }
        }
        for (vertex, point) in moves {
            self.solid.vertices[vertex] = point;
        }
        for edge in edges {
            let edge = &mut self.solid.edges[edge];
            if let Curve::Line { start, end } = &mut edge.curve {
                [*start, *end] = edge.vertices.map(|vertex| self.solid.vertices[vertex]);
            }
        }
    }

    /// Adds plane faces where a closed row of open edges lies in a plane.
    fn close_openings(&mut self, body: usize) {
        let mut open: Vec<usize> = self.open_edges(body);
        while let Some(first) = open.pop() {
            let mut boundary = vec![EdgeUse {
                edge: first,
                reversed: false,
            }];
            let [start, mut end] = self.solid.edges[first].vertices;
            while end != start {
                let next = open
                    .iter()
                    .position(|&edge| self.solid.edges[edge].vertices.contains(&end));
                let Some(index) = next else {
                    break;
                };
                let edge = open.swap_remove(index);
                let ends = self.solid.edges[edge].vertices;
                let reversed = ends[0] != end;
                end = if reversed { ends[0] } else { ends[1] };
                boundary.push(EdgeUse { edge, reversed });
            }
            if end != start {
                continue;
            }
            let Some(frame) = self.plane_through(&boundary) else {
                continue;
            };
            let names: HashSet<&str> = self.solid.faces.iter().map(|f| f.name.as_str()).collect();
            let mut numbers = 1..;
            let name = numbers.find_map(|number: usize| {
                let name = format!("closed_{number}");
                (!names.contains(name.as_str())).then_some(name)
            });
            let name = name.unwrap_or_default();
            self.repairs.added_faces.push(name.clone());
            self.solid.faces.push(Face {
                name,
                surface: Surface::Plane(frame),
                loops: vec![boundary],
                mesh_size: None,
            });
            self.is_removed.push(false);
            self.bodies.push(body);
        }
    }

    fn plane_through(&self, boundary: &[EdgeUse]) -> Option<Frame> {
        let points: Vec<Point> = boundary
            .iter()
            .flat_map(|own| {
                let curve = &self.solid.edges[own.edge].curve;
                (0..SAMPLES).map(move |i| {
                    let t = i as f64 / SAMPLES as f64;
                    curve.point(if own.reversed { 1.0 - t } else { t })
                })
            })
            .collect();
        let count = points.len() as f64;
        let center = scale(points.iter().copied().fold([0.0; 3], add), 1.0 / count);
        let pairs = points.iter().zip(points.iter().cycle().skip(1));
        let normal = pairs.fold([0.0; 3], |sum, (&a, &b)| {
            add(sum, cross(sub(a, center), sub(b, center)))
        });
        let normal = scale(normal, 1.0 / norm(normal));
        let is_near = |p: &Point| dot(sub(*p, center), normal).abs() <= 2.0 * self.tolerance;
        points.iter().all(is_near).then_some(())?;
        Frame::new(center, normal, None)
    }
}

/// The corners of a box around a curve.
fn bounds(curve: &Curve, margin: f64) -> [Point; 2] {
    let points = (0..=SAMPLES).map(|i| curve.point(i as f64 / SAMPLES as f64));
    let mut result = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for point in points {
        for (i, x) in point.into_iter().enumerate() {
            result[0][i] = result[0][i].min(x);
            result[1][i] = result[1][i].max(x);
        }
    }
    // Curves bulge a little between the points.
    let extra = margin + 0.05 * distance(result[0], result[1]);
    [result[0].map(|x| x - extra), result[1].map(|x| x + extra)]
}
