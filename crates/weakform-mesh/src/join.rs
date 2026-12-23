//! Connects the bodies of an assembly where they touch.
//!
//! Faces of different bodies on the same surface are divided along the edges of
//! each other, so that the common area becomes a part that belongs to both.

use std::collections::{BTreeSet, HashMap, HashSet};

use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub};
use weakform_geometry::{Chart, Curve, Edge, EdgeUse, Surface};

use crate::delaunay2::Point2;
use crate::prepare::{Part, Prepared};
use crate::surface::{polygon_area, polygon_contains};

/// Number of straight pieces that stand for a curve in rough searches.
const PIECES: usize = 32;

fn parameters(curve: &Curve) -> impl Iterator<Item = f64> + Clone + use<> {
    let count = match curve {
        Curve::Line { .. } => 1,
        _ => PIECES,
    };
    (0..=count).map(move |i| i as f64 / count as f64)
}

fn samples(curve: &Curve) -> Vec<Point> {
    parameters(curve).map(|t| curve.point(t)).collect()
}

/// The parameter of the closest point of a curve, with its distance.
fn closest(curve: &Curve, point: Point) -> (f64, f64) {
    let gap = |t: f64| distance(curve.point(t), point);
    let mut best = parameters(curve)
        .map(|t| (t, gap(t)))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .expect("there are always samples");
    for _ in 0..30 {
        let [position, slope, _] = curve.evaluate(best.0);
        let step = dot(sub(point, position), slope) / dot(slope, slope);
        let mut factor = 1.0;
        let next = loop {
            let t = (best.0 + factor * step).clamp(0.0, 1.0);
            let next = (t, gap(t));
            if next.1 < best.1 || factor < 1e-3 {
                break next;
            }
            factor *= 0.5;
        };
        if next.1 >= best.1 {
            break;
        }
        best = next;
    }
    best
}

/// A box that contains some points.
#[derive(Clone, Copy)]
struct Bounds {
    low: Point,
    high: Point,
}

impl Bounds {
    fn new<'a>(points: impl Iterator<Item = &'a Point> + Clone, margin: f64) -> Self {
        let fold = |start: f64, choose: fn(f64, f64) -> f64, margin: f64| {
            std::array::from_fn(|i| points.clone().map(|p| p[i]).fold(start, choose) + margin)
        };
        Bounds {
            low: fold(f64::INFINITY, f64::min, -margin),
            high: fold(f64::NEG_INFINITY, f64::max, margin),
        }
    }

    fn of_curve(curve: &Curve, margin: f64) -> Self {
        let points = samples(curve);
        let steps = points.windows(2).map(|p| distance(p[0], p[1]));
        // Curved pieces extend beyond their end points, but only by a small part.
        let bulge = match curve {
            Curve::Line { .. } => 0.0,
            _ => 0.25 * steps.fold(0.0, f64::max),
        };
        Bounds::new(points.iter(), margin + bulge)
    }

    fn overlaps(&self, other: &Bounds) -> bool {
        (0..3).all(|i| self.low[i] <= other.high[i] && other.low[i] <= self.high[i])
    }

    fn contains(&self, point: Point) -> bool {
        (0..3).all(|i| self.low[i] <= point[i] && point[i] <= self.high[i])
    }
}

/// Parameters of the points where two curves cross or touch in a single point.
fn crossings(a: &Curve, b: &Curve, tolerance: f64) -> Vec<[f64; 2]> {
    let gap = |s: f64, t: f64| distance(a.point(s), b.point(t));
    let pieces = |curve: &Curve| -> Vec<(f64, f64, Bounds)> {
        let ends: Vec<f64> = parameters(curve).collect();
        ends.windows(2)
            .map(|t| {
                let points = [curve.point(t[0]), curve.point(t[1])];
                let margin = match curve {
                    Curve::Line { .. } => tolerance,
                    _ => tolerance + 0.25 * distance(points[0], points[1]),
                };
                (t[0], t[1], Bounds::new(points.iter(), margin))
            })
            .collect()
    };
    let (first, second) = (pieces(a), pieces(b));
    let mut found: Vec<[f64; 2]> = Vec::new();
    for (s0, s1, box_a) in &first {
        for (t0, t1, box_b) in &second {
            if !box_a.overlaps(box_b) {
                continue;
            }
            let (mut s, mut t) = ((s0 + s1) / 2.0, (t0 + t1) / 2.0);
            for _ in 0..30 {
                let ([p, u, _], [q, v, _]) = (a.evaluate(s), b.evaluate(t));
                let offset = sub(q, p);
                let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
                let (fu, fv) = (dot(offset, u), dot(offset, v));
                // A slight damping copes with parallel curves.
                let determinant = uu * vv * (1.0 + 1e-9) - uv * uv;
                let step = [
                    (fu * vv - fv * uv) / determinant,
                    (fu * uv - fv * uu) / determinant,
                ];
                let next = [
                    (s + step[0].clamp(-0.1, 0.1)).clamp(0.0, 1.0),
                    (t + step[1].clamp(-0.1, 0.1)).clamp(0.0, 1.0),
                ];
                let change = (next[0] - s).abs() + (next[1] - t).abs();
                [s, t] = next;
                if change < 1e-14 {
                    break;
                }
            }
            if gap(s, t) > tolerance {
                continue;
            }
            // Where curves run along each other, their ends matter instead.
            let leaves = [-0.02, 0.02].iter().any(|shift| {
                let nearby = a.point((s + shift).clamp(0.0, 1.0));
                closest(b, nearby).1 > tolerance
            });
            let is_new =
                |&[other, _]: &[f64; 2]| distance(a.point(other), a.point(s)) > 10.0 * tolerance;
            if leaves && found.iter().all(is_new) {
                found.push([s, t]);
            }
        }
    }
    found
}

/// The part of a curve between two parameters.
fn portion(curve: &Curve, from: f64, to: f64) -> Curve {
    match curve {
        Curve::Line { .. } => Curve::Line {
            start: curve.point(from),
            end: curve.point(to),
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
        Curve::OnSurface { chart, start, end } => {
            let at = |t: f64| [0, 1].map(|i| start[i] * (1.0 - t) + end[i] * t);
            Curve::OnSurface {
                chart: chart.clone(),
                start: at(from),
                end: at(to),
            }
        }
        Curve::Spline { curve, start, end } => Curve::Spline {
            curve: curve.clone(),
            start: start + from * (end - start),
            end: start + to * (end - start),
        },
    }
}

struct Joiner {
    vertices: Vec<Point>,
    edges: Vec<Edge>,
    origins: Vec<Option<usize>>,
    parts: Vec<Part>,
    /// Points closer than this are the same.
    tolerance: f64,
}

/// Divides faces of different bodies that touch, and merges what they share.
///
/// `body_of` tells the body of each face of the solid.
pub(crate) fn join(prepared: Prepared, body_of: &[usize], size: f64) -> Result<Prepared, String> {
    let mut joiner = Joiner {
        vertices: prepared.vertices,
        edges: prepared.edges,
        origins: prepared.origins,
        parts: prepared.parts,
        tolerance: 1e-6 * size,
    };
    joiner.merge_vertices();
    let splits = joiner.vertices_on_edges();
    joiner.split_edges(splits);
    joiner.merge_edges();
    let splits = joiner.crossing_edges(body_of);
    joiner.split_edges(splits);
    joiner.merge_edges();
    joiner.merge_equal_parts(body_of);
    joiner.divide_overlapping_parts(body_of)?;
    let mut result = Prepared {
        vertices: joiner.vertices,
        edges: joiner.edges,
        origins: joiner.origins,
        parts: joiner.parts,
    };
    result.remove_unused();
    Ok(result)
}

impl Joiner {
    fn merge_vertices(&mut self) {
        let mut representative: Vec<usize> = (0..self.vertices.len()).collect();
        for index in 0..self.vertices.len() {
            let point = self.vertices[index];
            let same = |&other: &usize| {
                representative[other] == other
                    && distance(self.vertices[other], point) <= self.tolerance
            };
            if let Some(other) = (0..index).find(same) {
                representative[index] = other;
            }
        }
        for vertex in self.edges.iter_mut().flat_map(|edge| &mut edge.vertices) {
            *vertex = representative[*vertex];
        }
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

    fn vertex_at(&mut self, point: Point) -> usize {
        // Crossings are less precise than vertices.
        let near = |&other: &Point| distance(other, point) <= 10.0 * self.tolerance;
        self.vertices.iter().position(near).unwrap_or_else(|| {
            self.vertices.push(point);
            self.vertices.len() - 1
        })
    }

    fn split_edges(&mut self, splits: Vec<Vec<(f64, usize)>>) {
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
                        portion(&edge.curve, from, to)
                    },
                    vertices: [start, end],
                    mesh_size: edge.mesh_size,
                });
                self.origins.push(origin);
            }
            pieces.push(uses);
        }
        self.replace_edges(&pieces);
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
    }

    /// Makes all parts use the same edge where several ones coincide.
    fn merge_edges(&mut self) {
        let mut by_ends: HashMap<[usize; 2], Vec<usize>> = HashMap::new();
        let mut replacements = Vec::with_capacity(self.edges.len());
        for (index, edge) in self.edges.iter().enumerate() {
            let [start, end] = edge.vertices;
            let others = by_ends.entry([start.min(end), start.max(end)]).or_default();
            let middle = edge.curve.point(0.5);
            let same =
                |&&other: &&usize| closest(&self.edges[other].curve, middle).1 <= self.tolerance;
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
    fn on_same_surface(&self, a: &Part, b: &Part) -> bool {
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
            let [p, q] = [a, b].map(|part| part.surface.project(middle));
            let is_flat = matches!(a.surface, Surface::Plane(_) | Surface::Cylinder { .. });
            is_flat || distance(p, q) <= 4.0 * self.tolerance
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
        let mut known: HashMap<Vec<(usize, bool)>, Vec<usize>> = HashMap::new();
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

    fn divide_overlapping_parts(&mut self, body_of: &[usize]) -> Result<(), String> {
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
        for first in 0..self.parts.len() {
            if std::mem::replace(&mut taken[first], true) {
                continue;
            }
            let mut group = vec![first];
            let can_divide = matches!(
                self.parts[first].surface,
                Surface::Plane(_) | Surface::Cylinder { .. } | Surface::Cone(_)
            );
            let mut next = 0;
            while can_divide && next < group.len() {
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
            let faces = group.iter().flat_map(|&part| &self.parts[part].faces);
            let bodies: HashSet<usize> = faces.map(|&face| body_of[face]).collect();
            let group: Vec<Part> = group.into_iter().map(|p| self.parts[p].clone()).collect();
            if bodies.len() > 1 && group.len() > 1 {
                result.extend(self.divide(&group)?);
            } else {
                result.extend(group);
            }
        }
        self.parts = result;
        Ok(())
    }

    /// Divides parts on the same surface into areas that do not overlap.
    fn divide(&self, group: &[Part]) -> Result<Vec<Part>, String> {
        let surface = &group[0].surface;
        let chart = Chart::new(surface);
        let period = chart.periods()[0];
        // The parts that begin or end at each edge.
        let mut owners: HashMap<usize, Vec<usize>> = HashMap::new();
        for (index, part) in group.iter().enumerate() {
            for edge in part.loops.iter().flatten() {
                owners.entry(edge.edge).or_default().push(index);
            }
        }
        let mut edges: Vec<usize> = owners.keys().copied().collect();
        edges.sort_unstable();
        let walks = self.walks(&edges, &chart)?;

        // Areas consist of one or more walks around them.
        let mut areas: Vec<Vec<usize>> = Vec::new();
        let select = |condition: &dyn Fn(&Walk) -> bool| -> Vec<usize> {
            let indices = 0..walks.len();
            let mut selected: Vec<usize> = indices.filter(|&w| condition(&walks[w])).collect();
            selected.sort_by(|&a, &b| walks[a].height.total_cmp(&walks[b].height));
            selected
        };
        let above = select(&|w| w.turns > 0);
        let below = select(&|w| w.turns < 0);
        if above.len() != below.len() {
            return Err(format!(
                "the edges on a {} do not fit together",
                surface.kind()
            ));
        }
        let outside = 0;
        if above.is_empty() {
            areas.push(Vec::new());
        } else {
            // Area `i` lies above ring `i - 1` and below ring `i`.
            areas.extend((0..=above.len()).map(|i| {
                let lower = i.checked_sub(1).map(|i| above[i]);
                lower.into_iter().chain(below.get(i).copied()).collect()
            }));
            // On a cone, the area at the tip may be part of a face.
            if let Surface::Cone(cone) = surface {
                let radius = |walk: usize| cone.radius_at(chart.point(walks[walk].path[0]));
                let lowest = above[0];
                let step = [walks[lowest].path[0][0], walks[lowest].path[0][1] + 0.1];
                if cone.radius_at(chart.point(step)) > radius(lowest) {
                    areas.reverse();
                }
            }
        }
        let bounded = select(&|w| w.turns == 0 && w.area > 0.0);
        let ring_areas = areas.len();
        areas.extend(bounded.iter().map(|&walk| vec![walk]));
        for hole in select(&|w| w.turns == 0 && w.area <= 0.0) {
            let shifts = match period {
                Some(period) => vec![0.0, period, -period, 2.0 * period, -2.0 * period],
                None => vec![0.0],
            };
            let start = walks[hole].path[0];
            let contains = |walk: &usize| {
                let is_separate = walks[*walk].vertices.is_disjoint(&walks[hole].vertices);
                let shifted = |&shift: &f64| {
                    polygon_contains(&walks[*walk].path, [start[0] + shift, start[1]])
                };
                is_separate && shifts.iter().any(shifted)
            };
            let containers = bounded
                .iter()
                .enumerate()
                .filter(|(_, walk)| contains(walk));
            let smallest = containers.min_by(|a, b| walks[*a.1].area.total_cmp(&walks[*b.1].area));
            let area = match smallest {
                Some((position, _)) => ring_areas + position,
                None if above.is_empty() => outside,
                None => {
                    let period = period.unwrap_or(1.0);
                    let lower = above.iter().rev();
                    let ring = lower.copied().find(|&w| walks[w].is_below(start, period));
                    let has_ring = |area: &Vec<usize>| match ring {
                        Some(ring) => area.contains(&ring),
                        None => area.contains(&below[0]),
                    };
                    let found = areas.iter().position(has_ring);
                    found.expect("every ring bounds an area")
                }
            };
            areas[area].push(hole);
        }

        // Crossing an edge enters or leaves the parts that it bounds.
        let mut sides: HashMap<(usize, bool), usize> = HashMap::new();
        for (area, members) in areas.iter().enumerate() {
            for edge in members.iter().flat_map(|&walk| &walks[walk].edges) {
                sides.insert((edge.edge, edge.reversed), area);
            }
        }
        let mut members: Vec<Option<BTreeSet<usize>>> = vec![None; areas.len()];
        members[outside] = Some(BTreeSet::new());
        let mut stack = vec![outside];
        while let Some(area) = stack.pop() {
            for edge in areas[area].iter().flat_map(|&walk| &walks[walk].edges) {
                let mut parts = members[area].clone().unwrap_or_default();
                for &part in &owners[&edge.edge] {
                    if !parts.remove(&part) {
                        parts.insert(part);
                    }
                }
                let other = sides[&(edge.edge, !edge.reversed)];
                match &members[other] {
                    None => {
                        members[other] = Some(parts);
                        stack.push(other);
                    }
                    Some(known) if *known == parts => {}
                    Some(_) => {
                        let kind = surface.kind();
                        return Err(format!("the faces on a {kind} do not fit together"));
                    }
                }
            }
        }
        let divided = areas.iter().zip(members).filter_map(|(area, members)| {
            let faces = members?;
            let faces: Vec<usize> = faces.iter().flat_map(|&p| group[p].faces.clone()).collect();
            let loops = area.iter().map(|&walk| walks[walk].edges.clone()).collect();
            (!faces.is_empty()).then_some(Part {
                faces,
                surface: surface.clone(),
                loops,
            })
        });
        Ok(divided.collect())
    }

    /// Follows the edges on a surface around all areas between them.
    ///
    /// Each edge is passed twice, with the area on the left.
    fn walks(&self, edges: &[usize], chart: &Chart) -> Result<Vec<Walk>, String> {
        let end = |edge: EdgeUse, side: usize| {
            let side = if edge.reversed { 1 - side } else { side };
            self.edges[edge.edge].vertices[side]
        };
        let turned = |edge: EdgeUse| EdgeUse {
            edge: edge.edge,
            reversed: !edge.reversed,
        };
        let uses = edges
            .iter()
            .flat_map(|&edge| [false, true].map(|reversed| EdgeUse { edge, reversed }));
        // Edges that leave each vertex, ordered counterclockwise.
        let mut leaving: HashMap<usize, Vec<(f64, EdgeUse)>> = HashMap::new();
        for current in uses.clone() {
            leaving
                .entry(end(current, 0))
                .or_default()
                .push((0.0, current));
        }
        for around in leaving.values_mut() {
            let lengths = around
                .iter()
                .map(|(_, e)| self.edges[e.edge].curve.length());
            let step = 1e-3 * lengths.fold(f64::INFINITY, f64::min);
            for (angle, current) in around.iter_mut() {
                // The direction at a small distance tells tangent curves apart.
                let curve = &self.edges[current.edge].curve;
                let start = if current.reversed { 1.0 } else { 0.0 };
                let [point, slope, _] = curve.evaluate(start);
                let shift = (step / norm(slope)).min(0.1);
                let near = curve.point((start - shift).abs());
                let from = chart.coordinates(point);
                let to = chart.coordinates_near(near, from);
                *angle = (to[1] - from[1]).atan2(to[0] - from[0]);
            }
            around.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        let mut visited: HashSet<(usize, bool)> = HashSet::new();
        let mut walks = Vec::new();
        for first in uses {
            if visited.contains(&(first.edge, first.reversed)) {
                continue;
            }
            let mut walk = Walk::default();
            let mut current = first;
            loop {
                if !visited.insert((current.edge, current.reversed)) {
                    return Err("edges cross each other".to_owned());
                }
                walk.edges.push(current);
                walk.vertices.insert(end(current, 0));
                let mut points = samples(&self.edges[current.edge].curve);
                if current.reversed {
                    points.reverse();
                }
                for point in points {
                    let position = match walk.path.last() {
                        Some(&last) => chart.coordinates_near(point, last),
                        None => chart.coordinates(point),
                    };
                    walk.path.push(position);
                }
                let back = turned(current);
                let around = &leaving[&end(back, 0)];
                let is_back =
                    |(_, e): &(f64, EdgeUse)| (e.edge, e.reversed) == (back.edge, back.reversed);
                let position = around.iter().position(is_back).expect("it leaves here");
                current = around[(position + around.len() - 1) % around.len()].1;
                if (current.edge, current.reversed) == (first.edge, first.reversed) {
                    break;
                }
            }
            let (start, last) = (walk.path[0], walk.path[walk.path.len() - 1]);
            if let Some(period) = chart.periods()[0] {
                walk.turns = ((last[0] - start[0]) / period).round() as i32;
            }
            let heights = walk.path.iter().map(|p| p[1]);
            walk.height = heights.sum::<f64>() / walk.path.len() as f64;
            walk.area = polygon_area(&walk.path);
            walks.push(walk);
        }
        Ok(walks)
    }
}

/// A closed path along edges, with an area on its left.
#[derive(Default)]
struct Walk {
    edges: Vec<EdgeUse>,
    vertices: HashSet<usize>,
    /// Points in the chart.
    path: Vec<Point2>,
    /// How often the path runs around a closed surface.
    turns: i32,
    /// Mean of the second coordinate.
    height: f64,
    area: f64,
}

impl Walk {
    /// Whether a path around a closed surface passes below a point.
    fn is_below(&self, point: Point2, period: f64) -> bool {
        let crossings = self
            .path
            .windows(2)
            .map(|ends| {
                let [a, b] = [ends[0], ends[1]];
                (-3..=3)
                    .map(|k| point[0] + f64::from(k) * period)
                    .filter(|&x| (a[0] > x) != (b[0] > x))
                    .filter(|x| a[1] + (x - a[0]) / (b[0] - a[0]) * (b[1] - a[1]) < point[1])
                    .count()
            })
            .sum::<usize>();
        crossings % 2 == 1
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
