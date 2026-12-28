//! Unions, differences and intersections of solids.
//!
//! Faces are divided where they intersect, and each part is kept or left out according to the
//! solids at its sides. The number of crossings of a ray with the boundary tells whether a solid
//! contains a point.

use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, distance, dot, scale, unit};
use weakform_geometry::{Body, Curve, Edge, Face, Frame, Solid, Surface};

use crate::curves::{Bounds, closest, crossings, passages, samples, self_crossings, stay_close};
use crate::intersect::{Pair, Piercing, lies_on, pierce};
use crate::join::Joiner;
use crate::parallel::parallel;
use crate::prepare::{Part, simplify};
use crate::region::{Place, Region};
use crate::undivide::undivide;

/// What belongs to any of several solids, as a single body.
pub fn union(name: &str, solids: &[&Solid]) -> Result<Solid, String> {
    combine(solids, &[name.to_owned()], &|inside| {
        inside.iter().any(Option::is_some).then_some(0)
    })
}

/// What belongs to the first solid but to none of the others, as a single body.
pub fn difference(name: &str, solids: &[&Solid]) -> Result<Solid, String> {
    combine(solids, &[name.to_owned()], &|inside| {
        let is_free = inside[1..].iter().all(Option::is_none);
        (inside[0].is_some() && is_free).then_some(0)
    })
}

/// What belongs to all solids, as a single body.
pub fn intersection(name: &str, solids: &[&Solid]) -> Result<Solid, String> {
    combine(solids, &[name.to_owned()], &|inside| {
        inside.iter().all(Option::is_some).then_some(0)
    })
}

/// All bodies next to each other. Where they overlap, the first one remains.
pub fn together(solids: &[&Solid]) -> Result<Solid, String> {
    let mut names = Vec::new();
    let mut starts = Vec::new();
    for solid in solids {
        starts.push(names.len());
        names.extend(solid.bodies.iter().map(|body| body.name.clone()));
        if solid.bodies.is_empty() {
            names.push("solid".to_owned());
        }
    }
    combine(solids, &names, &|inside| {
        let mut bodies = inside.iter().zip(&starts);
        bodies.find_map(|(body, start)| Some(start + (*body)?))
    })
}

/// The least thickness of a body and distance of curves, relative to the tolerance.
pub(crate) const THINNEST: f64 = 4.0;

/// Divides space along the faces of some solids and chooses what each place becomes.
///
/// `select` gets the body of each solid to which a place belongs, and returns the index
/// of the name of the body that it becomes. Faces keep their names.
pub fn combine(
    solids: &[&Solid],
    names: &[String],
    select: &dyn Fn(&[Option<usize>]) -> Option<usize>,
) -> Result<Solid, String> {
    for solid in solids {
        solid.validate()?;
    }
    let (all, owners) = collect(solids);
    let mut body_of = vec![0; all.faces.len()];
    for (index, body) in all.bodies.iter().enumerate() {
        body.faces.iter().for_each(|&face| body_of[face] = index);
    }
    let sizes = solids.iter().map(|solid| solid.diagonal());
    let smallest = sizes.fold(f64::INFINITY, f64::min);
    let size = all.diagonal();
    let tolerance = (1e-6 * smallest).max(1e-9 * size);

    let mut joiner = Joiner::new(simplify(&all), &body_of, tolerance);
    let regions = joiner
        .parts
        .iter()
        .map(|part| {
            let name = &all.faces[part.faces[0]].name;
            Region::new(&part.surface, &part.loops, &joiner.edges, tolerance)
                .map_err(|error| format!("{name}: {error}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let boxes: Vec<Bounds> = joiner
        .parts
        .iter()
        .map(|part| surroundings(part, &joiner.edges, tolerance))
        .collect();
    let bodies: Vec<Shell> = (0..all.bodies.len())
        .map(|body| {
            let is_part = |&part: &usize| {
                let faces = &joiner.parts[part].faces;
                faces.iter().any(|&face| body_of[face] == body)
            };
            Shell {
                parts: (0..regions.len()).filter(is_part).collect(),
            }
        })
        .collect();

    let mut cutter = Cutter {
        joiner: &mut joiner,
        regions: &regions,
        boxes: &boxes,
        curves: Vec::new(),
    };
    cutter.cut(&body_of);
    let (prepared, samples) = joiner.divide(&body_of, true)?;

    let probe = Probe {
        regions: &regions,
        boxes: &boxes,
        reach: 2.0 * size,
        tolerance,
    };
    let mut faces: Vec<Vec<(usize, Face)>> = vec![Vec::new(); names.len()];
    let places = parallel(samples.len(), |index| {
        let part = &prepared.parts[index];
        let own: HashSet<usize> = part.faces.iter().map(|&face| body_of[face]).collect();
        // Another body may touch the part at some of the samples, where its sides are not
        // clear.
        let touches = |&&sample: &&Point| {
            let mut others = bodies.iter().enumerate();
            others.any(|(body, shell)| !own.contains(&body) && probe.touches(shell, sample))
        };
        let (doubtful, clear): (Vec<&Point>, Vec<&Point>) =
            samples[index].iter().partition(touches);
        let mut sides = Err(String::new());
        for &sample in clear.into_iter().chain(doubtful) {
            let normal = part.surface.signed_distance(sample).1;
            let around = bodies.iter().enumerate().map(|(index, body)| {
                let own_normal = own.contains(&index).then_some(normal);
                probe.sides(body, sample, own_normal).ok_or_else(|| {
                    let name = &all.bodies[index].name;
                    let limit = THINNEST * tolerance;
                    format!("\"{name}\" without enclosed volume, or thinner than {limit:.1e} m")
                })
            });
            sides = around.collect::<Result<Vec<_>, String>>();
            if sides.is_ok() {
                break;
            }
        }
        // The bodies on the side to which the normal points, and on the other side.
        let mut inside = [vec![None; solids.len()], vec![None; solids.len()]];
        for (&(solid, body), sides) in owners.iter().zip(sides?) {
            for (inside, is_inside) in inside.iter_mut().zip(sides) {
                if is_inside && inside[solid].is_none() {
                    inside[solid] = Some(body);
                }
            }
        }
        Ok::<_, String>(inside)
    });
    for (part, inside) in prepared.parts.iter().zip(places) {
        let targets = inside?.map(|inside| select(&inside));
        if targets[0] == targets[1] {
            continue;
        }
        for target in targets.into_iter().flatten() {
            let own_name = |&&face: &&usize| all.bodies[body_of[face]].name == names[target];
            let face = part.faces.iter().find(own_name).unwrap_or(&part.faces[0]);
            let own = Face {
                name: all.faces[*face].name.clone(),
                surface: part.surface.clone(),
                loops: part.loops.clone(),
                mesh_size: all.faces[*face].mesh_size,
            };
            faces[target].push((*face, own));
        }
    }
    let mut result = Solid {
        vertices: prepared.vertices,
        edges: prepared.edges,
        ..Solid::default()
    };
    let mut origins = Vec::new();
    for (name, faces) in names.iter().zip(faces) {
        if faces.is_empty() {
            return Err(format!("Empty result for \"{name}\""));
        }
        let first = result.faces.len();
        for (origin, face) in faces {
            origins.push(origin);
            result.faces.push(face);
        }
        result.bodies.push(Body {
            name: name.clone(),
            faces: (first..result.faces.len()).collect(),
        });
    }
    undivide(&mut result, &origins);
    remove_unused(&mut result);
    result
        .validate()
        .map_err(|error| format!("Boolean operation failed: {error}"))?;
    Ok(result)
}

/// Puts all bodies into one solid and tells the solid of each body with its index there.
fn collect(solids: &[&Solid]) -> (Solid, Vec<(usize, usize)>) {
    let mut all = Solid::default();
    let mut owners = Vec::new();
    for (index, solid) in solids.iter().enumerate() {
        let (vertices, edges, faces) = (all.vertices.len(), all.edges.len(), all.faces.len());
        all.vertices.extend(&solid.vertices);
        all.edges.extend(solid.edges.iter().map(|edge| Edge {
            vertices: edge.vertices.map(|vertex| vertex + vertices),
            ..edge.clone()
        }));
        all.faces.extend(solid.faces.iter().map(|face| {
            let mut face = face.clone();
            let uses = face.loops.iter_mut().flatten();
            uses.for_each(|current| current.edge += edges);
            face
        }));
        if solid.bodies.is_empty() {
            all.bodies.push(Body {
                name: "solid".to_owned(),
                faces: (faces..all.faces.len()).collect(),
            });
            owners.push((index, 0));
        }
        for (number, body) in solid.bodies.iter().enumerate() {
            all.bodies.push(Body {
                name: body.name.clone(),
                faces: body.faces.iter().map(|face| face + faces).collect(),
            });
            owners.push((index, number));
        }
    }
    (all, owners)
}

fn remove_unused(solid: &mut Solid) {
    let mut edges = HashMap::default();
    let mut vertices = HashMap::default();
    let (mut new_edges, mut new_vertices) = (Vec::new(), Vec::new());
    let uses = solid.faces.iter_mut().flat_map(|face| &mut face.loops);
    for current in uses.flatten() {
        current.edge = *edges.entry(current.edge).or_insert_with(|| {
            let mut edge = solid.edges[current.edge].clone();
            edge.vertices = edge.vertices.map(|vertex| {
                *vertices.entry(vertex).or_insert_with(|| {
                    new_vertices.push(solid.vertices[vertex]);
                    new_vertices.len() - 1
                })
            });
            new_edges.push(edge);
            new_edges.len() - 1
        });
    }
    solid.edges = new_edges;
    solid.vertices = new_vertices;
}

/// The angle by which a curve goes around the axis of a frame.
fn turn_around(frame: &Frame, curve: &Curve) -> f64 {
    let angles: Vec<f64> = samples(curve)
        .into_iter()
        .map(|point| {
            let [x, y, _] = frame.local(point);
            y.atan2(x)
        })
        .collect();
    let changes = angles.windows(2).map(|ends| {
        let change = ends[1] - ends[0];
        change - TAU * (change / TAU).round()
    });
    changes.sum()
}

/// A box around a part, including where it bulges beyond its boundary.
fn surroundings(part: &Part, edges: &[Edge], tolerance: f64) -> Bounds {
    let margin = 20.0 * tolerance;
    let boxes: Vec<Bounds> = part
        .loops
        .iter()
        .flatten()
        .map(|current| Bounds::of_curve(&edges[current.edge].curve, margin))
        .collect();
    let mut points: Vec<Point> = boxes.iter().flat_map(|b| [b.low, b.high]).collect();
    let around = |frame: &Frame, radius: f64, heights: [f64; 2]| {
        let corners = (0..8).map(|i| {
            let sign = |bit: usize| if i >> bit & 1 == 0 { -radius } else { radius };
            frame.global([sign(0), sign(1), heights[i >> 2]])
        });
        corners.collect::<Vec<Point>>()
    };
    let ends = part.loops.iter().flatten().flat_map(|current| {
        let curve = &edges[current.edge].curve;
        (0..=16).map(|i| curve.point(f64::from(i) / 16.0))
    });
    match &part.surface {
        Surface::Plane(_) => {}
        Surface::Cylinder { frame, radius } => {
            let heights = ends.map(|p| frame.local(p)[2]);
            let low = heights.clone().fold(f64::INFINITY, f64::min);
            let high = heights.fold(f64::NEG_INFINITY, f64::max);
            points.extend(around(frame, *radius, [low, high]));
        }
        Surface::Cone(cone) => {
            // Narrower places are inside of the box around the wider ones.
            let heights = ends.map(|p| cone.frame.local(p)[2]);
            let high = heights.clone().fold(f64::NEG_INFINITY, f64::max);
            let tip = cone.frame.local(cone.tip())[2];
            let low = heights.fold(f64::INFINITY, f64::min).max(tip);
            let around_axis = part.loops.iter().filter(|path| {
                let turns = path.iter().map(|current| {
                    let turn = turn_around(&cone.frame, &edges[current.edge].curve);
                    if current.reversed { -turn } else { turn }
                });
                turns.sum::<f64>().abs() > PI
            });
            // A single loop around the axis does not keep the face away from the tip.
            let low = if around_axis.count() == 1 { tip } else { low };
            let radius = cone.radius + high * cone.half_angle.tan();
            points.extend(around(&cone.frame, radius, [low, high]));
        }
        Surface::Sphere { frame, radius } => {
            points.extend(around(frame, *radius, [-radius, *radius]));
        }
        Surface::Torus {
            frame,
            major,
            minor,
        } => points.extend(around(frame, major + minor, [-minor, *minor])),
        Surface::Patch(patch) => points.extend(patch.samples()),
    }
    let margin = match &part.surface {
        Surface::Patch(patch) => {
            // Samples can miss the highest places.
            let samples = Bounds::new(patch.samples().collect::<Vec<_>>().iter(), 0.0);
            0.05 * distance(samples.low, samples.high)
        }
        _ => margin,
    };
    Bounds::new(points.iter(), margin)
}

/// A curve in which two parts intersect.
struct Cut {
    curve: Curve,
    parts: [usize; 2],
}

/// Adds the curves in which parts of different bodies intersect.
struct Cutter<'a> {
    joiner: &'a mut Joiner,
    regions: &'a [Region],
    boxes: &'a [Bounds],
    curves: Vec<Cut>,
}

impl Cutter<'_> {
    fn cut(&mut self, body_of: &[usize]) {
        let tolerance = self.joiner.tolerance;
        let bodies: Vec<BTreeSet<usize>> = self
            .joiner
            .parts
            .iter()
            .map(|part| part.faces.iter().map(|&face| body_of[face]).collect())
            .collect();
        let edge_boxes: Vec<Bounds> = self
            .joiner
            .edges
            .iter()
            .map(|edge| Bounds::of_curve(&edge.curve, tolerance))
            .collect();
        let parts = &self.joiner.parts;
        let mut pairs: Vec<[usize; 2]> = Vec::new();
        for a in 0..parts.len() {
            pairs.extend((0..a).map(|b| [a, b]).filter(|&[a, b]| {
                bodies[a].is_disjoint(&bodies[b])
                    && self.boxes[a].overlaps(&self.boxes[b])
                    && !self.joiner.on_same_surface(&parts[a], &parts[b])
            }));
        }
        let edges: Vec<BTreeSet<usize>> = parts
            .iter()
            .map(|part| part.loops.iter().flatten().map(|u| u.edge).collect())
            .collect();
        // Edges that can meet a part, with this part.
        let mut meetings: BTreeSet<(usize, usize)> = BTreeSet::new();
        for &[a, b] in &pairs {
            for (part, other) in [(a, b), (b, a)] {
                let near = edges[part].difference(&edges[other]);
                let near = near.filter(|&&edge| edge_boxes[edge].overlaps(&self.boxes[other]));
                meetings.extend(near.map(|&edge| (edge, other)));
            }
        }
        let meetings: Vec<(usize, usize)> = meetings.into_iter().collect();
        let found = parallel(meetings.len(), |i| self.piercings(meetings[i]));
        let mut splits: Vec<Vec<(f64, usize)>> = vec![Vec::new(); self.joiner.edges.len()];
        // Edges that run along the surface of another part.
        let mut along: Vec<(usize, usize)> = Vec::new();
        let mut vertices: HashMap<(usize, usize), Option<Vec<usize>>> = HashMap::default();
        for (meeting, piercings) in meetings.into_iter().zip(found) {
            if piercings.is_none() {
                along.push(meeting);
            }
            let edge = meeting.0;
            let own = piercings.map(|piercings| self.vertices(edge, piercings, &mut splits[edge]));
            vertices.insert(meeting, own);
        }
        let curves = parallel(pairs.len(), |i| {
            let [a, b] = pairs[i];
            let mut seeds: Vec<usize> = Vec::new();
            let mut known: Vec<Curve> = Vec::new();
            for (part, other) in [(a, b), (b, a)] {
                for &edge in &edges[part] {
                    let is_shared = edges[other].contains(&edge);
                    match vertices.get(&(edge, other)) {
                        Some(Some(vertices)) if !is_shared => seeds.extend(vertices),
                        None if !is_shared => {}
                        _ => known.push(self.joiner.edges[edge].curve.clone()),
                    }
                }
            }
            self.intersect(pairs[i], &seeds, known)
        });
        self.curves = curves.into_iter().flatten().collect();

        let pieces = self.joiner.split_edges(splits);
        for (edge, part) in along {
            for piece in &pieces[edge] {
                let middle = self.joiner.edges[piece.edge].curve.point(0.5);
                if self.regions[part].locate(middle) == Place::Inside {
                    self.joiner.inner[part].insert(piece.edge);
                }
            }
        }
        self.add_curves();
        self.joiner.connect_edges();
    }

    /// The places where an edge meets a part, or `None` if it runs along its surface.
    fn piercings(&self, (edge, part): (usize, usize)) -> Option<Vec<Piercing>> {
        let tolerance = self.joiner.tolerance;
        let curve = &self.joiner.edges[edge].curve;
        let region = &self.regions[part];
        if lies_on(curve, &region.surface, tolerance) {
            return None;
        }
        let mut piercings = pierce(curve, &region.surface, tolerance);
        piercings
            .retain(|piercing| region.locate(curve.point(piercing.parameter)) != Place::Outside);
        Some(piercings)
    }

    /// The vertices at places on an edge. New ones are added to those that split it.
    fn vertices(
        &mut self,
        edge: usize,
        piercings: Vec<Piercing>,
        splits: &mut Vec<(f64, usize)>,
    ) -> Vec<usize> {
        let tolerance = self.joiner.tolerance;
        let Edge {
            curve, vertices, ..
        } = self.joiner.edges[edge].clone();
        let mut result = Vec::new();
        for Piercing { parameter, touches } in piercings {
            let point = curve.point(parameter);
            let end = vertices
                .into_iter()
                .find(|&vertex| distance(self.joiner.vertices[vertex], point) <= 10.0 * tolerance);
            if let Some(end) = end {
                result.push(end);
            } else if !touches {
                let vertex = self.joiner.vertex_at(point);
                if splits.iter().all(|&(_, other)| other != vertex) {
                    splits.push((parameter, vertex));
                }
                result.push(vertex);
            }
        }
        result
    }

    /// Finds the curves in which two parts intersect besides those that are known.
    fn intersect(&self, parts: [usize; 2], vertices: &[usize], mut known: Vec<Curve>) -> Vec<Cut> {
        let tolerance = self.joiner.tolerance;
        let regions = parts.map(|part| &self.regions[part]);
        let [a, b] = parts.map(|part| self.boxes[part]);
        let mut bounds = Bounds {
            low: [0, 1, 2].map(|i| a.low[i].max(b.low[i])),
            high: [0, 1, 2].map(|i| a.high[i].min(b.high[i])),
        };
        let margin = 0.01 * distance(bounds.low, bounds.high) + 20.0 * tolerance;
        bounds.low = bounds.low.map(|x| x - margin);
        bounds.high = bounds.high.map(|x| x + margin);
        let pair = Pair {
            surfaces: regions.map(|region| &region.surface),
            bounds,
            tolerance,
        };
        let mut seeds: Vec<Point> = vertices
            .iter()
            .map(|&vertex| self.joiner.vertices[vertex])
            .collect();
        seeds.extend(pair.seeds(regions));
        let mut cuts = Vec::new();
        for seed in seeds {
            let is_known = |curve: &Curve| closest(curve, seed).1 <= 10.0 * tolerance;
            if known.iter().any(is_known) {
                continue;
            }
            if let Some(curve) = pair.trace(seed) {
                known.push(curve.clone());
                cuts.push(Cut { curve, parts });
            }
        }
        cuts
    }

    /// Adds vertices where new curves only touch the boundaries of their parts.
    fn add_contacts(&mut self, curves: &[Cut], boxes: &[Bounds]) {
        let tolerance = self.joiner.tolerance;
        for (cut, bounds) in curves.iter().zip(boxes) {
            let loops = cut
                .parts
                .iter()
                .flat_map(|&part| &self.joiner.parts[part].loops);
            let border: BTreeSet<usize> = loops.flatten().map(|current| current.edge).collect();
            for edge in border {
                let other = self.joiner.edges[edge].curve.clone();
                if !bounds.overlaps(&Bounds::of_curve(&other, tolerance)) {
                    continue;
                }
                for [t, _] in crossings(&cut.curve, &other, tolerance) {
                    let point = cut.curve.point(t);
                    let mut parts = cut.parts.iter();
                    if parts.all(|&part| self.regions[part].locate(point) != Place::Outside) {
                        self.add_contact([&cut.curve, &other], t);
                    }
                }
            }
        }
    }

    /// Adds a vertex where a curve crosses or touches another one, unless there is one at the
    /// same contact.
    fn add_contact(&mut self, [curve, other]: [&Curve; 2], t: f64) {
        let tolerance = self.joiner.tolerance;
        let is_known = |&vertex: &Point| {
            let known = passages(curve, vertex, 10.0 * tolerance);
            known
                .into_iter()
                .any(|known| stay_close(curve, other, [known, t], tolerance))
        };
        if !self.joiner.vertices.iter().any(is_known) {
            self.joiner.vertex_at(curve.point(t));
        }
    }

    /// Divides the new curves where they meet anything, and adds the pieces that belong
    /// to both of their parts.
    fn add_curves(&mut self) {
        let tolerance = self.joiner.tolerance;
        let curves = std::mem::take(&mut self.curves);
        let boxes: Vec<Bounds> = curves
            .iter()
            .map(|cut| Bounds::of_curve(&cut.curve, tolerance))
            .collect();
        for (i, first) in curves.iter().enumerate() {
            for (j, second) in curves[..i].iter().enumerate() {
                let is_shared = first.parts.iter().any(|part| second.parts.contains(part));
                if !is_shared || !boxes[i].overlaps(&boxes[j]) {
                    continue;
                }
                for [t, _] in crossings(&first.curve, &second.curve, tolerance) {
                    let point = first.curve.point(t);
                    let mut parts = first.parts.iter().chain(&second.parts);
                    if parts.all(|&part| self.regions[part].locate(point) != Place::Outside) {
                        self.add_contact([&first.curve, &second.curve], t);
                    }
                }
            }
        }
        for cut in &curves {
            // Where surfaces touch, the curve in which they intersect can cross itself.
            for t in self_crossings(&cut.curve, tolerance) {
                let point = cut.curve.point(t);
                let mut parts = cut.parts.iter();
                if parts.all(|&part| self.regions[part].locate(point) != Place::Outside) {
                    self.joiner.vertex_at(point);
                }
            }
        }
        self.add_contacts(&curves, &boxes);
        for (cut, bounds) in curves.iter().zip(&boxes) {
            let curve = &cut.curve;
            let start = curve.point(0.0);
            let is_closed = distance(start, curve.point(1.0)) <= tolerance;
            let mut stops: Vec<(f64, usize)> = Vec::new();
            for (vertex, &point) in self.joiner.vertices.iter().enumerate() {
                if !bounds.contains(point) {
                    continue;
                }
                for t in passages(curve, point, 10.0 * tolerance) {
                    if is_closed && distance(curve.point(t), start) <= 10.0 * tolerance {
                        if stops.iter().all(|stop| stop.0 > 0.0 || stop.1 != vertex) {
                            stops.extend([(0.0, vertex), (1.0, vertex)]);
                        }
                    } else {
                        stops.push((t, vertex));
                    }
                }
            }
            stops.sort_by(|a, b| a.0.total_cmp(&b.0));
            if is_closed && stops.first().is_none_or(|stop| stop.0 > 0.0) {
                match (curve, stops.first().copied()) {
                    // An arc can start anywhere.
                    (Curve::Arc { .. }, Some((t, vertex))) => stops.push((t + 1.0, vertex)),
                    _ => {
                        self.joiner.vertices.push(start);
                        let vertex = self.joiner.vertices.len() - 1;
                        stops.insert(0, (0.0, vertex));
                        stops.push((1.0, vertex));
                    }
                }
            }
            for ends in stops.windows(2) {
                let ((from, start), (to, end)) = (ends[0], ends[1]);
                let piece = curve.part(from, to);
                if piece.length() <= 10.0 * tolerance {
                    continue;
                }
                let middle = piece.point(0.5);
                let mut parts = cut.parts.iter();
                if parts.any(|&part| self.regions[part].locate(middle) == Place::Outside) {
                    continue;
                }
                let edge = self.joiner.edges.len();
                self.joiner.edges.push(Edge {
                    curve: piece,
                    vertices: [start, end],
                    mesh_size: None,
                });
                self.joiner.origins.push(None);
                for part in cut.parts {
                    self.joiner.inner[part].insert(edge);
                }
            }
        }
    }
}

/// The parts around a body.
struct Shell {
    parts: Vec<usize>,
}

/// Finds out which bodies contain a point.
struct Probe<'a> {
    regions: &'a [Region],
    boxes: &'a [Bounds],
    /// Length that leads out of all bodies.
    reach: f64,
    tolerance: f64,
}

impl Probe<'_> {
    /// Whether a point is on the boundary of a body.
    fn touches(&self, body: &Shell, point: Point) -> bool {
        body.parts.iter().any(|&part| {
            let region = &self.regions[part];
            self.boxes[part].contains(point)
                && region.surface.signed_distance(point).0.abs() <= 100.0 * self.tolerance
                && region.locate(point) != Place::Outside
        })
    }

    /// Whether a body contains the places next to a point of a face, on the side to
    /// which its normal points and on the other side.
    ///
    /// The normal is only given if the face belongs to the body. Returns `None` if this
    /// depends on the direction of the search, so that the body is not closed.
    fn sides(&self, body: &Shell, point: Point, normal: Option<Point>) -> Option<[bool; 2]> {
        // Directions without any regularity.
        const DIRECTIONS: [Point; 12] = [
            [0.357, 0.841, 0.407],
            [-0.673, 0.211, 0.709],
            [0.143, -0.587, 0.797],
            [0.911, 0.277, -0.307],
            [-0.419, -0.863, -0.283],
            [0.523, -0.227, -0.821],
            [-0.187, 0.461, -0.867],
            [0.761, -0.613, 0.211],
            [-0.887, -0.133, 0.443],
            [0.239, 0.971, -0.067],
            [-0.557, 0.733, -0.391],
            [0.071, -0.179, 0.981],
        ];
        let mut reliable = Vec::new();
        for direction in DIRECTIONS {
            let direction = unit(direction).expect("it is not zero");
            let slope = normal.map(|normal| dot(direction, normal));
            if slope.is_some_and(|slope| slope.abs() < 0.1) {
                continue;
            }
            let (count, is_reliable) = self.crossings(body, point, direction, slope.is_some());
            if !is_reliable {
                continue;
            }
            let ahead = count % 2 == 1;
            reliable.push(match slope {
                Some(slope) if slope > 0.0 => [ahead, !ahead],
                Some(_) => [!ahead, ahead],
                None => [ahead; 2],
            });
            if reliable.len() == 2 {
                break;
            }
        }
        let first = *reliable.first()?;
        reliable
            .iter()
            .all(|&other| other == first)
            .then_some(first)
    }

    /// How often a ray crosses the boundary of a body, and whether this is certain.
    fn crossings(
        &self,
        body: &Shell,
        start: Point,
        direction: Point,
        is_on_boundary: bool,
    ) -> (usize, bool) {
        let near = 100.0 * self.tolerance;
        let (mut count, mut is_reliable) = (0, true);
        for &part in &body.parts {
            let Some([from, to]) = passage(&self.boxes[part], start, direction) else {
                continue;
            };
            let region = &self.regions[part];
            let starts_here = is_on_boundary
                && region.surface.signed_distance(start).0.abs() <= 2.0 * self.tolerance;
            // Crossings close to each other are only found on short pieces.
            let mut stops = vec![from, to.min(self.reach)];
            while stops[1] - from > near && stops.len() < 6 {
                stops.insert(1, from + (stops[1] - from) / 16.0);
            }
            for ends in stops.windows(2) {
                let [low, high] = [ends[0], ends[1]];
                let ray = Curve::Line {
                    start: add(start, scale(direction, low)),
                    end: add(start, scale(direction, high)),
                };
                for Piercing { parameter, touches } in pierce(&ray, &region.surface, self.tolerance)
                {
                    let way = low + parameter * (high - low);
                    if starts_here && way <= near {
                        // This is where the ray starts, or a second crossing after it.
                        is_reliable &= way <= 0.2 * near;
                        continue;
                    }
                    match region.locate(ray.point(parameter)) {
                        Place::Outside => {}
                        Place::Inside if !touches => count += 1,
                        _ => is_reliable = false,
                    }
                }
            }
        }
        (count, is_reliable)
    }
}

/// The distances between which a ray is in a box, if it reaches it.
fn passage(bounds: &Bounds, start: Point, direction: Point) -> Option<[f64; 2]> {
    let (mut from, mut to) = (0.0_f64, f64::INFINITY);
    for i in 0..3 {
        let ends = [bounds.low[i], bounds.high[i]].map(|x| (x - start[i]) / direction[i]);
        from = from.max(ends[0].min(ends[1]));
        to = to.min(ends[0].max(ends[1]));
    }
    (from < to).then_some([from, to])
}
