//! Finds the regions that curves in a plane enclose.

use std::f64::consts::TAU;

use weakform_geometry::Curve;
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub};

use crate::{DxfError, Piece, SAME_POINT, distance_to_curve};

/// Curves that meet at smaller angles than this are tangent.
const TANGENT: f64 = 1e-3;

/// A part of a curve that meets others only at its ends.
pub(crate) struct ArrangedEdge {
    pub layer: String,
    pub curve: Curve,
    pub vertices: [usize; 2],
}

pub(crate) struct Arrangement {
    pub vertices: Vec<Point>,
    pub edges: Vec<ArrangedEdge>,
    /// The diagonal of the drawing.
    pub size: f64,
    /// Where curves end that do not enclose anything.
    pub open: Vec<Point>,
}

pub(crate) struct Region {
    /// Edges of the outline and of the holes, each in order.
    pub loops: Vec<Vec<usize>>,
    /// Whether the region is inside of an odd number of outlines.
    pub is_hole: bool,
    polygons: Vec<Vec<Point>>,
}

impl Region {
    pub fn contains(&self, point: Point) -> bool {
        is_inside(&self.polygons[0], point)
            && !self.polygons[1..].iter().any(|hole| is_inside(hole, point))
    }
}

/// How many straight parts follow a curve closely enough to find intersections.
pub(crate) fn sample_count(curve: &Curve) -> usize {
    match curve {
        Curve::Line { .. } => 1,
        Curve::Arc { sweep, .. } => (sweep.abs() / TAU * 48.0).ceil().max(4.0) as usize,
        _ => 200,
    }
}

fn samples(curve: &Curve, count: usize) -> Vec<Point> {
    let points = (0..=count).map(|i| curve.point(i as f64 / count as f64));
    points.collect()
}

fn bounds(points: &[Point]) -> [Point; 2] {
    let fold = |start: f64, f: fn(f64, f64) -> f64| {
        [0, 1, 2].map(|i| points.iter().map(|p| p[i]).fold(start, f))
    };
    [
        fold(f64::INFINITY, f64::min),
        fold(f64::NEG_INFINITY, f64::max),
    ]
}

/// Whether two boxes are closer than a distance.
fn are_close(a: &[Point; 2], b: &[Point; 2], gap: f64) -> bool {
    (0..2).all(|i| a[0][i] <= b[1][i] + gap && b[0][i] <= a[1][i] + gap)
}

fn is_inside(polygon: &[Point], [x, y, _]: Point) -> bool {
    let mut inside = false;
    for (i, a) in polygon.iter().enumerate() {
        let b = polygon[(i + 1) % polygon.len()];
        if (a[1] > y) != (b[1] > y) && x < a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
            inside = !inside;
        }
    }
    inside
}

/// A sampled curve with the parameters at which it is divided.
struct Sampled {
    points: Vec<Point>,
    /// Boxes around the straight parts, enlarged by the distance to the curve.
    boxes: Vec<[Point; 2]>,
    bounds: [Point; 2],
    cuts: Vec<f64>,
}

impl Sampled {
    fn new(curve: &Curve) -> Self {
        let count = sample_count(curve);
        let points = samples(curve, count);
        let boxes: Vec<[Point; 2]> = (0..count)
            .map(|i| {
                let middle = curve.point((i as f64 + 0.5) / count as f64);
                let chord = scale(add(points[i], points[i + 1]), 0.5);
                let bulge = 2.0 * distance(middle, chord);
                let [low, high] = bounds(&points[i..i + 2]);
                [low.map(|x| x - bulge), high.map(|x| x + bulge)]
            })
            .collect();
        let corners: Vec<Point> = boxes.iter().flatten().copied().collect();
        Sampled {
            bounds: bounds(&corners),
            cuts: vec![0.0, 1.0],
            points,
            boxes,
        }
    }
}

/// Parameters at which two curves are closest near a first guess, and the distance.
fn meet(a: &Curve, b: &Curve, mut t: f64, mut s: f64) -> (f64, f64, f64) {
    let gap = |t: f64, s: f64| distance(a.point(t), b.point(s));
    let mut best = gap(t, s);
    let mut damping = 1e-3;
    for _ in 0..200 {
        let [p, dp, _] = a.evaluate(t);
        let [q, dq, _] = b.evaluate(s);
        let r = sub(q, p);
        // Damped least squares for `p + dp x = q + dq y`.
        let [aa, bb, ab] = [dot(dp, dp), dot(dq, dq), -dot(dp, dq)];
        let [f, g] = [dot(dp, r), -dot(dq, r)];
        let [m, n] = [aa * (1.0 + damping), bb * (1.0 + damping)];
        let determinant = m * n - ab * ab;
        if determinant <= 0.0 {
            break;
        }
        let x = (t + (n * f - ab * g) / determinant).clamp(0.0, 1.0);
        let y = (s + (m * g - ab * f) / determinant).clamp(0.0, 1.0);
        let new = gap(x, y);
        if new < best {
            let is_done = (x - t).abs() + (y - s).abs() < 1e-14;
            (t, s, best) = (x, y, new);
            damping = (damping * 0.1).max(1e-12);
            if is_done {
                break;
            }
        } else {
            damping *= 10.0;
            if damping > 1e6 {
                break;
            }
        }
    }
    (t, s, best)
}

/// Whether the curves run along each other next to a common point.
fn overlap(a: &Curve, b: &Curve, t: f64, size: f64) -> bool {
    let step = 0.01 * size / norm(a.evaluate(t)[1]).max(1e-300);
    [t - step.min(0.1), t + step.min(0.1)]
        .into_iter()
        .filter(|t| (0.0..=1.0).contains(t))
        .any(|t| distance_to_curve(b, a.point(t)).1 < 1.5 * SAME_POINT * size)
}

/// Pairs of parameters at which two curves cross or touch away from their ends.
fn intersections(
    [a, b]: [&Curve; 2],
    [first, second]: [&Sampled; 2],
    size: f64,
) -> Vec<(f64, f64)> {
    let tolerance = SAME_POINT * size;
    let mut found: Vec<(f64, f64)> = Vec::new();
    // Tangent curves are close along some length. Only the closest point counts.
    let mut touching: Vec<(f64, f64, f64)> = Vec::new();
    for (i, x) in first.boxes.iter().enumerate() {
        if !are_close(x, &second.bounds, tolerance) {
            continue;
        }
        for (j, y) in second.boxes.iter().enumerate() {
            if !are_close(x, y, tolerance) {
                continue;
            }
            let t = (i as f64 + 0.5) / first.boxes.len() as f64;
            let s = (j as f64 + 0.5) / second.boxes.len() as f64;
            let (t, s, gap) = meet(a, b, t, s);
            if gap > tolerance {
                continue;
            }
            let [u, v] = [a.evaluate(t)[1], b.evaluate(s)[1]];
            if cross(u, v)[2].abs() > TANGENT * norm(u) * norm(v) {
                found.push((t, s));
            } else if !overlap(a, b, t, size) {
                let position = a.point(t);
                let near = touching
                    .iter_mut()
                    .find(|(other, _, _)| distance(a.point(*other), position) < 0.01 * size);
                match near {
                    Some(other) if gap < other.2 => *other = (t, s, gap),
                    Some(_) => {}
                    None => touching.push((t, s, gap)),
                }
            }
        }
    }
    found.extend(touching.into_iter().map(|(t, s, _)| (t, s)));
    found
}

/// The part of a curve between two parameters.
fn part(curve: &Curve, from: f64, to: f64, ends: [Point; 2]) -> Curve {
    match curve {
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
            start: start + from * (end - start),
            end: start + to * (end - start),
        },
        _ => Curve::Line {
            start: ends[0],
            end: ends[1],
        },
    }
}

/// A closed path of directed edges and the points along it.
struct Path {
    edges: Vec<usize>,
    polygon: Vec<Point>,
    area: f64,
}

impl Arrangement {
    pub fn new(pieces: Vec<Piece>) -> Result<Self, DxfError> {
        let mut sampled: Vec<Sampled> = pieces.iter().map(|p| Sampled::new(&p.curve)).collect();
        let corners: Vec<Point> = sampled.iter().flat_map(|s| s.points.clone()).collect();
        let [low, high] = bounds(&corners);
        let size = distance(low, high);
        if size == 0.0 || !size.is_finite() {
            return Err(DxfError::Invalid("the drawing has no extent".to_owned()));
        }
        let tolerance = SAME_POINT * size;

        for i in 0..pieces.len() {
            for j in 0..i {
                if !are_close(&sampled[i].bounds, &sampled[j].bounds, tolerance) {
                    continue;
                }
                let curves = [i, j].map(|k| &pieces[k].curve);
                for (t, s) in intersections(curves, [&sampled[i], &sampled[j]], size) {
                    sampled[i].cuts.push(t);
                    sampled[j].cuts.push(s);
                }
                for (one, other) in [(i, j), (j, i)] {
                    for end in [0.0, 1.0] {
                        let point = pieces[one].curve.point(end);
                        let (t, gap) = distance_to_curve(&pieces[other].curve, point);
                        if gap < tolerance {
                            sampled[other].cuts.push(t);
                        }
                    }
                }
            }
        }

        let mut arrangement = Arrangement {
            vertices: Vec::new(),
            edges: Vec::new(),
            size,
            open: Vec::new(),
        };
        for (piece, mut sampled) in pieces.into_iter().zip(sampled) {
            sampled.cuts.sort_by(f64::total_cmp);
            let mut last: Option<(f64, usize)> = None;
            for &t in &sampled.cuts {
                let vertex = arrangement.vertex(piece.curve.point(t));
                if let Some((from, start)) = last {
                    // Cuts at the same place belong together.
                    let middle = piece.curve.point((from + t) / 2.0);
                    let is_short = distance(middle, arrangement.vertices[start]) < 2.0 * tolerance;
                    if start == vertex && is_short {
                        continue;
                    }
                    let ends = [start, vertex].map(|v| arrangement.vertices[v]);
                    arrangement.add_edge(ArrangedEdge {
                        layer: piece.layer.clone(),
                        curve: part(&piece.curve, from, t, ends),
                        vertices: [start, vertex],
                    });
                }
                last = Some((t, vertex));
            }
        }
        arrangement.remove_open_curves();
        Ok(arrangement)
    }

    fn vertex(&mut self, point: Point) -> usize {
        let tolerance = 2.0 * SAME_POINT * self.size;
        let known = self
            .vertices
            .iter()
            .position(|&other| distance(other, point) < tolerance);
        known.unwrap_or_else(|| {
            self.vertices.push(point);
            self.vertices.len() - 1
        })
    }

    /// Adds an edge unless it is drawn twice.
    fn add_edge(&mut self, edge: ArrangedEdge) {
        let middle = edge.curve.point(0.5);
        let [a, b] = edge.vertices;
        let is_known = self.edges.iter().any(|other| {
            (other.vertices == [a, b] || other.vertices == [b, a])
                && distance_to_curve(&other.curve, middle).1 < 2.0 * SAME_POINT * self.size
        });
        if !is_known {
            self.edges.push(edge);
        }
    }

    /// The edge closest to a point, and its distance.
    pub fn nearest_edge(&self, point: Point) -> (usize, f64) {
        let gaps = self
            .edges
            .iter()
            .map(|edge| distance_to_curve(&edge.curve, point).1);
        let nearest = gaps.enumerate().min_by(|a, b| a.1.total_cmp(&b.1));
        nearest.unwrap_or((0, f64::INFINITY))
    }

    /// Paths around all regions with the region on the left. An edge `i` is `2 i` in its
    /// own direction and `2 i + 1` in the other one.
    fn paths(&self) -> Vec<Vec<usize>> {
        let mut leaving: Vec<Vec<usize>> = vec![Vec::new(); self.vertices.len()];
        for (index, edge) in self.edges.iter().enumerate() {
            leaving[edge.vertices[0]].push(2 * index);
            leaving[edge.vertices[1]].push(2 * index + 1);
        }
        let mut next = vec![0; 2 * self.edges.len()];
        for (vertex, leaving) in leaving.iter().enumerate() {
            // The order of the edges on a small circle, as some may start in the same
            // direction.
            let center = self.vertices[vertex];
            let along = |half: usize, t: f64| {
                let t = if half.is_multiple_of(2) { t } else { 1.0 - t };
                self.edges[half / 2].curve.point(t)
            };
            let reach = |half: usize| {
                let gaps = (1..=16).map(|i| distance(along(half, f64::from(i) / 32.0), center));
                gaps.fold(0.0, f64::max)
            };
            let radius = 0.2
                * leaving
                    .iter()
                    .map(|&h| reach(h))
                    .fold(f64::INFINITY, f64::min);
            let angle = |half: usize| {
                let outside = (1..=64)
                    .map(|i| f64::from(i) / 128.0)
                    .find(|&t| distance(along(half, t), center) >= radius);
                let mut high = outside.unwrap_or(0.5);
                let mut low = high - 1.0 / 128.0;
                for _ in 0..50 {
                    let middle = (low + high) / 2.0;
                    if distance(along(half, middle), center) < radius {
                        low = middle;
                    } else {
                        high = middle;
                    }
                }
                let direction = sub(along(half, high), center);
                direction[1].atan2(direction[0])
            };
            let mut order: Vec<(f64, usize)> = leaving.iter().map(|&h| (angle(h), h)).collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (i, &(_, half)) in order.iter().enumerate() {
                let before = order[(i + order.len() - 1) % order.len()].1;
                next[half ^ 1] = before;
            }
        }
        let mut is_used = vec![false; next.len()];
        let mut paths = Vec::new();
        for start in 0..next.len() {
            let mut path = Vec::new();
            let mut half = start;
            while !is_used[half] {
                is_used[half] = true;
                path.push(half);
                half = next[half];
            }
            if !path.is_empty() {
                paths.push(path);
            }
        }
        paths
    }

    /// Removes edges that have the same region on both sides.
    fn remove_open_curves(&mut self) {
        let mut sides = vec![0; 2 * self.edges.len()];
        for (index, path) in self.paths().iter().enumerate() {
            for &half in path {
                sides[half] = index;
            }
        }
        let mut uses = vec![0; self.vertices.len()];
        for edge in &self.edges {
            for vertex in edge.vertices {
                uses[vertex] += 1;
            }
        }
        let mut is_open = sides.chunks(2).map(|pair| pair[0] == pair[1]);
        let open = &mut self.open;
        let vertices = &self.vertices;
        self.edges.retain(|edge| {
            let remove = is_open.next() == Some(true);
            if remove {
                let ends = edge.vertices.into_iter().filter(|&v| uses[v] == 1);
                open.extend(ends.map(|v| vertices[v]));
            }
            !remove
        });
    }

    /// All enclosed regions, beginning with the largest one.
    pub fn regions(&self) -> Vec<Region> {
        // Curves that hang together.
        let mut parent: Vec<usize> = (0..self.vertices.len()).collect();
        fn root(parent: &mut [usize], mut v: usize) -> usize {
            while parent[v] != v {
                parent[v] = parent[parent[v]];
                v = parent[v];
            }
            v
        }
        for edge in &self.edges {
            let [a, b] = edge.vertices.map(|v| root(&mut parent, v));
            parent[a] = b;
        }
        type Grouped = Vec<(Path, usize)>;
        let (mut outlines, mut hulls): (Grouped, Grouped) = self
            .paths()
            .into_iter()
            .map(|path| {
                let group = root(&mut parent, self.edges[path[0] / 2].vertices[0]);
                (self.path(&path), group)
            })
            .partition(|(path, _)| path.area > 0.0);
        let largest = outlines.iter().map(|(p, _)| p.area).fold(0.0, f64::max);
        // Equal regions are sorted by their position, whatever the rounding.
        outlines.sort_by_cached_key(|(path, _)| {
            let [low, _] = bounds(&path.polygon);
            let [x, y] = [0, 1].map(|i| (low[i] / self.size * 1e5).round() as i64);
            (-(path.area / largest * 1e6).round() as i64, x, y)
        });
        // The smallest region around each group, which is the last one of the list.
        let around: Vec<Option<usize>> = hulls
            .iter()
            .map(|(hull, group)| {
                let point = self.edges[hull.edges[0]].curve.point(0.5);
                outlines.iter().rposition(|(outline, other)| {
                    other != group && is_inside(&outline.polygon, point)
                })
            })
            .collect();
        let depth = |mut group: usize| {
            let mut depth = 0;
            while let Some(hull) = hulls.iter().position(|(_, other)| *other == group)
                && let Some(outline) = around[hull]
            {
                group = outlines[outline].1;
                depth += 1;
            }
            depth
        };
        let mut regions: Vec<Region> = outlines
            .iter()
            .map(|(outline, group)| Region {
                loops: vec![outline.edges.clone()],
                polygons: vec![outline.polygon.clone()],
                is_hole: depth(*group) % 2 == 1,
            })
            .collect();
        for ((hull, _), around) in hulls.drain(..).zip(around) {
            if let Some(region) = around {
                regions[region].loops.push(hull.edges);
                regions[region].polygons.push(hull.polygon);
            }
        }
        regions
    }

    fn path(&self, halves: &[usize]) -> Path {
        let mut polygon = Vec::new();
        for half in halves {
            let curve = &self.edges[half / 2].curve;
            let count = match curve {
                Curve::Line { .. } => 1,
                _ => 8 * sample_count(curve),
            };
            let mut points = samples(curve, count);
            if half % 2 == 1 {
                points.reverse();
            }
            points.pop();
            polygon.extend(points);
        }
        let origin = polygon[0];
        let triangles = polygon.windows(2);
        let area = triangles.map(|p| cross(sub(p[0], origin), sub(p[1], origin))[2] / 2.0);
        Path {
            area: area.sum(),
            edges: halves.iter().map(|half| half / 2).collect(),
            polygon,
        }
    }
}
