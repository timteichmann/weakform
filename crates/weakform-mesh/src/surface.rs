//! Triangulation of the boundary of a solid.

use std::collections::HashSet;

use weakform_geometry::vector::{Point, add, cross, distance, scale, sub, unit};
use weakform_geometry::{Chart, Curve, Frame, Solid, Surface};

use crate::delaunay2::{Delaunay2, Point2, sorted2};
use crate::prepare::{Part, prepare};
use crate::size::{SizeField, noise};
use crate::volume::{MeshError, MeshOptions};

/// A subdivided edge of the solid, shared by the adjacent faces.
struct EdgeMesh {
    curve: Curve,
    limits: Vec<CurvatureLimit>,
    parameters: Vec<f64>,
    vertices: Vec<usize>,
}

/// Limits the size of elements on a curved surface.
#[derive(Clone, Copy)]
struct CurvatureLimit {
    surface: Surface,
    max_angle: f64,
    /// Lowest limit, which keeps elements at the tip of a cone from vanishing.
    floor: f64,
}

impl CurvatureLimit {
    fn at(&self, point: Point) -> f64 {
        self.surface
            .curvature_radius(point)
            .map_or(f64::INFINITY, |r| (r * self.max_angle).max(self.floor))
    }
}

/// An edge as seen in the chart of a face.
struct ChartEdge {
    edge: usize,
    /// Chart vertices, parallel to the vertices of the edge.
    vertices: Vec<usize>,
}

struct FaceMesh {
    /// Index of the face in the solid.
    face: usize,
    chart: Chart,
    triangulation: Delaunay2,
    /// Mesh vertex of each chart vertex. A closed surface is cut open in its
    /// chart, so the vertices along the cut appear twice there.
    vertices: Vec<usize>,
    edges: Vec<ChartEdge>,
    limit: CurvatureLimit,
}

/// Triangulations of all faces that agree along their common edges.
pub(crate) struct SurfaceMesh {
    pub points: Vec<Point>,
    pub sizes: SizeField,
    /// Index of each edge in the solid; cuts through closed surfaces follow.
    origins: Vec<Option<usize>>,
    edges: Vec<EdgeMesh>,
    faces: Vec<FaceMesh>,
    /// Segments shorter than this indicate that refinement does not terminate.
    minimum_length: f64,
}

/// Chart coordinates of the boundary of a face, before triangulation.
#[derive(Default)]
struct Outline {
    charts: Vec<Point2>,
    vertices: Vec<usize>,
    edges: Vec<ChartEdge>,
    /// Chart vertices of closed loops.
    loops: Vec<Vec<usize>>,
    /// Chart vertices of loops around a closed surface, which end one period
    /// away from their start, with their direction along each coordinate.
    rings: Vec<(Vec<usize>, [f64; 2])>,
}

fn encroaches(a: Point2, b: Point2, point: Point2) -> bool {
    (a[0] - point[0]) * (b[0] - point[0]) + (a[1] - point[1]) * (b[1] - point[1]) < 0.0
}

fn circumcenter([a, b, c]: [Point2; 3]) -> Point2 {
    let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - a[0], c[1] - a[1]]);
    let determinant = 2.0 * (u[0] * v[1] - u[1] * v[0]);
    let (uu, vv) = (u[0] * u[0] + u[1] * u[1], v[0] * v[0] + v[1] * v[1]);
    [
        a[0] + (v[1] * uu - u[1] * vv) / determinant,
        a[1] + (u[0] * vv - v[0] * uu) / determinant,
    ]
}

fn distance2(a: Point2, b: Point2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn polygon_contains(polygon: &[Point2], point: Point2) -> bool {
    let mut inside = false;
    for (i, a) in polygon.iter().enumerate() {
        let b = polygon[(i + 1) % polygon.len()];
        if (a[1] > point[1]) != (b[1] > point[1])
            && point[0] < a[0] + (point[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        {
            inside = !inside;
        }
    }
    inside
}

fn polygon_area(polygon: &[Point2]) -> f64 {
    (0..polygon.len())
        .map(|i| {
            let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
            (a[0] * b[1] - a[1] * b[0]) / 2.0
        })
        .sum()
}

/// A projection of a sphere from a point far away from the face within the loops.
///
/// The loops run counterclockwise around the face as seen from outside.
fn sphere_chart(center: Point, radius: f64, loops: &[Vec<Point>]) -> Option<Chart> {
    const SAMPLES: u32 = 300;
    let chart = |pole: Point| {
        let frame = Frame::new(center, pole, None)?;
        Some(Chart::Sphere { frame, radius })
    };
    // Points to the right of the boundary are outside of the face.
    let mut candidates: Vec<Point> = Vec::new();
    for path in loops {
        for (i, &a) in path.iter().enumerate() {
            let b = path[(i + 1) % path.len()];
            let middle = sub(scale(add(a, b), 0.5), center);
            let right = scale(cross(sub(b, a), middle), 1.0 / radius);
            candidates.extend([0.3, 1.0, 3.0].map(|step| add(middle, scale(right, step))));
        }
    }
    let first = chart(*candidates.first()?)?;
    let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    candidates.extend((0..SAMPLES).map(|i| {
        let z = 1.0 - (2.0 * f64::from(i) + 1.0) / f64::from(SAMPLES);
        let (sin, cos) = (golden * f64::from(i)).sin_cos();
        let distance = (1.0 - z * z).sqrt();
        [distance * cos, distance * sin, z]
    }));
    let polygons: Vec<Vec<Point2>> = loops
        .iter()
        .map(|path| path.iter().map(|&p| first.coordinates(p)).collect())
        .collect();
    let mut best: Option<(f64, Point)> = None;
    for candidate in candidates.into_iter().filter_map(unit) {
        let point = add(center, scale(candidate, radius));
        let position = first.coordinates(point);
        let crossings = polygons.iter().filter(|p| polygon_contains(p, position));
        if crossings.count() % 2 == 1 {
            continue;
        }
        let nearest = loops
            .iter()
            .flatten()
            .map(|&p| distance(p, point))
            .fold(f64::INFINITY, f64::min);
        if best.is_none_or(|(distance, _)| nearest > distance) {
            best = Some((nearest, candidate));
        }
    }
    chart(best?.1)
}

impl SurfaceMesh {
    pub fn new(solid: &Solid, options: &MeshOptions) -> Result<Self, MeshError> {
        let solid_faces = &solid.faces;
        let solid = prepare(solid);
        let mut mesh = SurfaceMesh {
            points: solid.vertices.clone(),
            sizes: SizeField {
                maximum: options.size,
                growth: options.growth,
                sources: Vec::new(),
            },
            origins: solid.origins,
            edges: Vec::new(),
            faces: Vec::new(),
            minimum_length: 0.0,
        };
        let limits: Vec<CurvatureLimit> = solid
            .parts
            .iter()
            .map(|part| {
                let boundary = part.loops.iter().flatten().flat_map(|edge| {
                    let curve = solid.edges[edge.edge].curve;
                    (0..=4).map(move |i| curve.point(f64::from(i) / 4.0))
                });
                let limit = CurvatureLimit {
                    surface: part.surface,
                    max_angle: options.max_angle,
                    floor: 0.0,
                };
                let floor = match part.surface {
                    Surface::Cone(_) => boundary.map(|p| 0.15 * limit.at(p)).fold(0.0, f64::max),
                    _ => 0.0,
                };
                CurvatureLimit { floor, ..limit }
            })
            .collect();
        let mut edge_limits: Vec<Vec<CurvatureLimit>> = vec![Vec::new(); solid.edges.len()];
        for (part, limit) in solid.parts.iter().zip(&limits) {
            for edge in part.loops.iter().flatten() {
                edge_limits[edge.edge].push(*limit);
            }
        }
        for (edge, limits) in solid.edges.iter().zip(edge_limits) {
            let size = edge.mesh_size.unwrap_or(f64::INFINITY).min(options.size);
            let radius = edge.curve.curvature_radius().unwrap_or(f64::INFINITY);
            let size = size.min(radius * options.max_angle);
            mesh.add_edge(edge.curve, edge.vertices, size, limits);
        }
        mesh.grade_edges();
        mesh.minimum_length = 1e-3
            * mesh
                .segments()
                .map(|(a, b)| distance(mesh.points[a], mesh.points[b]))
                .fold(options.size, f64::min);
        for (part, limit) in solid.parts.iter().zip(limits) {
            let name = &solid_faces[part.face].name;
            mesh.add_face(part, limit, options)
                .map_err(|reason| MeshError::Face {
                    face: name.clone(),
                    reason: reason.to_owned(),
                })?;
        }
        mesh.recover_segments()?;
        for face in 0..mesh.faces.len() {
            mesh.refine_face(face);
        }
        Ok(mesh)
    }

    /// Pairs of consecutive vertices along all edges.
    pub fn segments(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.edges
            .iter()
            .flat_map(|edge| edge.vertices.windows(2).map(|pair| (pair[0], pair[1])))
    }

    /// Pairs of consecutive vertices along all edges of the solid with the edge.
    pub fn edge_segments(&self) -> impl Iterator<Item = (usize, [usize; 2])> + '_ {
        let edges = self.edges.iter().zip(&self.origins);
        edges.flat_map(|(edge, origin)| {
            let pairs = edge.vertices.windows(2);
            pairs.filter_map(move |pair| Some(((*origin)?, [pair[0], pair[1]])))
        })
    }

    /// Divides segments that keep badly shaped triangles from being refined.
    ///
    /// The number of rounds is limited because sharp corners stay sharp.
    pub fn improve_boundary_triangles(&mut self) -> Result<(), MeshError> {
        for _ in 0..8 {
            let mut segments = HashSet::new();
            for face in &self.faces {
                for (_, vertices) in face.inside_triangles() {
                    let corners = vertices.map(|v| face.triangulation.point(v));
                    let center = circumcenter(corners);
                    let shortest = (0..3)
                        .map(|i| distance2(corners[i], corners[(i + 1) % 3]))
                        .fold(f64::INFINITY, f64::min);
                    if distance2(center, corners[0]) > 1.3 * shortest
                        && let Some((edge, segment)) = face.encroached_segment(center)
                    {
                        let ends =
                            [0, 1].map(|i| self.points[self.edges[edge].vertices[segment + i]]);
                        // Segments much shorter than the triangle are not the cause.
                        if distance(ends[0], ends[1]) > shortest {
                            segments.insert((edge, segment));
                        }
                    }
                }
            }
            if segments.is_empty() {
                break;
            }
            self.split_segments(segments.into_iter().collect())?;
            self.recover_segments()?;
            for face in 0..self.faces.len() {
                self.refine_face(face);
            }
        }
        Ok(())
    }

    fn add_edge(
        &mut self,
        curve: Curve,
        [start, end]: [usize; 2],
        size: f64,
        limits: Vec<CurvatureLimit>,
    ) {
        // Places with lower limits than the average are divided later.
        let average = |limit: &CurvatureLimit| {
            let inverse = (0..8).map(|i| limit.at(curve.point((f64::from(i) + 0.5) / 8.0)).recip());
            8.0 / inverse.sum::<f64>()
        };
        let size = limits.iter().map(average).fold(size, f64::min);
        let count = (curve.length() / size).ceil().max(1.0) as usize;
        let count = if start == end { count.max(4) } else { count };
        let mut parameters = vec![0.0];
        let mut vertices = vec![start];
        for i in 1..count {
            // Slightly irregular spacing avoids points on common circles, for
            // which the triangulation would not be unique.
            let shift = 0.1 * noise(self.points.len());
            let t = (i as f64 + shift) / count as f64;
            parameters.push(t);
            vertices.push(self.points.len());
            self.points.push(curve.point(t));
        }
        parameters.push(1.0);
        vertices.push(end);
        self.edges.push(EdgeMesh {
            curve,
            limits,
            parameters,
            vertices,
        });
    }

    /// Subdivides edges near places with small elements.
    fn grade_edges(&mut self) {
        loop {
            self.sizes.sources = self
                .segments()
                .map(|(a, b)| {
                    let [a, b] = [a, b].map(|v| self.points[v]);
                    let middle = std::array::from_fn(|i| (a[i] + b[i]) / 2.0);
                    (middle, distance(a, b))
                })
                .filter(|&(_, size)| size < 0.95 * self.sizes.maximum)
                .collect();
            let mut changed = false;
            for edge in 0..self.edges.len() {
                for segment in (0..self.edges[edge].vertices.len() - 1).rev() {
                    let [a, b] =
                        [0, 1].map(|i| self.points[self.edges[edge].vertices[segment + i]]);
                    let middle = std::array::from_fn(|i| (a[i] + b[i]) / 2.0);
                    let limits = self.edges[edge].limits.iter().map(|limit| limit.at(middle));
                    let size = limits.fold(self.sizes.at(middle), f64::min);
                    if distance(a, b) > 1.5 * size {
                        self.divide(edge, segment);
                        changed = true;
                    }
                }
            }
            if !changed {
                return;
            }
        }
    }

    /// Adds a vertex near the middle of a segment.
    fn divide(&mut self, edge: usize, segment: usize) -> usize {
        let vertex = self.points.len();
        let edge = &mut self.edges[edge];
        let [a, b] = [edge.parameters[segment], edge.parameters[segment + 1]];
        let t = a + (0.5 + 0.1 * noise(vertex)) * (b - a);
        edge.parameters.insert(segment + 1, t);
        edge.vertices.insert(segment + 1, vertex);
        self.points.push(edge.curve.point(t));
        vertex
    }

    /// Finds chart coordinates for the boundary of a face.
    fn trace(&self, part: &Part, chart: &Chart) -> Result<Outline, &'static str> {
        let mut outline = Outline::default();
        for boundary in &part.loops {
            let mut path: Vec<usize> = Vec::new();
            for (position, edge_use) in boundary.iter().enumerate() {
                let mut vertices = self.edges[edge_use.edge].vertices.clone();
                if edge_use.reversed {
                    vertices.reverse();
                }
                let mut charts = Vec::with_capacity(vertices.len());
                for (i, &vertex) in vertices.iter().enumerate() {
                    let is_last = position + 1 == boundary.len() && i + 1 == vertices.len();
                    let point = self.points[vertex];
                    let coordinates = match path.last() {
                        None => chart.coordinates(point),
                        Some(&last) if i == 0 => {
                            charts.push(last);
                            continue;
                        }
                        Some(&last) => chart.coordinates_near(point, outline.charts[last]),
                    };
                    let turns = if is_last {
                        let start = outline.charts[path[0]];
                        let periods = chart.periods();
                        [0, 1].map(|axis| {
                            periods[axis].map_or(0.0, |period| {
                                ((coordinates[axis] - start[axis]) / period).round()
                            })
                        })
                    } else {
                        [0.0; 2]
                    };
                    if is_last && turns == [0.0; 2] {
                        charts.push(path[0]);
                        continue;
                    }
                    outline.charts.push(coordinates);
                    outline.vertices.push(vertex);
                    path.push(outline.charts.len() - 1);
                    charts.push(outline.charts.len() - 1);
                    if is_last {
                        if turns[0].abs() + turns[1].abs() != 1.0 {
                            return Err("its boundary winds around it several times");
                        }
                        outline.rings.push((std::mem::take(&mut path), turns));
                    }
                }
                if edge_use.reversed {
                    charts.reverse();
                }
                outline.edges.push(ChartEdge {
                    edge: edge_use.edge,
                    vertices: charts,
                });
            }
            if !path.is_empty() {
                outline.loops.push(path);
            }
        }
        Ok(outline)
    }

    /// The vertices of each loop of a face in order.
    fn loop_points(&self, part: &Part) -> Vec<Vec<Point>> {
        let points = |edge_use: &weakform_geometry::EdgeUse| {
            let mut vertices = self.edges[edge_use.edge].vertices.clone();
            if edge_use.reversed {
                vertices.reverse();
            }
            vertices.pop();
            vertices.into_iter().map(|v| self.points[v])
        };
        let loops = part.loops.iter();
        loops
            .map(|edges| edges.iter().flat_map(points).collect())
            .collect()
    }

    /// Chooses a chart in which the face is finite and finds its boundary there.
    fn outline(&mut self, part: &Part) -> Result<(Chart, Outline), &'static str> {
        let loops = self.loop_points(part);
        match part.surface {
            Surface::Sphere { frame, radius } => {
                let chart = sphere_chart(frame.origin, radius, &loops)
                    .ok_or("its boundary does not enclose an area")?;
                Ok((chart, self.trace(part, &chart)?))
            }
            Surface::Cone(cone) => {
                let radii = || loops.iter().flatten().map(|&p| cone.radius_at(p));
                let reference = radii().fold(0.0, f64::max);
                if radii().any(|r| r < -1e-6 * reference) {
                    return Err("it extends to both sides of the tip of its cone");
                }
                let has_tip = radii().any(|r| r < 1e-6 * reference);
                if !has_tip {
                    let chart = Chart::Cone(cone);
                    let outline = self.trace(part, &chart)?;
                    if outline.rings.len() != 1 {
                        return Ok((chart, outline));
                    }
                }
                let chart = Chart::ConeTip { cone, reference };
                let mut outline = self.trace(part, &chart)?;
                if !has_tip {
                    outline.charts.push([0.0; 2]);
                    outline.vertices.push(self.points.len());
                    self.points.push(cone.tip());
                }
                Ok((chart, outline))
            }
            Surface::Torus {
                frame,
                major,
                minor,
            } => {
                let chart = |around_tube| Chart::Torus {
                    frame,
                    major,
                    minor,
                    around_tube,
                };
                let outline = self.trace(part, &chart(false))?;
                if outline.rings.iter().all(|(_, turns)| turns[1] == 0.0) {
                    return Ok((chart(false), outline));
                }
                Ok((chart(true), self.trace(part, &chart(true))?))
            }
            _ => {
                let chart = Chart::new(&part.surface);
                Ok((chart, self.trace(part, &chart)?))
            }
        }
    }

    fn add_face(
        &mut self,
        part: &Part,
        limit: CurvatureLimit,
        options: &MeshOptions,
    ) -> Result<(), &'static str> {
        let (chart, mut outline) = self.outline(part)?;
        let mut loops = std::mem::take(&mut outline.loops);
        let rings = std::mem::take(&mut outline.rings);
        match &rings[..] {
            [] => {}
            [(first, first_turns), (second, second_turns)] => {
                if first_turns[0] == 0.0 || second_turns[0] == 0.0 {
                    return Err("its boundary winds around it in two directions");
                }
                let mut paths = [first.clone(), second.clone()];
                if let Some(period) = chart.periods()[1] {
                    // The face lies to the left of its boundary, so it extends
                    // upwards from the ring that runs in positive direction.
                    if first_turns[0] == second_turns[0] {
                        return Err("the directions of its boundary contradict each other");
                    }
                    if first_turns[0] < 0.0 {
                        paths.reverse();
                    }
                    let [low, high] = [0, 1].map(|i| {
                        let path = &paths[i];
                        let sum: f64 = path.iter().map(|&v| outline.charts[v][1]).sum();
                        sum / path.len() as f64
                    });
                    let shift = ((low - high) / period + 1e-9).ceil() * period;
                    for &v in &paths[1] {
                        outline.charts[v][1] += shift;
                    }
                }
                loops.push(self.cut_open(&mut outline, &chart, &paths, options.size, limit));
            }
            _ => return Err("its boundary does not enclose a finite area"),
        }

        let polygon = |outline: &Outline, path: &[usize]| -> Vec<Point2> {
            path.iter().map(|&v| outline.charts[v]).collect()
        };
        let area = |path: &Vec<usize>| polygon_area(&polygon(&outline, path)).abs();
        let outer = (0..loops.len())
            .max_by(|&a, &b| area(&loops[a]).total_cmp(&area(&loops[b])))
            .ok_or("it has no boundary")?;
        let periods = chart.periods();
        if periods[0].is_some() {
            // Openings may have been placed in another period than the outer loop.
            let outer_polygon = polygon(&outline, &loops[outer]);
            for (index, path) in loops.iter().enumerate() {
                if index == outer {
                    continue;
                }
                let shift = (-3..=3)
                    .flat_map(|k| (-3..=3).map(move |l| [f64::from(k), f64::from(l)]))
                    .map(|turns| [0, 1].map(|i| periods[i].map_or(0.0, |p| turns[i] * p)))
                    .find(|shift| {
                        path.iter().all(|&v| {
                            let [x, y] = outline.charts[v];
                            polygon_contains(&outer_polygon, [x + shift[0], y + shift[1]])
                        })
                    })
                    .ok_or("an opening crosses its seam")?;
                for &v in path {
                    outline.charts[v][0] += shift[0];
                    outline.charts[v][1] += shift[1];
                }
            }
        }

        let bound = |start: f64, choose: fn(f64, f64) -> f64| {
            [0, 1].map(|i| outline.charts.iter().map(|c| c[i]).fold(start, choose))
        };
        let mut triangulation = Delaunay2::new(
            bound(f64::INFINITY, f64::min),
            bound(f64::NEG_INFINITY, f64::max),
        );
        // The triangulation starts with its enclosing corners.
        let offset = 3;
        for &chart in &outline.charts {
            triangulation
                .insert(chart)
                .ok_or("its boundary touches itself")?;
        }
        let mut vertices = vec![usize::MAX; offset];
        vertices.extend(&outline.vertices);
        for edge in &mut outline.edges {
            edge.vertices.iter_mut().for_each(|v| *v += offset);
        }
        self.faces.push(FaceMesh {
            face: part.face,
            chart,
            triangulation,
            vertices,
            edges: outline.edges,
            limit,
        });
        Ok(())
    }

    /// Connects two rings by an artificial edge along which the surface is cut.
    fn cut_open(
        &mut self,
        outline: &mut Outline,
        chart: &Chart,
        rings: &[Vec<usize>; 2],
        size: f64,
        limit: CurvatureLimit,
    ) -> Vec<usize> {
        let period = chart.periods()[0].expect("only closed surfaces have rings");
        let first = rings[0].clone();
        let mut second = rings[1].clone();
        let ends = |ring: &[usize]| (ring[0], ring[ring.len() - 1]);
        let direction = |outline: &Outline, ring: &[usize]| {
            let (start, end) = ends(ring);
            outline.charts[end][0] - outline.charts[start][0]
        };
        if direction(outline, &first) * direction(outline, &second) < 0.0 {
            second.reverse();
        }
        let ((a, a_end), (b, b_end)) = (ends(&first), ends(&second));
        let gap = outline.charts[a][0] - outline.charts[b][0];
        let shift = (gap / period).round() * period;
        for &v in &second {
            outline.charts[v][0] += shift;
        }

        let curve = Curve::OnSurface {
            chart: *chart,
            start: outline.charts[a],
            end: outline.charts[b],
        };
        let ends = [outline.vertices[a], outline.vertices[b]];
        self.add_edge(curve, ends, size, vec![limit]);
        let edge = self.edges.len() - 1;
        let mut sides = Vec::new();
        for (start, end) in [(a, b), (a_end, b_end)] {
            let mut side = vec![start];
            let mesh = &self.edges[edge];
            let inner = 1..mesh.vertices.len() - 1;
            for i in inner {
                let t = mesh.parameters[i];
                let (p, q) = (outline.charts[start], outline.charts[end]);
                outline
                    .charts
                    .push([0, 1].map(|k| p[k] * (1.0 - t) + q[k] * t));
                outline.vertices.push(mesh.vertices[i]);
                side.push(outline.charts.len() - 1);
            }
            side.push(end);
            outline.edges.push(ChartEdge {
                edge,
                vertices: side.clone(),
            });
            sides.push(side);
        }
        // Along the first ring, across, back along the second ring, and across.
        let mut path = first;
        path.extend(&sides[1][1..]);
        path.extend(second.iter().rev().skip(1));
        path.extend(sides[0][1..sides[0].len() - 1].iter().rev());
        path
    }

    /// Divides a segment and updates all faces that contain it.
    pub fn split_segment(&mut self, edge: usize, segment: usize) -> Result<(), MeshError> {
        let ends = [0, 1].map(|i| self.points[self.edges[edge].vertices[segment + i]]);
        if distance(ends[0], ends[1]) < self.minimum_length {
            return Err(MeshError::NoTermination);
        }
        let vertex = self.divide(edge, segment);
        let point = self.points[vertex];
        for face in &mut self.faces {
            for chart_edge in face.edges.iter_mut().filter(|e| e.edge == edge) {
                let (a, b) = (
                    chart_edge.vertices[segment],
                    chart_edge.vertices[segment + 1],
                );
                let [p, q] = [a, b].map(|v| face.triangulation.point(v));
                let middle = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0];
                let chart = face.chart.coordinates_near(point, middle);
                face.triangulation.walls.remove(&sorted2([a, b]));
                let (chart_vertex, _) = face
                    .triangulation
                    .insert(chart)
                    .ok_or(MeshError::NoTermination)?;
                face.vertices.push(vertex);
                chart_edge.vertices.insert(segment + 1, chart_vertex);
            }
        }
        Ok(())
    }

    /// Divides segments until the triangulations of all faces contain them.
    pub fn recover_segments(&mut self) -> Result<(), MeshError> {
        loop {
            let mut missing: HashSet<(usize, usize)> = HashSet::new();
            for face in &mut self.faces {
                let present = face.triangulation.edges();
                face.triangulation.walls.clear();
                for edge in &face.edges {
                    for (segment, pair) in edge.vertices.windows(2).enumerate() {
                        let pair = sorted2([pair[0], pair[1]]);
                        if present.contains(&pair) {
                            face.triangulation.walls.insert(pair);
                        } else {
                            missing.insert((edge.edge, segment));
                        }
                    }
                }
            }
            if missing.is_empty() {
                for face in &mut self.faces {
                    face.triangulation.classify();
                }
                return Ok(());
            }
            self.split_segments(missing.into_iter().collect())?;
        }
    }

    pub fn split_segments(&mut self, mut segments: Vec<(usize, usize)>) -> Result<(), MeshError> {
        // From back to front, so that the remaining indices stay valid.
        segments.sort_unstable_by(|a, b| b.cmp(a));
        segments
            .into_iter()
            .try_for_each(|(edge, segment)| self.split_segment(edge, segment))
    }

    /// Indices of segments that are missing in a set of vertex pairs.
    pub fn missing_segments(&self, present: impl Fn(usize, usize) -> bool) -> Vec<(usize, usize)> {
        let mut missing = Vec::new();
        for (index, edge) in self.edges.iter().enumerate() {
            for (segment, pair) in edge.vertices.windows(2).enumerate() {
                if !present(pair[0], pair[1]) {
                    missing.push((index, segment));
                }
            }
        }
        missing
    }

    /// Adds points inside a face until its triangles are small and well shaped.
    fn refine_face(&mut self, index: usize) {
        let mut queue: Vec<(usize, [usize; 3])> = self.faces[index].inside_triangles().collect();
        while let Some((triangle, vertices)) = queue.pop() {
            let face = &self.faces[index];
            if !face.triangulation.exists(triangle, vertices)
                || !face.triangulation.is_inside(triangle)
            {
                continue;
            }
            let corners = vertices.map(|v| face.triangulation.point(v));
            let center = circumcenter(corners);
            let radius = distance2(center, corners[0]);
            let shortest = (0..3)
                .map(|i| distance2(corners[i], corners[(i + 1) % 3]))
                .fold(f64::INFINITY, f64::min);
            let middle = std::array::from_fn(|i| corners.iter().map(|c| c[i]).sum::<f64>() / 3.0);
            let point = face.chart.point(middle);
            let size = self.sizes.at(point).min(face.limit.at(point)) / face.chart.scale(middle);
            // An equilateral triangle has a radius of 0.58 times its edge length.
            if radius <= 0.72 * size && radius <= 1.3 * shortest {
                continue;
            }
            if face.encroached_segment(center).is_some() {
                continue;
            }
            if let Some(created) = self.insert_in_face(index, center) {
                let face = &self.faces[index];
                queue.extend(
                    created
                        .into_iter()
                        .map(|t| (t, face.triangulation.vertices(t))),
                );
            }
        }
    }

    /// Adds a point to a face. Returns the new triangles unless it is not inside.
    fn insert_in_face(&mut self, index: usize, chart: Point2) -> Option<Vec<usize>> {
        let face = &mut self.faces[index];
        let container = face.triangulation.locate(chart)?;
        if !face.triangulation.is_inside(container) {
            return None;
        }
        let (_, created) = face.triangulation.insert(chart)?;
        face.vertices.push(self.points.len());
        self.points.push(face.chart.point(chart));
        Some(created)
    }

    /// Refines all triangles that `present` does not contain.
    ///
    /// Returns whether anything was changed.
    pub fn refine_missing(
        &mut self,
        present: impl Fn([usize; 3]) -> bool,
    ) -> Result<bool, MeshError> {
        let mut segments = HashSet::new();
        let mut changed = false;
        for index in 0..self.faces.len() {
            let missing: Vec<_> = self.faces[index]
                .inside_triangles()
                .filter(|(_, vertices)| !present(vertices.map(|v| self.faces[index].vertices[v])))
                .collect();
            changed |= !missing.is_empty();
            for (triangle, vertices) in missing {
                let face = &self.faces[index];
                if !face.triangulation.exists(triangle, vertices) {
                    continue;
                }
                let corners = vertices.map(|v| face.triangulation.point(v));
                let shortest = (0..3)
                    .map(|i| distance2(corners[i], corners[(i + 1) % 3]))
                    .fold(f64::INFINITY, f64::min);
                if shortest * face.chart.scale(corners[0]) < self.minimum_length {
                    return Err(MeshError::NoTermination);
                }
                let center = circumcenter(corners);
                if let Some(segment) = face.encroached_segment(center) {
                    segments.insert(segment);
                } else if self.insert_in_face(index, center).is_none() {
                    return Err(MeshError::NoTermination);
                }
            }
        }
        self.split_segments(segments.into_iter().collect())?;
        Ok(changed)
    }

    /// Mesh vertices of all triangles together with the index of their face.
    pub fn triangles(&self) -> impl Iterator<Item = ([usize; 3], usize)> + '_ {
        self.faces.iter().flat_map(|face| {
            face.inside_triangles()
                .map(move |(_, vertices)| (vertices.map(|v| face.vertices[v]), face.face))
        })
    }
}

impl FaceMesh {
    fn inside_triangles(&self) -> impl Iterator<Item = (usize, [usize; 3])> + '_ {
        self.triangulation
            .triangles()
            .filter(|&t| self.triangulation.is_inside(t))
            .map(|t| (t, self.triangulation.vertices(t)))
    }

    /// Edge and segment index of a segment whose diametral circle contains the point.
    fn encroached_segment(&self, point: Point2) -> Option<(usize, usize)> {
        self.edges.iter().find_map(|edge| {
            let segment = edge.vertices.windows(2).position(|pair| {
                encroaches(
                    self.triangulation.point(pair[0]),
                    self.triangulation.point(pair[1]),
                    point,
                )
            })?;
            Some((edge.edge, segment))
        })
    }
}
