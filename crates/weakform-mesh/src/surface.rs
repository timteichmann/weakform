//! Triangulation of the boundary of a solid.

use std::collections::HashSet;

use weakform_geometry::vector::{Point, distance};
use weakform_geometry::{Curve, Solid, Surface};

use crate::delaunay2::{Delaunay2, Point2, sorted2};
use crate::size::{SizeField, noise};
use crate::volume::{MeshError, MeshOptions};

/// A subdivided edge of the solid, shared by the adjacent faces.
struct EdgeMesh {
    curve: Curve,
    parameters: Vec<f64>,
    vertices: Vec<usize>,
}

/// An edge as seen in the chart of a face.
struct ChartEdge {
    edge: usize,
    /// Chart vertices, parallel to the vertices of the edge.
    vertices: Vec<usize>,
}

struct FaceMesh {
    surface: Surface,
    triangulation: Delaunay2,
    /// Mesh vertex of each chart vertex. A closed surface is cut open in its
    /// chart, so the vertices along the cut appear twice there.
    vertices: Vec<usize>,
    edges: Vec<ChartEdge>,
    size_limit: f64,
}

/// Triangulations of all faces that agree along their common edges.
pub(crate) struct SurfaceMesh {
    pub points: Vec<Point>,
    pub sizes: SizeField,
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
}

/// Curvature limit for the size of elements.
fn curvature_size(radius: Option<f64>, options: &MeshOptions) -> f64 {
    radius.map_or(f64::INFINITY, |r| r * options.max_angle)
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

impl SurfaceMesh {
    pub fn new(solid: &Solid, options: &MeshOptions) -> Result<Self, MeshError> {
        let mut mesh = SurfaceMesh {
            points: solid.vertices.clone(),
            sizes: SizeField {
                maximum: options.size,
                growth: options.growth,
                sources: Vec::new(),
            },
            edges: Vec::new(),
            faces: Vec::new(),
            minimum_length: 0.0,
        };
        let mut limits: Vec<f64> = solid
            .edges
            .iter()
            .map(|edge| curvature_size(edge.curve.curvature_radius(), options))
            .collect();
        for face in &solid.faces {
            let limit = curvature_size(face.surface.curvature_radius(), options);
            for edge in face.loops.iter().flatten() {
                limits[edge.edge] = limits[edge.edge].min(limit);
            }
        }
        for (edge, &limit) in solid.edges.iter().zip(&limits) {
            let size = edge.mesh_size.unwrap_or(f64::INFINITY).min(options.size);
            mesh.add_edge(edge.curve, edge.vertices, size.min(limit));
        }
        mesh.grade_edges();
        mesh.minimum_length = 1e-3
            * mesh
                .segments()
                .map(|(a, b)| distance(mesh.points[a], mesh.points[b]))
                .fold(options.size, f64::min);
        for index in 0..solid.faces.len() {
            mesh.add_face(solid, index, options)?;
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

    /// Pairs of consecutive vertices along all edges together with the edge.
    pub fn edge_segments(&self) -> impl Iterator<Item = (usize, [usize; 2])> + '_ {
        self.edges.iter().enumerate().flat_map(|(index, edge)| {
            edge.vertices
                .windows(2)
                .map(move |pair| (index, [pair[0], pair[1]]))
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

    fn add_edge(&mut self, curve: Curve, [start, end]: [usize; 2], size: f64) {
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
                    if distance(a, b) > 1.5 * self.sizes.at(middle) {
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

    fn add_face(
        &mut self,
        solid: &Solid,
        index: usize,
        options: &MeshOptions,
    ) -> Result<(), MeshError> {
        let face = &solid.faces[index];
        let surface = face.surface;
        let unsupported = |reason: &str| MeshError::Face {
            face: face.name.clone(),
            reason: reason.to_owned(),
        };
        let mut outline = Outline::default();
        let mut loops: Vec<Vec<usize>> = Vec::new();
        // Loops around a closed surface, which do not close in the chart.
        let mut rings: Vec<Vec<usize>> = Vec::new();
        for boundary in &face.loops {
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
                    let chart = match path.last() {
                        None => surface.chart(point),
                        Some(&last) if i == 0 => {
                            charts.push(last);
                            continue;
                        }
                        Some(&last) => surface.chart_near(point, outline.charts[last]),
                    };
                    let closes = is_last
                        && surface.period().is_none_or(|period| {
                            distance2(chart, outline.charts[path[0]]) < period / 2.0
                        });
                    if closes {
                        charts.push(path[0]);
                    } else {
                        outline.charts.push(chart);
                        outline.vertices.push(vertex);
                        path.push(outline.charts.len() - 1);
                        charts.push(outline.charts.len() - 1);
                    }
                    if is_last && !closes {
                        rings.push(std::mem::take(&mut path));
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
                loops.push(path);
            }
        }
        match rings.len() {
            0 => {}
            2 => {
                let size = options
                    .size
                    .min(curvature_size(surface.curvature_radius(), options));
                loops.push(self.cut_open(&mut outline, &surface, &rings, size));
            }
            _ => return Err(unsupported("its boundary does not enclose a finite area")),
        }

        let polygon = |outline: &Outline, path: &[usize]| -> Vec<Point2> {
            path.iter().map(|&v| outline.charts[v]).collect()
        };
        let area = |path: &Vec<usize>| polygon_area(&polygon(&outline, path)).abs();
        let outer = (0..loops.len())
            .max_by(|&a, &b| area(&loops[a]).total_cmp(&area(&loops[b])))
            .ok_or_else(|| unsupported("it has no boundary"))?;
        if let Some(period) = surface.period() {
            // Openings may have been placed in another period than the outer loop.
            let outer_polygon = polygon(&outline, &loops[outer]);
            for (index, path) in loops.iter().enumerate() {
                if index == outer {
                    continue;
                }
                let shift = (-3..=3)
                    .map(|k| f64::from(k) * period)
                    .find(|shift| {
                        path.iter().all(|&v| {
                            let [x, y] = outline.charts[v];
                            polygon_contains(&outer_polygon, [x + shift, y])
                        })
                    })
                    .ok_or_else(|| unsupported("an opening crosses its seam"))?;
                for &v in path {
                    outline.charts[v][0] += shift;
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
                .ok_or_else(|| unsupported("its boundary touches itself"))?;
        }
        let mut vertices = vec![usize::MAX; offset];
        vertices.extend(&outline.vertices);
        for edge in &mut outline.edges {
            edge.vertices.iter_mut().for_each(|v| *v += offset);
        }
        self.faces.push(FaceMesh {
            surface,
            triangulation,
            vertices,
            edges: outline.edges,
            size_limit: curvature_size(surface.curvature_radius(), options),
        });
        Ok(())
    }

    /// Connects two rings by an artificial edge along which the surface is cut.
    fn cut_open(
        &mut self,
        outline: &mut Outline,
        surface: &Surface,
        rings: &[Vec<usize>],
        size: f64,
    ) -> Vec<usize> {
        let period = surface.period().expect("only periodic surfaces have rings");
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
            surface: *surface,
            start: outline.charts[a],
            end: outline.charts[b],
        };
        self.add_edge(curve, [outline.vertices[a], outline.vertices[b]], size);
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
                let chart = face.surface.chart_near(point, middle);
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
            let size = self
                .sizes
                .at(face.surface.point(middle))
                .min(face.size_limit);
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
        self.points.push(face.surface.point(chart));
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
                if shortest < self.minimum_length {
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
        self.faces.iter().enumerate().flat_map(|(index, face)| {
            face.inside_triangles()
                .map(move |(_, vertices)| (vertices.map(|v| face.vertices[v]), index))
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
