//! Triangulation of the boundary of a solid.
//!
//! Faces are triangulated in charts with the metric of the surface. Refinement at the centers of
//! circles divides segments of the boundary whose diametral circle would contain the new point.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub, unit};
use weakform_geometry::{Chart, Cone, Curve, Frame, Solid, Surface};
use weakform_solids::{Part, PartCopy, find_copies, prepare};

use crate::delaunay2::{Delaunay2, Metric, Point2, sorted2};
use crate::delaunay3::sorted3;

use crate::size::{SizeField, SizeSource, noise};
use crate::volume::{MeshError, MeshOptions, Wishes};

/// Smallest elements due to the curvature of splines, relative to the largest ones.
const SMALLEST: f64 = 0.02;
/// Largest angle between the ends of an element where small details are not resolved.
const WIDEST: f64 = 1.0;

/// A subdivided edge of the solid, shared by the adjacent faces.
struct EdgeMesh {
    curve: Curve,
    limits: Vec<CurvatureLimit>,
    /// Lowest limit for the curvature of the edge itself.
    least: f64,
    /// The size of details that are not resolved.
    floor: f64,
    parameters: Vec<f64>,
    vertices: Vec<usize>,
    /// Edges with the same division, and whether their direction is opposite.
    twins: Vec<(usize, bool)>,
}

/// Why a face cannot be meshed.
enum Failure {
    /// It has a shape that is not supported.
    Shape(&'static str),
    Other(MeshError),
}

impl From<&'static str> for Failure {
    fn from(reason: &'static str) -> Self {
        Failure::Shape(reason)
    }
}

impl From<MeshError> for Failure {
    fn from(error: MeshError) -> Self {
        Failure::Other(error)
    }
}

/// A part of an edge between two vertices.
struct Segment {
    edge: usize,
    middle: Point,
    /// The parameter of the curve at the middle.
    parameter: f64,
    length: f64,
}

/// Limits the size of elements on a curved surface.
#[derive(Clone)]
struct CurvatureLimit {
    surface: Surface,
    max_angle: f64,
    /// Lowest limit, which keeps elements at the tip of a cone from vanishing.
    floor: f64,
    /// The size of details that are not resolved.
    detail: f64,
    /// Whether the surface turns so far that it would collapse without vertices inside.
    is_round: bool,
    /// Highest limit, which is chosen for the face.
    ceiling: f64,
}

impl CurvatureLimit {
    fn at(&self, point: Point) -> f64 {
        let radius = self.surface.curvature_radius(point);
        self.with_radius(radius.unwrap_or(f64::INFINITY))
    }

    fn with_radius(&self, radius: f64) -> f64 {
        let detail = match self.is_round {
            true => self.detail.min(WIDEST * radius),
            false => self.detail,
        };
        let size = (radius * self.max_angle).max(self.floor).max(detail);
        size.min(self.ceiling)
    }
}

/// Whether a face with the given points on its boundary turns by clearly more than a right angle
/// in the direction of its smaller radius of curvature.
fn is_round(surface: &Surface, boundary: impl Iterator<Item = Point>) -> bool {
    let angle = |point: Point| match surface {
        Surface::Cylinder { frame, .. } | Surface::Cone(Cone { frame, .. }) => {
            let [x, y, _] = frame.local(point);
            y.atan2(x)
        }
        Surface::Torus { frame, major, .. } => {
            let [x, y, z] = frame.local(point);
            z.atan2(x.hypot(y) - major)
        }
        _ => 0.0,
    };
    match surface {
        Surface::Plane(_) | Surface::Patch(_) => return false,
        Surface::Sphere { .. } => return true,
        _ => {}
    }
    let mut angles: Vec<f64> = boundary.map(angle).collect();
    angles.sort_unstable_by(f64::total_cmp);
    let (Some(first), Some(last)) = (angles.first(), angles.last()) else {
        return true;
    };
    // The face does not reach into the widest gap between them.
    let around = first + TAU - last;
    let gaps = angles.windows(2).map(|pair| pair[1] - pair[0]);
    TAU - gaps.fold(around, f64::max) > 0.6 * PI
}

impl EdgeMesh {
    /// The largest size that the curvature allows between two parameters.
    fn limit(&self, t: f64, max_angle: f64) -> f64 {
        let point = self.curve.point(t);
        let radius = self.curve.curvature_radius(t);
        let own = (radius * max_angle).max(self.floor.min(WIDEST * radius));
        let limits = self.limits.iter().map(|limit| limit.at(point));
        limits.fold(own.max(self.least), f64::min)
    }

    /// The point between two vertices with the same distance from both.
    fn middle(&self, segment: usize) -> Point {
        let [mut low, mut high] = [0, 1].map(|i| self.parameters[segment + i]);
        let [start, end] = [low, high].map(|t| self.curve.point(t));
        // Close enough for the result to be exact up to rounding.
        for _ in 0..50 {
            let point = self.curve.point((low + high) / 2.0);
            if distance(point, start) < distance(point, end) {
                low = (low + high) / 2.0;
            } else {
                high = (low + high) / 2.0;
            }
        }
        self.curve.point((low + high) / 2.0)
    }
}

/// The circle through the corners of a triangle on a surface.
struct Circle {
    /// In the chart.
    center: Point2,
    radius: f64,
    /// Length of the shortest side of the triangle.
    shortest: f64,
}

/// An edge as seen in the chart of a face.
struct ChartEdge {
    edge: usize,
    /// Chart vertices, parallel to the vertices of the edge.
    vertices: Vec<usize>,
}

struct FaceMesh {
    /// Indices of the faces in the solid, of which there are two where bodies touch.
    faces: Vec<usize>,
    chart: Chart,
    triangulation: Delaunay2,
    /// Mesh vertex of each chart vertex. A closed surface is cut open in its
    /// chart, so the vertices along the cut appear twice there.
    vertices: Vec<usize>,
    edges: Vec<ChartEdge>,
    limit: CurvatureLimit,
    copies: Vec<FaceCopy>,
}

/// A moved copy of a face, which has the same triangles.
struct FaceCopy {
    faces: Vec<usize>,
    /// Parallel to those of the original.
    vertices: Vec<usize>,
    shift: Point,
    /// The edges for those of the original.
    edges: HashMap<usize, usize>,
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
    /// Sizes that do not follow from the edges.
    wishes: Wishes,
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

fn stretch([u, v]: Point2, [a, b, c]: Metric) -> Point2 {
    [a * u + b * v, c * v]
}

/// Whether two points are seen from a third one at an obtuse angle.
fn encroaches(a: Point2, b: Point2, point: Point2, metric: Metric) -> bool {
    let [p, q] = [a, b].map(|p| stretch([p[0] - point[0], p[1] - point[1]], metric));
    p[0] * q[0] + p[1] * q[1] < 0.0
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

/// Whether a slightly curved line from `a` to `b` can run through a point.
fn is_between(point: Point, a: Point, b: Point) -> bool {
    /// Largest height of the curve compared to its length.
    const HEIGHT: f64 = 0.1;
    let (along, offset) = (sub(b, a), sub(point, a));
    let square = dot(along, along);
    let share = if square > 0.0 {
        (dot(offset, along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    distance(point, add(a, scale(along, share))) <= HEIGHT * square.sqrt()
}

/// Whether the shortest arcs from `a` to `b` and from `c` to `d` cross on a sphere around the
/// origin.
fn arcs_cross([a, b]: [Point; 2], [c, d]: [Point; 2]) -> bool {
    let (first, second) = (cross(a, b), cross(c, d));
    let sides = [
        -dot(first, c),
        dot(first, d),
        dot(second, a),
        -dot(second, b),
    ];
    sides.iter().all(|&side| side > 0.0) || sides.iter().all(|&side| side < 0.0)
}

/// A projection of a sphere from a point far away from the face within the loops.
///
/// The loops run counterclockwise around the face as seen from outside.
/// The points to choose from are spread by a Fibonacci lattice.
fn sphere_chart(center: Point, radius: f64, loops: &[Vec<Point>]) -> Option<Chart> {
    const SAMPLES: u32 = 300;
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
    let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    candidates.extend((0..SAMPLES).map(|i| {
        let z = 1.0 - (2.0 * f64::from(i) + 1.0) / f64::from(SAMPLES);
        let (sin, cos) = (golden * f64::from(i)).sin_cos();
        let distance = (1.0 - z * z).sqrt();
        [distance * cos, distance * sin, z]
    }));
    // Shortest arcs between the points of the loops.
    let borders: Vec<[Point; 2]> = loops
        .iter()
        .flat_map(|path| {
            let next = path.iter().cycle().skip(1);
            path.iter().zip(next)
        })
        .map(|(&a, &b)| [a, b].map(|point| sub(point, center)))
        .collect();
    let mut best: Option<(f64, Point)> = None;
    for candidate in candidates.into_iter().filter_map(unit) {
        let point = add(center, scale(candidate, radius));
        // The way from a border begins on a known side of it. A single one can hit a corner.
        let is_inside = |&start: &usize| {
            let [a, b] = borders[start];
            let way = [scale(add(a, b), 0.5), candidate];
            let others = borders.iter().enumerate().filter(|other| other.0 != start);
            let crossings = others.filter(|other| arcs_cross(way, *other.1)).count();
            (dot(cross(a, b), candidate) > 0.0) == (crossings % 2 == 0)
        };
        let starts = [0, 1, 2].map(|i| i * borders.len() / 3);
        if starts.iter().filter(|start| is_inside(start)).count() > 1 {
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
    let frame = Frame::new(center, best?.1, None)?;
    Some(Chart::Sphere { frame, radius })
}

/// Complains about edges whose length is lost in the rounding of their positions.
fn check_edges(solid: &Solid) -> Result<(), MeshError> {
    const SHORTEST: f64 = 1e-13;
    let least = SHORTEST * solid.diagonal();
    for edge in &solid.edges {
        let [a, b] = edge.vertices.map(|vertex| solid.vertices[vertex]);
        if edge.vertices[0] != edge.vertices[1] && distance(a, b) <= least {
            let [x, y, z] = a;
            let message = format!("points of an edge coincide at ({x:.4e}, {y:.4e}, {z:.4e})");
            return Err(MeshError::InvalidSolid(message));
        }
    }
    Ok(())
}

impl SurfaceMesh {
    /// Pairs of edges in `repeated` get the same division, with the second one
    /// in the opposite direction if the flag is set. Faces with the names in `copied` get the
    /// same triangles if one is a moved copy of the other.
    pub fn new(
        solid: &Solid,
        repeated: &[([usize; 2], bool)],
        copied: &[[String; 2]],
        options: &MeshOptions,
        wishes: &Wishes,
    ) -> Result<Self, MeshError> {
        check_edges(solid)?;
        let solid_faces = &solid.faces;
        let prepared = prepare(solid).map_err(MeshError::InvalidSolid)?;
        let (solid, copies, twins) = find_copies(prepared, solid, copied);
        let mut mesh = SurfaceMesh {
            points: solid.vertices.clone(),
            sizes: SizeField::new(options.size, options.growth),
            origins: solid.origins,
            edges: Vec::new(),
            faces: Vec::new(),
            minimum_length: 0.0,
            wishes: wishes.clone(),
        };
        let limits: Vec<CurvatureLimit> = solid
            .parts
            .iter()
            .map(|part| {
                let boundary = part.loops.iter().flatten().flat_map(|edge| {
                    let curve = &solid.edges[edge.edge].curve;
                    (0..=4).map(|i| curve.point(f64::from(i) / 4.0))
                });
                let sizes = part.faces.iter();
                let sizes = sizes.flat_map(|&face| {
                    let ceiling = wishes.faces.get(face).copied();
                    solid_faces[face].mesh_size.into_iter().chain(ceiling)
                });
                let limit = CurvatureLimit {
                    surface: part.surface.clone(),
                    max_angle: options.max_angle,
                    floor: 0.0,
                    detail: wishes.floor,
                    is_round: is_round(&part.surface, boundary.clone()),
                    ceiling: sizes.fold(f64::INFINITY, f64::min),
                };
                let floor = match part.surface {
                    // Splines may have arbitrarily sharp bends and corners.
                    Surface::Patch(_) => SMALLEST * options.size,
                    Surface::Cone(_) => boundary.map(|p| 0.15 * limit.at(p)).fold(0.0, f64::max),
                    _ => 0.0,
                };
                CurvatureLimit { floor, ..limit }
            })
            .collect();
        let mut edge_limits: Vec<Vec<CurvatureLimit>> = vec![Vec::new(); solid.edges.len()];
        for (part, limit) in solid.parts.iter().zip(&limits) {
            for edge in part.loops.iter().flatten() {
                edge_limits[edge.edge].push(limit.clone());
            }
        }
        for (edge, limits) in solid.edges.iter().zip(edge_limits) {
            let size = edge.mesh_size.unwrap_or(f64::INFINITY).min(options.size);
            mesh.add_edge(&edge.curve, edge.vertices, size, limits, options)?;
        }
        for &(pair, opposite) in repeated {
            let find = |edge| mesh.origins.iter().position(|&origin| origin == Some(edge));
            if let [Some(first), Some(second)] = pair.map(find) {
                mesh.repeat(first.min(second), first.max(second), opposite);
            }
        }
        for [first, second] in twins {
            mesh.repeat(first, second, false);
        }
        mesh.separate_edges();
        mesh.grade_edges(options.max_angle)?;
        mesh.minimum_length = 1e-3
            * mesh
                .segments()
                .map(|(a, b)| distance(mesh.points[a], mesh.points[b]))
                .fold(options.size, f64::min);
        for (index, part) in solid.parts.iter().enumerate() {
            if copies.iter().any(|copy| copy.copy == index) {
                continue;
            }
            let mut limit = limits[index].clone();
            let mut own = Vec::new();
            for copy in copies.iter().filter(|copy| copy.original == index) {
                limit.ceiling = limit.ceiling.min(limits[copy.copy].ceiling);
                own.push((copy, solid.parts[copy.copy].faces.clone()));
            }
            let name = &solid_faces[part.faces[0]].name;
            mesh.add_face(part, limit, own, options)
                .map_err(|failure| match failure {
                    Failure::Shape(reason) => MeshError::Face {
                        face: name.clone(),
                        reason: reason.to_owned(),
                    },
                    Failure::Other(error) => error,
                })?;
        }
        mesh.recover_segments()?;
        for face in 0..mesh.faces.len() {
            mesh.refine_face(face)?;
        }
        Ok(mesh)
    }

    /// Changes the number of vertices that is allowed.
    pub fn limit_points(&mut self, limit: usize) {
        self.wishes.limit = limit;
    }

    /// Pairs of consecutive vertices along all edges.
    pub fn segments(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.edges
            .iter()
            .flat_map(|edge| edge.vertices.windows(2).map(|pair| (pair[0], pair[1])))
    }

    /// The length of the shortest side of all triangles.
    pub fn shortest_edge(&self) -> f64 {
        let sides = self
            .triangles()
            .flat_map(|([a, b, c], _)| [[a, b], [b, c], [c, a]]);
        sides
            .map(|side| side.map(|v| self.points[v]))
            .fold(f64::INFINITY, |least, [a, b]| least.min(distance(a, b)))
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
            let mut segments = HashSet::default();
            for face in &self.faces {
                let boundary = face.segments();
                for (_, vertices) in face.inside_triangles() {
                    let circle = face.circle(vertices);
                    let shortest = circle.shortest;
                    if circle.radius > 1.3 * shortest
                        && let Some((edge, segment)) =
                            boundary.encroached(&face.chart, circle.center)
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
                self.refine_face(face)?;
            }
        }
        Ok(())
    }

    fn add_edge(
        &mut self,
        curve: &Curve,
        [start, end]: [usize; 2],
        size: f64,
        limits: Vec<CurvatureLimit>,
        options: &MeshOptions,
    ) -> Result<(), MeshError> {
        let mut edge = EdgeMesh {
            curve: curve.clone(),
            limits,
            least: match curve {
                Curve::Spline { .. } => SMALLEST * options.size,
                _ => 0.0,
            },
            floor: self.wishes.floor,
            parameters: Vec::new(),
            vertices: Vec::new(),
            twins: Vec::new(),
        };
        // Places with lower limits than the average are divided later.
        let average = match curve {
            // Cuts through a surface have no curvature of their own.
            Curve::OnSurface { .. } | Curve::Line { .. } if edge.limits.is_empty() => f64::INFINITY,
            _ => {
                let limit = |i| edge.limit((f64::from(i) + 0.5) / 8.0, options.max_angle);
                8.0 / (0..8).map(|i| limit(i).recip()).sum::<f64>()
            }
        };
        let size = size.min(average);
        let count = (curve.length() / size).ceil().max(1.0);
        let needed = count + self.points.len() as f64;
        if needed > self.wishes.limit as f64 {
            return Err(MeshError::too_large(needed));
        }
        let count = count as usize;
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
        edge.parameters = parameters;
        edge.vertices = vertices;
        self.edges.push(edge);
        Ok(())
    }

    /// Gives two edges and all that have their divisions the same one, now and later.
    fn repeat(&mut self, first: usize, second: usize, opposite: bool) {
        if first == second || self.edges[first].twins.iter().any(|t| t.0 == second) {
            return;
        }
        // All edges with their direction relative to the first one.
        let mut group = vec![(first, false)];
        group.extend(&self.edges[first].twins);
        group.push((second, opposite));
        let others = self.edges[second].twins.iter();
        group.extend(others.map(|&(edge, turned)| (edge, turned != opposite)));
        // The finest division is right for all.
        let count = |&(edge, _): &(usize, bool)| self.edges[edge].vertices.len();
        let mut from = group[0];
        for &member in &group[1..] {
            if count(&member) > count(&from) {
                from = member;
            }
        }
        let original = self.edges[from.0].parameters.clone();
        let is_same = |a: usize| a == from.0 || self.edges[from.0].twins.iter().any(|t| t.0 == a);
        let changed: Vec<_> = group.iter().filter(|member| !is_same(member.0)).collect();
        for &&(to, turned) in &changed {
            let mut parameters = original.clone();
            if turned != from.1 {
                parameters.reverse();
                parameters.iter_mut().for_each(|t| *t = 1.0 - *t);
            }
            // Those it has already are moved, so that none remains unused.
            let mut vertices = self.edges[to].vertices.clone();
            let last = vertices.pop().expect("edges have ends");
            for (index, &t) in parameters[..parameters.len() - 1]
                .iter()
                .enumerate()
                .skip(1)
            {
                if index == vertices.len() {
                    vertices.push(self.points.len());
                    self.points.push([0.0; 3]);
                }
                self.points[vertices[index]] = self.edges[to].curve.point(t);
            }
            vertices.push(last);
            self.edges[to].parameters = parameters;
            self.edges[to].vertices = vertices;
        }
        for &(edge, turned) in &group {
            let others = group.iter().filter(|member| member.0 != edge);
            let twins = others.map(|&(other, direction)| (other, direction != turned));
            self.edges[edge].twins = twins.collect();
        }
    }

    /// The segments that are divided together with another one, and whether their
    /// direction is opposite.
    fn twins(&self, edge: usize, segment: usize) -> Vec<(usize, usize, bool)> {
        let EdgeMesh {
            vertices, twins, ..
        } = &self.edges[edge];
        let last = vertices.len() - 2;
        let twins = twins.iter().map(|&(twin, opposite)| {
            let segment = if opposite { last - segment } else { segment };
            (twin, segment, opposite)
        });
        twins.collect()
    }

    /// Divides curved edges that would otherwise coincide with another edge between the
    /// same vertices, so that the region between them would vanish.
    fn separate_edges(&mut self) {
        let mut undivided: HashMap<[usize; 2], Vec<usize>> = HashMap::default();
        for (index, edge) in self.edges.iter().enumerate() {
            if let &[a, b] = &edge.vertices[..] {
                undivided.entry(sorted2([a, b])).or_default().push(index);
            }
        }
        let shared = undivided.into_values().filter(|edges| edges.len() > 1);
        let mut shared: Vec<usize> = shared.flatten().collect();
        shared.sort_unstable();
        for edge in shared {
            // A twin may have been divided already.
            let mesh = &self.edges[edge];
            if mesh.vertices.len() == 2 && !matches!(mesh.curve, Curve::Line { .. }) {
                self.divide(edge, 0);
            }
        }
    }

    /// Lets cells in the volume grow from the size of the triangles, not only of the edges.
    pub fn grade_from_faces(&mut self) {
        let triangles = self.triangles().map(|(vertices, _)| {
            let [a, b, c] = vertices.map(|v| self.points[v]);
            let sides = [distance(a, b), distance(b, c), distance(c, a)];
            SizeSource {
                point: scale(add(add(a, b), c), 1.0 / 3.0),
                size: sides.iter().sum::<f64>() / 3.0,
                reach: 0.0,
            }
        });
        let small = triangles.filter(|source| source.size < 0.7 * self.sizes.maximum);
        let sources = small.chain(self.wishes.sources.iter().copied()).collect();
        self.sizes.set_sources(sources);
    }

    /// Subdivides edges where they bend and near places with small elements.
    fn grade_edges(&mut self, max_angle: f64) -> Result<(), MeshError> {
        self.divide_long(|mesh, segment| segment.length > 1.5 * mesh.limit(segment, max_angle))?;
        // The sizes do not follow the parts made here. Otherwise, each would ask for even
        // smaller ones around it, without an end where sizes hardly grow.
        self.follow_edges();
        self.divide_long(|mesh, segment| {
            let size = mesh.sizes.at(segment.middle);
            segment.length > 1.5 * size.min(mesh.limit(segment, max_angle))
        })?;
        self.follow_edges();
        Ok(())
    }

    /// Lets the sizes grow from those of the edges.
    ///
    /// Parts of an edge that was divided because of these sizes keep them, although they
    /// are shorter.
    fn follow_edges(&mut self) {
        let is_first = self.sizes.is_uniform();
        let segments = self.segments().map(|(a, b)| {
            let [a, b] = [a, b].map(|v| self.points[v]);
            let point = scale(add(a, b), 0.5);
            let known = if is_first { 0.0 } else { self.sizes.at(point) };
            SizeSource {
                point,
                // Edges below the smallest size do not need short ones around them.
                size: distance(a, b).max(self.wishes.floor).max(known),
                reach: 0.0,
            }
        });
        let small = segments.filter(|source| source.size < 0.95 * self.sizes.maximum);
        let sources = small.chain(self.wishes.sources.iter().copied()).collect();
        self.sizes.set_sources(sources);
    }

    /// Divides segments, together with their twins, until none is too long.
    fn divide_long(
        &mut self,
        is_too_long: impl Fn(&Self, &Segment) -> bool,
    ) -> Result<(), MeshError> {
        let is_long = |mesh: &Self, edge: usize, index: usize| {
            let current = &mesh.edges[edge];
            let [a, b] = [0, 1].map(|i| mesh.points[current.vertices[index + i]]);
            let segment = Segment {
                edge,
                middle: scale(add(a, b), 0.5),
                parameter: (current.parameters[index] + current.parameters[index + 1]) / 2.0,
                length: distance(a, b),
            };
            // Where points coincide, there would be no end.
            segment.length > 1e-9 * mesh.sizes.maximum && is_too_long(mesh, &segment)
        };
        loop {
            let mut changed = false;
            for edge in 0..self.edges.len() {
                if self.edges[edge].twins.iter().any(|&(twin, _)| twin < edge) {
                    continue;
                }
                let long: Vec<usize> = (0..self.edges[edge].vertices.len() - 1)
                    .rev()
                    .filter(|&segment| {
                        let mut twins = self.twins(edge, segment).into_iter();
                        is_long(self, edge, segment) || twins.any(|(e, s, _)| is_long(self, e, s))
                    })
                    .collect();
                for segment in long {
                    self.divide(edge, segment);
                    changed = true;
                }
            }
            if !changed {
                return Ok(());
            }
            if self.points.len() > self.wishes.limit {
                return Err(MeshError::too_large(self.points.len() as f64));
            }
        }
    }

    /// The length that the bends at a segment allow.
    fn limit(&self, segment: &Segment, max_angle: f64) -> f64 {
        self.edges[segment.edge].limit(segment.parameter, max_angle)
    }

    /// Adds a vertex near the middle of a segment, and of its twins if there are any.
    ///
    /// Returns the edges and segments with their new vertices.
    fn divide(&mut self, edge: usize, segment: usize) -> Vec<(usize, usize, usize)> {
        let twins = self.twins(edge, segment);
        let parameters = &self.edges[edge].parameters;
        let [a, b] = [parameters[segment], parameters[segment + 1]];
        let t = a + (0.5 + 0.1 * noise(self.points.len())) * (b - a);
        let mut added = Vec::with_capacity(1 + twins.len());
        for (index, segment, opposite) in std::iter::once((edge, segment, false)).chain(twins) {
            let vertex = self.points.len();
            let t = if opposite { 1.0 - t } else { t };
            let edge = &mut self.edges[index];
            edge.parameters.insert(segment + 1, t);
            edge.vertices.insert(segment + 1, vertex);
            self.points.push(edge.curve.point(t));
            added.push((index, segment, vertex));
        }
        added
    }

    /// Finds chart coordinates for the boundary of a face.
    fn trace(&self, part: &Part, chart: &Chart) -> Result<Outline, &'static str> {
        let mut outline = Outline::default();
        // There, rings at the same place are moved apart later.
        let is_torus = chart.periods()[1].is_some();
        let mut used = HashSet::default();
        let mut uses = part.loops.iter().flatten();
        if !is_torus && !uses.all(|edge| used.insert(edge.edge)) {
            return Err("boundary touches itself");
        }
        let turn = chart.periods().into_iter().flatten().fold(0.0, f64::max);
        let same = 1e-9 * if turn > 0.0 { turn } else { self.sizes.maximum };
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
                    // Loops may touch themselves or each other at a vertex.
                    let is_known = |&index: &usize| {
                        let [u, v] = outline.charts[index];
                        outline.vertices[index] == vertex
                            && (u - coordinates[0]).hypot(v - coordinates[1]) <= same
                    };
                    let known = (0..outline.charts.len()).find(|v| !is_torus && is_known(v));
                    let index = known.unwrap_or(outline.charts.len());
                    if known.is_none() {
                        outline.charts.push(coordinates);
                        outline.vertices.push(vertex);
                    }
                    path.push(index);
                    charts.push(index);
                    if is_last {
                        if turns[0].abs() + turns[1].abs() != 1.0 {
                            return Err("boundary with multiple turns around axis");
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
            Surface::Patch(ref patch) => {
                let chart = |turned| Chart::Patch {
                    patch: Arc::clone(patch),
                    turned,
                };
                let mut result = (chart(false), self.trace(part, &chart(false))?);
                if result.1.rings.iter().any(|(_, turns)| turns[1] != 0.0) {
                    result = (chart(true), self.trace(part, &chart(true))?);
                }
                let poles = result.0.poles().unwrap_or_default();
                // Edges can run through a pole between two of their vertices.
                let is_passed = |pole: f64| {
                    let pole = result.0.point([0.0, pole]);
                    loops.iter().any(|path| {
                        let next = path.iter().cycle().skip(1);
                        let mut pairs = path.iter().zip(next);
                        pairs.any(|(&a, &b)| is_between(pole, a, b))
                    })
                };
                let reached = poles.map(|pole| pole.is_some_and(is_passed));
                let is_closed = result.0.periods()[0].is_some();
                if is_closed && poles.iter().all(Option::is_some) {
                    // The face can be all that is outside of its boundaries.
                    let area = |path: &Vec<usize>| {
                        let path: Vec<Point2> = path.iter().map(|&v| result.1.charts[v]).collect();
                        polygon_area(&path)
                    };
                    let areas = result.1.loops.iter().map(area);
                    let largest = areas.max_by(|a, b| a.abs().total_cmp(&b.abs()));
                    let is_outside =
                        result.1.rings.is_empty() && largest.is_some_and(|area| area < 0.0);
                    if is_outside || reached.contains(&true) {
                        let ball = |frame| result.0.as_ball(frame);
                        let any = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).and_then(ball);
                        let any = any.expect("both poles are known");
                        let paths = loops.iter();
                        let paths =
                            paths.map(|path| path.iter().map(|&p| any.on_ball(p)).collect());
                        let paths: Vec<Vec<Point>> = paths.collect();
                        let chart = match sphere_chart([0.0; 3], 1.0, &paths) {
                            Some(Chart::Sphere { frame, .. }) => ball(frame),
                            _ => None,
                        };
                        let chart = chart.ok_or("boundary without enclosed area")?;
                        let outline = self.trace(part, &chart)?;
                        return Ok((chart, outline));
                    }
                }
                if is_closed
                    && reached.contains(&true)
                    && let Some(chart) = result.0.around_pole(reached[1])
                {
                    let outline = self.trace(part, &chart)?;
                    return Ok((chart, outline));
                }
                if let [(_, turns)] = &result.1.rings[..]
                    && let Some(chart) = result.0.around_pole(turns[0] > 0.0)
                {
                    let mut outline = self.trace(part, &chart)?;
                    outline.charts.push([0.0; 2]);
                    outline.vertices.push(self.points.len());
                    self.points.push(chart.point([0.0; 2]));
                    return Ok((chart, outline));
                }
                Ok(result)
            }
            Surface::Sphere { frame, radius } => {
                let chart = sphere_chart(frame.origin, radius, &loops)
                    .ok_or("boundary without enclosed area")?;
                let outline = self.trace(part, &chart)?;
                Ok((chart, outline))
            }
            Surface::Cone(cone) => {
                let radii = || loops.iter().flatten().map(|&p| cone.radius_at(p));
                let reference = radii().fold(0.0, f64::max);
                if radii().any(|r| r < -1e-6 * reference) {
                    return Err("cone extends beyond both sides of tip");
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
                let outline = self.trace(part, &chart)?;
                Ok((chart, outline))
            }
        }
    }

    fn add_face(
        &mut self,
        part: &Part,
        limit: CurvatureLimit,
        copies: Vec<(&PartCopy, Vec<usize>)>,
        options: &MeshOptions,
    ) -> Result<(), Failure> {
        let (chart, mut outline) = self.outline(part)?;
        let mut loops = std::mem::take(&mut outline.loops);
        let rings = std::mem::take(&mut outline.rings);
        match &rings[..] {
            [] => {}
            [(first, first_turns), (second, second_turns)] => {
                if first_turns[0] == 0.0 || second_turns[0] == 0.0 {
                    return Err("boundary with turns in two directions".into());
                }
                let mut paths = [first.clone(), second.clone()];
                if let Some(period) = chart.periods()[1] {
                    // The face lies to the left of its boundary, so it extends
                    // upwards from the ring that runs in positive direction.
                    if first_turns[0] == second_turns[0] {
                        return Err("inconsistent boundary orientation".into());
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
                loops.push(self.cut_open(&mut outline, &chart, &paths, options, limit.clone())?);
            }
            _ => return Err("boundary without finite enclosed area".into()),
        }

        let polygon = |outline: &Outline, path: &[usize]| -> Vec<Point2> {
            path.iter().map(|&v| outline.charts[v]).collect()
        };
        let area = |path: &Vec<usize>| polygon_area(&polygon(&outline, path)).abs();
        let outer = (0..loops.len())
            .max_by(|&a, &b| area(&loops[a]).total_cmp(&area(&loops[b])))
            .ok_or("boundary missing")?;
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
                    .ok_or("opening across seam")?;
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
        for &chart_point in &outline.charts {
            triangulation
                .insert(chart_point, shape(&chart, chart_point))
                .ok_or("boundary touches itself")?;
        }
        let mut vertices = vec![usize::MAX; offset];
        vertices.extend(&outline.vertices);
        for edge in &mut outline.edges {
            edge.vertices.iter_mut().for_each(|v| *v += offset);
        }
        let copies = copies.into_iter().map(|(copy, faces)| {
            let edges = outline.edges.iter();
            let pairs = edges.map(|edge| Some([edge.edge, *copy.edges.get(&edge.edge)?]));
            let pairs = pairs.collect::<Option<Vec<_>>>();
            let pairs = pairs.ok_or("closed surfaces cannot be repeated")?;
            let pairs = pairs.into_iter().flat_map(|pair| {
                let [own, other] = pair.map(|edge| self.edges[edge].vertices.iter().copied());
                own.zip(other)
            });
            let partners: HashMap<usize, usize> = pairs.collect();
            let points = &mut self.points;
            let vertices = vertices.iter().map(|vertex| {
                if *vertex == usize::MAX {
                    return usize::MAX;
                }
                // Those that are not on an edge are new, such as the tip of a cone.
                partners.get(vertex).copied().unwrap_or_else(|| {
                    points.push(add(points[*vertex], copy.shift));
                    points.len() - 1
                })
            });
            Ok(FaceCopy {
                faces,
                vertices: vertices.collect(),
                shift: copy.shift,
                edges: copy.edges.clone(),
            })
        });
        let copies = copies.collect::<Result<Vec<_>, &'static str>>()?;
        self.faces.push(FaceMesh {
            faces: part.faces.clone(),
            chart,
            triangulation,
            vertices,
            edges: outline.edges,
            limit,
            copies,
        });
        Ok(())
    }

    /// Connects two rings by an artificial edge along which the surface is cut.
    fn cut_open(
        &mut self,
        outline: &mut Outline,
        chart: &Chart,
        rings: &[Vec<usize>; 2],
        options: &MeshOptions,
        limit: CurvatureLimit,
    ) -> Result<Vec<usize>, MeshError> {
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
            chart: chart.clone(),
            start: outline.charts[a],
            end: outline.charts[b],
        };
        let ends = [outline.vertices[a], outline.vertices[b]];
        self.add_edge(&curve, ends, options.size, vec![limit], options)?;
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
        Ok(path)
    }

    /// Divides a segment and updates all faces that contain it.
    fn split_segment(&mut self, edge: usize, segment: usize) -> Result<(), MeshError> {
        let ends = [0, 1].map(|i| self.points[self.edges[edge].vertices[segment + i]]);
        if distance(ends[0], ends[1]) < self.minimum_length {
            return Err(MeshError::NoTermination);
        }
        let added = self.divide(edge, segment);
        let vertex_on: HashMap<usize, usize> = added.iter().map(|a| (a.0, a.2)).collect();
        for face in &mut self.faces {
            for &(edge, segment, vertex) in &added {
                face.add_to_edge(edge, segment, self.points[vertex], &vertex_on)?;
            }
        }
        Ok(())
    }

    /// Divides segments until the triangulations of all faces contain them.
    pub fn recover_segments(&mut self) -> Result<(), MeshError> {
        loop {
            let mut missing: HashSet<(usize, usize)> = HashSet::default();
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
        for entry in &mut segments {
            // Twins are divided together.
            let twins = self.twins(entry.0, entry.1);
            let twins = twins.into_iter().map(|(edge, segment, _)| (edge, segment));
            *entry = twins.fold(*entry, std::cmp::min);
        }
        // From back to front, so that the remaining indices stay valid.
        segments.sort_unstable_by(|a, b| b.cmp(a));
        segments.dedup();
        segments
            .into_iter()
            .try_for_each(|(edge, segment)| self.split_segment(edge, segment))
    }

    /// The vertices of all segments with the indices of the edge and the segment.
    pub fn numbered_segments(&self) -> impl Iterator<Item = ((usize, usize), [usize; 2])> + '_ {
        self.edges.iter().enumerate().flat_map(|(index, edge)| {
            let pairs = edge.vertices.windows(2).enumerate();
            pairs.map(move |(segment, pair)| ((index, segment), [pair[0], pair[1]]))
        })
    }

    /// The vertices of all triangles, also of copies, with the index of the face and the
    /// triangle there.
    pub fn numbered_triangles(&self) -> impl Iterator<Item = (Triangle, [usize; 3])> + '_ {
        self.faces.iter().enumerate().flat_map(|(index, face)| {
            face.inside_triangles()
                .flat_map(move |(triangle, vertices)| {
                    let all = face.mesh_vertices(vertices);
                    all.map(move |mesh_vertices| ((index, triangle, vertices), mesh_vertices))
                })
        })
    }

    /// The length of edges that is wanted at a place on a face.
    fn wanted_size(&self, face: &FaceMesh, position: Point2) -> f64 {
        let point = face.chart.point(position);
        let copies = face.copies.iter().map(|copy| add(point, copy.shift));
        let limit = face.curvature_limit(position, point);
        std::iter::once(point)
            .chain(copies)
            .fold(limit, |size, point| size.min(self.sizes.at(point)))
    }

    /// Adds points inside a face until its triangles are small and well shaped.
    fn refine_face(&mut self, index: usize) -> Result<(), MeshError> {
        let mut queue: Vec<(usize, [usize; 3])> = self.faces[index].inside_triangles().collect();
        // The first triangles tell roughly how many there will be, with half as many vertices.
        let face = &self.faces[index];
        let expected = queue.iter().map(|&(_, vertices)| {
            let [a, b, c] = vertices.map(|v| self.points[face.vertices[v]]);
            let area = norm(cross(sub(b, a), sub(c, a))) / 2.0;
            let size = self.wanted_size(face, face.middle(vertices));
            area / (3_f64.sqrt() / 4.0 * size * size)
        });
        let needed = expected.sum::<f64>() / 4.0;
        if needed > self.wishes.limit as f64 {
            return Err(MeshError::too_large(needed));
        }
        let boundary = face.segments();
        while let Some((triangle, vertices)) = queue.pop() {
            let face = &self.faces[index];
            if !face.triangulation.exists(triangle, vertices)
                || !face.triangulation.is_inside(triangle)
            {
                continue;
            }
            let Circle {
                center,
                radius,
                shortest,
            } = face.circle(vertices);
            // An equilateral triangle has a radius of 0.58 times its edge length.
            // Sizes grow from the shortest segments, so much shorter edges only arise where the
            // metric of a surface changes quickly. Better shapes cannot be reached there.
            let wanted = self.wanted_size(face, face.middle(vertices));
            let is_tiny = shortest < 0.1 * wanted;
            // Where the metric changes quickly, that in the middle may not tell the true lengths.
            let corners = vertices.map(|v| self.points[face.vertices[v]]);
            let is_long = (0..3).any(|i| distance(corners[i], corners[(i + 1) % 3]) > 2.0 * wanted);
            if radius <= 0.72 * wanted && (radius <= 1.3 * shortest || is_tiny) && !is_long {
                continue;
            }
            if boundary.encroached(&face.chart, center).is_some() {
                continue;
            }
            if self.points.len() > self.wishes.limit {
                return Err(MeshError::too_large(self.points.len() as f64));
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
        Ok(())
    }

    /// Adds a point to a face. Returns the new triangles unless it is not inside.
    fn insert_in_face(&mut self, index: usize, chart: Point2) -> Option<Vec<usize>> {
        let face = &mut self.faces[index];
        let container = face.triangulation.locate(chart)?;
        if !face.triangulation.is_inside(container) {
            return None;
        }
        let shape = shape(&face.chart, chart);
        let (_, created) = face.triangulation.insert(chart, shape)?;
        face.vertices.push(self.points.len());
        let point = face.chart.point(chart);
        self.points.push(point);
        for copy in &mut face.copies {
            copy.vertices.push(self.points.len());
            self.points.push(add(point, copy.shift));
        }
        Some(created)
    }

    /// Refines the given triangles.
    pub fn refine_triangles(&mut self, mut triangles: Vec<Triangle>) -> Result<(), MeshError> {
        let mut segments = HashSet::default();
        triangles.sort_unstable();
        triangles.dedup();
        let mut boundary = None;
        for (index, triangle, vertices) in triangles {
            let face = &self.faces[index];
            // The segments are divided at the end.
            let known = boundary.take().filter(|(face, _)| *face == index);
            let (_, boundary) = boundary.insert(known.unwrap_or_else(|| (index, face.segments())));
            if !face.triangulation.exists(triangle, vertices) {
                continue;
            }
            let Circle {
                center, shortest, ..
            } = face.circle(vertices);
            if shortest < self.minimum_length {
                return Err(MeshError::NoTermination);
            }
            let middle = face.middle(vertices);
            // Dividing segments that are much shorter already would not change the triangle.
            let is_long = |&(edge, segment): &(usize, usize)| {
                let ends = [0, 1].map(|i| self.edges[edge].vertices[segment + i]);
                distance(self.points[ends[0]], self.points[ends[1]]) > 0.5 * shortest
            };
            let crossed = boundary.crossed(middle, center);
            if let Some(segment) = boundary.encroached(&face.chart, center) {
                segments.insert(segment);
            } else if let Some(segment) = crossed.filter(is_long) {
                segments.insert(segment);
            } else if crossed.is_some() {
                if self.insert_in_face(index, middle).is_none() {
                    return Err(MeshError::NoTermination);
                }
            } else if self.insert_in_face(index, center).is_none()
                && self.insert_in_face(index, middle).is_none()
            {
                return Err(MeshError::NoTermination);
            }
        }
        self.split_segments(segments.into_iter().collect())
    }

    /// Refines triangles that are the same in two faces, so that the thin region between
    /// both faces would vanish. Returns whether there were any.
    pub fn separate_faces(&mut self) -> bool {
        let mut known: HashMap<[usize; 3], usize> = HashMap::default();
        let mut shared = Vec::new();
        for (index, face) in self.faces.iter().enumerate() {
            for (_, vertices) in face.inside_triangles() {
                for key in face.mesh_vertices(vertices).map(sorted3) {
                    if let Some(other) = known.insert(key, index) {
                        shared.push((key, [index, other]));
                    }
                }
            }
        }
        let mut changed = false;
        for (key, faces) in shared {
            for index in faces {
                let face = &self.faces[index];
                if matches!(face.chart, Chart::Plane(_)) {
                    continue;
                }
                let is_same = |vertices: &[usize; 3]| {
                    face.mesh_vertices(*vertices).any(|v| sorted3(v) == key)
                };
                let middle = face
                    .inside_triangles()
                    .map(|triangle| triangle.1)
                    .find(is_same)
                    .map(|vertices| face.middle(vertices));
                if let Some(middle) = middle {
                    changed |= self.insert_in_face(index, middle).is_some();
                }
            }
        }
        changed
    }

    /// Points on the curves and surfaces for the middles of all edges of triangles,
    /// which are given by their sorted vertices.
    pub fn edge_middles(&self) -> HashMap<[usize; 2], Point> {
        let mut middles = HashMap::default();
        for edge in &self.edges {
            for (segment, pair) in edge.vertices.windows(2).enumerate() {
                middles.insert(sorted2([pair[0], pair[1]]), edge.middle(segment));
            }
        }
        for face in &self.faces {
            if matches!(face.chart, Chart::Plane(_)) {
                continue;
            }
            for (_, vertices) in face.inside_triangles() {
                for i in 0..3 {
                    let ends = [vertices[i], vertices[(i + 1) % 3]];
                    let key = sorted2(ends.map(|v| face.vertices[v]));
                    let middle = *middles.entry(key).or_insert_with(|| {
                        let [a, b] = key.map(|v| self.points[v]);
                        let [p, q] = ends.map(|v| face.triangulation.point(v));
                        let near = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0];
                        let chord = scale(add(a, b), 0.5);
                        face.chart.point(face.chart.coordinates_near(chord, near))
                    });
                    for copy in &face.copies {
                        let key = sorted2(ends.map(|v| copy.vertices[v]));
                        middles.entry(key).or_insert(add(middle, copy.shift));
                    }
                }
            }
        }
        middles
    }

    /// Mesh vertices of all triangles together with the indices of their faces.
    pub fn triangles(&self) -> impl Iterator<Item = ([usize; 3], &[usize])> + '_ {
        self.faces.iter().flat_map(|face| {
            let copies = face.copies.iter().map(|copy| (&copy.vertices, &copy.faces));
            let all = std::iter::once((&face.vertices, &face.faces)).chain(copies);
            all.flat_map(|(all, faces)| {
                let triangles = face.inside_triangles();
                triangles.map(move |(_, vertices)| (vertices.map(|v| all[v]), &faces[..]))
            })
        })
    }
}

/// The index of a face, that of a triangle there, and its vertices in the chart.
type Triangle = (usize, usize, [usize; 3]);

/// The metric for insertions, without a common factor that does not matter there.
fn shape(chart: &Chart, position: Point2) -> Metric {
    match chart {
        Chart::Patch { .. } | Chart::PatchPole { .. } | Chart::PatchBall { .. } => {
            chart.metric(position)
        }
        _ => [1.0, 0.0, 1.0],
    }
}

impl FaceMesh {
    /// Adds a point that divides a segment of an edge, if that belongs to the face. The new
    /// vertices are given for this edge and all others that are divided with it.
    fn add_to_edge(
        &mut self,
        edge: usize,
        segment: usize,
        point: Point,
        added: &HashMap<usize, usize>,
    ) -> Result<(), MeshError> {
        for chart_edge in self.edges.iter_mut().filter(|e| e.edge == edge) {
            let ends = [0, 1].map(|i| chart_edge.vertices[segment + i]);
            let [p, q] = ends.map(|v| self.triangulation.point(v));
            let middle = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0];
            let position = self.chart.coordinates_near(point, middle);
            self.triangulation.walls.remove(&sorted2(ends));
            let (chart_vertex, _) = self
                .triangulation
                .insert(position, shape(&self.chart, position))
                .ok_or(MeshError::NoTermination)?;
            self.vertices.push(added[&edge]);
            for copy in &mut self.copies {
                copy.vertices.push(added[&copy.edges[&edge]]);
            }
            chart_edge.vertices.insert(segment + 1, chart_vertex);
        }
        Ok(())
    }

    /// The vertices of the mesh for those of a triangle in the chart, for the face and all
    /// its copies.
    fn mesh_vertices(&self, vertices: [usize; 3]) -> impl Iterator<Item = [usize; 3]> + '_ {
        let copies = self.copies.iter().map(|copy| &copy.vertices);
        let all = std::iter::once(&self.vertices).chain(copies);
        all.map(move |all| vertices.map(|v| all[v]))
    }

    /// The middle of a triangle in the chart.
    fn middle(&self, vertices: [usize; 3]) -> Point2 {
        let corners = vertices.map(|v| self.triangulation.point(v));
        std::array::from_fn(|i| corners.iter().map(|c| c[i]).sum::<f64>() / 3.0)
    }

    fn circle(&self, vertices: [usize; 3]) -> Circle {
        let corners = vertices.map(|v| self.triangulation.point(v));
        let metric = self.chart.metric(self.middle(vertices));
        // Distances from the first corner lose less precision.
        let first = corners[0];
        let stretched = corners.map(|p| stretch([p[0] - first[0], p[1] - first[1]], metric));
        let center = circumcenter(stretched);
        let shortest = (0..3)
            .map(|i| distance2(stretched[i], stretched[(i + 1) % 3]))
            .fold(f64::INFINITY, f64::min);
        let [a, b, c] = metric;
        let v = center[1] / c;
        Circle {
            center: [first[0] + (center[0] - b * v) / a, first[1] + v],
            radius: distance2(center, stretched[0]),
            shortest,
        }
    }

    fn curvature_limit(&self, position: Point2, point: Point) -> f64 {
        match &self.chart {
            Chart::Patch { patch, .. }
            | Chart::PatchPole { patch, .. }
            | Chart::PatchBall { patch, .. } => {
                let position = self.chart.patch_position(position);
                self.limit
                    .with_radius(patch.at(position).curvature_radius())
            }
            _ => self.limit.at(point),
        }
    }

    fn inside_triangles(&self) -> impl Iterator<Item = (usize, [usize; 3])> + '_ {
        self.triangulation
            .triangles()
            .filter(|&t| self.triangulation.is_inside(t))
            .map(|t| (t, self.triangulation.vertices(t)))
    }

    /// The segments of its boundary as they are now.
    fn segments(&self) -> Segments {
        let segments = self.edges.iter().flat_map(|edge| {
            let pairs = edge.vertices.windows(2).enumerate();
            pairs.map(|(index, pair)| {
                let ends = [pair[0], pair[1]].map(|v| self.triangulation.point(v));
                ((edge.edge, index), ends)
            })
        });
        Segments::new(segments.collect())
    }
}

/// The segments of the boundary of a face, with a tree to find some of them.
struct Segments {
    /// Index of the edge and the segment, and the ends in the chart.
    all: Vec<((usize, usize), [Point2; 2])>,
    /// The boxes around the segments from 2k to 2k + 1, then those around pairs of
    /// boxes and so on. Consecutive segments are close to each other.
    levels: Vec<Vec<SegmentBox>>,
}

#[derive(Clone, Copy)]
struct SegmentBox {
    /// The range of the middles.
    low: Point2,
    high: Point2,
    /// The largest distances of the ends from the middles.
    reach: Point2,
}

impl Segments {
    fn new(all: Vec<((usize, usize), [Point2; 2])>) -> Self {
        let own = |(_, [a, b]): &(_, [Point2; 2])| {
            let middle = [0, 1].map(|i| 0.5 * (a[i] + b[i]));
            SegmentBox {
                low: middle,
                high: middle,
                reach: [0, 1].map(|i| 0.5 * (a[i] - b[i]).abs()),
            }
        };
        let unite = |pair: &[SegmentBox]| {
            let mut all = pair[0];
            for other in &pair[1..] {
                for i in 0..2 {
                    all.low[i] = all.low[i].min(other.low[i]);
                    all.high[i] = all.high[i].max(other.high[i]);
                    all.reach[i] = all.reach[i].max(other.reach[i]);
                }
            }
            all
        };
        let boxes: Vec<SegmentBox> = all.iter().map(own).collect();
        let mut levels = vec![boxes.chunks(2).map(unite).collect::<Vec<_>>()];
        while let Some(last) = levels.last().filter(|last| last.len() > 1) {
            levels.push(last.chunks(2).map(unite).collect());
        }
        Segments { all, levels }
    }

    /// The first segment for which a condition holds that no segment in a box without
    /// `may_hold` meets.
    fn find(
        &self,
        may_hold: impl Fn(&SegmentBox) -> bool,
        holds: impl Fn([Point2; 2]) -> bool,
    ) -> Option<(usize, usize)> {
        let mut stack = vec![(self.levels.len() - 1, 0)];
        while let Some((level, index)) = stack.pop() {
            if !self.levels[level].get(index).is_some_and(&may_hold) {
                continue;
            }
            if level > 0 {
                stack.extend([(level - 1, 2 * index + 1), (level - 1, 2 * index)]);
                continue;
            }
            let segments = self.all[2 * index..].iter().take(2);
            if let Some((segment, _)) = segments.into_iter().find(|(_, ends)| holds(*ends)) {
                return Some(*segment);
            }
        }
        None
    }

    /// Edge and segment index of a segment that separates two points.
    fn crossed(&self, from: Point2, to: Point2) -> Option<(usize, usize)> {
        let side = |a: Point2, b: Point2, p: Point2| {
            (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) > 0.0
        };
        let may_hold = |group: &SegmentBox| {
            // Rounding must not matter for segments along an axis.
            (0..2).all(|i| {
                let reach = group.reach[i] + 1e-9 * (group.high[i] - group.low[i]);
                from[i].min(to[i]) <= group.high[i] + reach
                    && from[i].max(to[i]) >= group.low[i] - reach
            })
        };
        self.find(may_hold, |[a, b]| {
            side(a, b, from) != side(a, b, to) && side(from, to, a) != side(from, to, b)
        })
    }

    /// Edge and segment index of a segment whose diametral circle contains the point.
    fn encroached(&self, chart: &Chart, point: Point2) -> Option<(usize, usize)> {
        let metric = shape(chart, point);
        let [a, b, c] = metric;
        let may_hold = |group: &SegmentBox| {
            let [low, high] = [group.low, group.high].map(|p| [p[0] - point[0], p[1] - point[1]]);
            // The smallest size of a number in a range.
            let least = |low: f64, high: f64| low.max(-high).max(0.0);
            let [p, q] = [b * low[1], b * high[1]];
            let distance = [
                least(a * low[0] + p.min(q), a * high[0] + p.max(q)),
                c * least(low[1], high[1]),
            ];
            let radius = stretch(group.reach, [a, b.abs(), c]);
            let square = |[u, v]: Point2| u * u + v * v;
            square(distance) <= (1.0 + 1e-9) * square(radius)
        };
        self.find(may_hold, |[a, b]| encroaches(a, b, point, metric))
    }
}
