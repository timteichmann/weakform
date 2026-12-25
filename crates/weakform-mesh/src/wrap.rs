//! Meshes of shapes whose surface has holes, overlaps or parts that cross.
//!
//! A lattice covers the shape. Its points outside are found by flooding, which does not pass
//! through narrow gaps. The cells of the lattice are cut at the surface, whose points then
//! move to the original faces and the edges between them.
//!
//! Points near a cut move there first.

use std::collections::VecDeque;

use weakform_geometry::Solid;
use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub, unit};

use crate::contour::{Group, Piece};
use crate::metric::Metric;
use crate::remesh::count_cells;
use crate::surface::SurfaceMesh;
use crate::{
    FACE_VERTICES, MOST_CELLS, Mesh, MeshError, MeshOptions, NONE, Wishes, quality, signed_volume,
};

#[derive(Clone, Copy, Debug)]
pub struct LooseTriangle {
    pub corners: [Point; 3],
    /// How far the middles of the sides `01`, `12` and `20` are away from their chords.
    pub bends: [Point; 3],
    /// The index of the name.
    pub name: usize,
}

/// Triangles in any arrangement.
#[derive(Clone, Debug, Default)]
pub struct LooseSurface {
    pub triangles: Vec<LooseTriangle>,
    pub names: Vec<String>,
    /// The names of faces that have no triangles because they are damaged.
    pub missing: Vec<String>,
}

/// Points of the lattice at most.
const LARGEST_LATTICE: usize = 20_000_000;
/// Points near a cut, relative to the length of an edge, move there.
const NEAR: f64 = 0.2;
/// Rounds in which points move to the original faces.
const FITTING_ROUNDS: usize = 12;
/// The last of them, in which points follow curved faces.
const CURVED_ROUNDS: usize = 4;
/// Cells do not get worse than this while points move.
const LOWEST_QUALITY: f64 = 0.1;
/// The cosine of the angle between smooth parts of a surface without names: 30 degrees.
const SMOOTH: f64 = 0.866;
/// The same between old and new facets while cells get their final size.
const TURN: f64 = 0.94;
/// The same if the cells are curved and get sizes that suit this.
const CURVED_TURN: f64 = 0.8;

/// The ways from a point of the lattice to those of the cubes that begin there. Tetrahedra
/// follow them along the axes in any order.
const WAYS: [[usize; 3]; 7] = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 1, 0],
    [0, 1, 1],
    [1, 0, 1],
    [1, 1, 1],
];

const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [1, 2, 0],
    [2, 0, 1],
    [0, 2, 1],
    [2, 1, 0],
    [1, 0, 2],
];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Side {
    Unknown,
    /// Close to the surface.
    Near,
    Outside,
    Inside,
    /// On the surface.
    On,
}

struct Lattice {
    origin: Point,
    width: f64,
    counts: [usize; 3],
}

impl Lattice {
    fn len(&self) -> usize {
        self.counts.iter().product()
    }

    fn index(&self, [i, j, k]: [usize; 3]) -> usize {
        i + self.counts[0] * (j + self.counts[1] * k)
    }

    fn place(&self, index: usize) -> [usize; 3] {
        let [a, b, _] = self.counts;
        [index % a, index / a % b, index / (a * b)]
    }

    fn point(&self, place: [usize; 3]) -> Point {
        std::array::from_fn(|i| self.origin[i] + self.width * place[i] as f64)
    }

    /// All points next to one, with the index of the way and whether it leads there.
    fn around(&self, index: usize) -> impl Iterator<Item = (usize, (usize, usize))> + '_ {
        let place = self.place(index);
        WAYS.iter().enumerate().flat_map(move |(way, step)| {
            let ahead = (0..3).all(|i| place[i] + step[i] < self.counts[i]);
            let behind = (0..3).all(|i| place[i] >= step[i]);
            let ahead = ahead.then(|| {
                let other = self.index(std::array::from_fn(|i| place[i] + step[i]));
                (other, (index, way))
            });
            let behind = behind.then(|| {
                let other = self.index(std::array::from_fn(|i| place[i] - step[i]));
                (other, (other, way))
            });
            ahead.into_iter().chain(behind)
        })
    }

    /// The places in a box.
    fn within(&self, low: Point, high: Point) -> Vec<[usize; 3]> {
        let bound = |x: f64, i: usize| ((x - self.origin[i]) / self.width).max(0.0) as usize;
        let ranges: [std::ops::Range<usize>; 3] =
            std::array::from_fn(|i| bound(low[i], i)..(bound(high[i], i) + 2).min(self.counts[i]));
        let [x, y, z] = ranges;
        z.flat_map(|k| {
            let x = x.clone();
            y.clone()
                .flat_map(move |j| x.clone().map(move |i| [i, j, k]))
        })
        .collect()
    }
}

/// Divides triangles until their sides have at most a length.
fn divide(corners: [Point; 3], longest: f64, result: &mut Vec<[Point; 3]>) {
    let [a, b, c] = corners;
    let sides = [distance(a, b), distance(b, c), distance(c, a)];
    let long = (0..3).fold(0, |i, j| if sides[j] > sides[i] { j } else { i });
    if sides[long] <= longest {
        result.push(corners);
        return;
    }
    let [p, q, r] = [0, 1, 2].map(|i| corners[(long + i) % 3]);
    let middle = scale(add(p, q), 0.5);
    divide([p, middle, r], longest, result);
    divide([middle, q, r], longest, result);
}

/// The part of a way at which it crosses a triangle.
fn crossing(start: Point, way: Point, [a, b, c]: [Point; 3]) -> Option<f64> {
    const EDGE: f64 = -1e-9;
    let (u, v) = (sub(b, a), sub(c, a));
    let normal = cross(u, v);
    let slope = dot(way, normal);
    if slope.abs() <= 1e-12 * norm(way) * norm(normal) {
        return None;
    }
    let t = dot(sub(a, start), normal) / slope;
    if !(0.0..=1.0).contains(&t) {
        return None;
    }
    let offset = sub(add(start, scale(way, t)), a);
    let square = dot(normal, normal);
    let second = dot(cross(offset, v), normal) / square;
    let third = dot(cross(u, offset), normal) / square;
    (second >= EDGE && third >= EDGE && second + third <= 1.0 - EDGE).then_some(t)
}

impl LooseSurface {
    /// Triangles for all faces of a solid that need not enclose a volume.
    pub fn new(solid: &Solid, options: &MeshOptions) -> Self {
        let mut result = LooseSurface::default();
        for face in &solid.faces {
            let single = Solid {
                vertices: solid.vertices.clone(),
                edges: solid.edges.clone(),
                faces: vec![face.clone()],
                bodies: Vec::new(),
            };
            let Ok(surface) = SurfaceMesh::new(&single, &[], &[], options, &Wishes::default())
            else {
                result.missing.push(face.name.clone());
                continue;
            };
            let name = result.names.iter().position(|name| *name == face.name);
            let name = name.unwrap_or_else(|| {
                result.names.push(face.name.clone());
                result.names.len() - 1
            });
            let middles = surface.edge_middles();
            let bend = |a: usize, b: usize| {
                let middle = scale(add(surface.points[a], surface.points[b]), 0.5);
                let known = middles.get(&[a.min(b), a.max(b)]);
                known.map_or([0.0; 3], |&point| sub(point, middle))
            };
            let triangles = surface.triangles();
            let triangles = triangles.map(|([a, b, c], _)| LooseTriangle {
                corners: [a, b, c].map(|v| surface.points[v]),
                bends: [bend(a, b), bend(b, c), bend(c, a)],
                name,
            });
            result.triangles.extend(triangles);
        }
        result
    }

    /// Triangles without names.
    pub fn from_triangles(triangles: &[[Point; 3]]) -> Self {
        LooseSurface {
            triangles: triangles
                .iter()
                .map(|&corners| LooseTriangle {
                    corners,
                    bends: [[0.0; 3]; 3],
                    name: 0,
                })
                .collect(),
            ..LooseSurface::default()
        }
    }

    /// The diagonal of the box around all triangles.
    pub fn diagonal(&self) -> f64 {
        let extent: Point = std::array::from_fn(|axis| {
            let corners = self.triangles.iter().flat_map(|t| &t.corners);
            let values = corners.map(|point| point[axis]);
            let low = values.clone().fold(f64::INFINITY, f64::min);
            (values.fold(f64::NEG_INFINITY, f64::max) - low).max(0.0)
        });
        norm(extent)
    }

    /// What a wrapped mesh has lost.
    pub fn notes(&self, mesh: &Mesh, width: f64) -> Vec<String> {
        let volume: f64 = (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum();
        let mut notes = vec![format!("Wrap: width {width:.1e} m, volume {volume:.4e} m³")];
        let names = self.names.iter();
        let lost = names.filter(|name| !mesh.boundary_names().contains(name));
        let lost: Vec<&str> = lost.map(String::as_str).collect();
        let missing: Vec<&str> = self.missing.iter().map(String::as_str).collect();
        for (names, what) in [(lost, "Faces lost"), (missing, "Damaged faces ignored")] {
            if !names.is_empty() {
                notes.push(format!("Wrap: {what}: {}", names.join(", ")));
            }
        }
        notes
    }

    /// The mesh of what the triangles enclose, apart from gaps up to twice the `width`.
    ///
    /// Details smaller than the width are lost, and everything becomes a single domain. Parts
    /// thinner than three times the width are lost as well where they have holes. Cells
    /// get the size of the options where the shape allows it. Without names, boundaries are
    /// called `face_1`, ... and end at sharp edges.
    pub fn wrapped(&self, width: f64, options: &MeshOptions) -> Result<Mesh, MeshError> {
        options.validate()?;
        if !(width > 0.0 && width.is_finite()) {
            return Err(MeshError::InvalidOptions);
        }
        let mut wrap = Wrap::new(self, width)?;
        wrap.flood();
        let cells = wrap.cut();
        let mut body = Body::new(wrap.points, cells, width)?;
        let faces = self.curved_faces();
        for round in 0..FITTING_ROUNDS {
            // Edges have to be found before points can follow curved faces.
            let is_last = round + CURVED_ROUNDS >= FITTING_ROUNDS;
            body.fit(&wrap.group, if is_last { &faces } else { &[] });
        }
        let mut mesh = body.finish(&wrap.group, &self.names)?;
        self.bend(&mut mesh, &faces, width);
        let turn = if mesh.is_curved() { CURVED_TURN } else { TURN };
        let metric = Metric::uniform(options.size, 3);
        let mut metrics = vec![metric; mesh.vertices().len()];
        mesh.limit_metrics(&mut metrics, options.growth);
        if count_cells(&mesh, &metrics) > MOST_CELLS as f64 {
            return Err(MeshError::TooLarge { shortest: 0.0 });
        }
        Ok(mesh.remeshed_with(&metrics, turn))
    }

    /// All triangles that have an area.
    fn pieces(&self) -> impl Iterator<Item = Piece> + '_ {
        let has_area = |t: &&LooseTriangle| {
            let [a, b, c] = t.corners;
            norm(cross(sub(b, a), sub(c, a))) > 0.0
        };
        let triangles = self.triangles.iter().filter(has_area);
        triangles.map(|t| Piece::new(t.corners.to_vec(), t.bends, t.name))
    }

    /// The faces by their names, or nothing if all are flat.
    fn curved_faces(&self) -> Vec<Group> {
        let is_flat = self.triangles.iter().all(|t| t.bends == [[0.0; 3]; 3]);
        if is_flat || self.names.is_empty() {
            return Vec::new();
        }
        let mut pieces: Vec<Vec<Piece>> = self.names.iter().map(|_| Vec::new()).collect();
        for piece in self.pieces() {
            pieces[piece.tag].push(piece);
        }
        pieces.into_iter().map(Group::new).collect()
    }

    /// Moves the middles of edges to the original faces if these are curved.
    fn bend(&self, mesh: &mut Mesh, faces: &[Group], width: f64) {
        const STEPS: usize = 4;
        if faces.is_empty() {
            return;
        }
        let names = mesh.boundary_names().iter();
        let position = |name: &String| self.names.iter().position(|other| other == name);
        let groups: Vec<&Group> = names.filter_map(position).map(|i| &faces[i]).collect();
        // The one or two faces at each edge of the surface.
        let mut sides: HashMap<[usize; 2], Vec<usize>> = HashMap::default();
        for facet in mesh.boundary_facets() {
            let own = mesh.cell_vertices(facet.cell);
            let [a, b, c] = FACE_VERTICES[facet.facet].map(|v| own[v]);
            for (a, b) in [(a, b), (b, c), (c, a)] {
                let around = sides.entry([a.min(b), a.max(b)]).or_default();
                if !around.contains(&facet.boundary.0) {
                    around.push(facet.boundary.0);
                }
            }
        }
        // The nearest point on one face or on the curve between two.
        let project = |start: Point, around: &[usize]| {
            let mut point = start;
            for _ in 0..STEPS {
                let mut planes = Vec::new();
                for &face in around {
                    let group = groups[face];
                    let (nearest, piece) = group.nearest_piece(point);
                    planes.push((nearest, piece.normal_near(point)?));
                }
                let gap = |(nearest, normal): (Point, Point)| dot(sub(nearest, point), normal);
                point = match planes[..] {
                    [first, second] if dot(first.1, second.1).abs() < 0.98 => {
                        // The shortest way to the line where both planes meet.
                        let (p, q) = (gap(first), gap(second));
                        let cosine = dot(first.1, second.1);
                        let rest = 1.0 - cosine * cosine;
                        let step = add(
                            scale(first.1, (p - cosine * q) / rest),
                            scale(second.1, (q - cosine * p) / rest),
                        );
                        add(point, step)
                    }
                    // The nearest point itself may be at the rim of a hole.
                    [first, ..] => add(point, scale(first.1, gap(first))),
                    [] => return None,
                };
            }
            // In gaps there is nothing to follow.
            (distance(point, start) < 0.5 * width).then_some(point)
        };
        // Vertices may be a little away from the faces, which does not bend an edge.
        let middle = |edge: [usize; 2], around: &[usize]| {
            let [a, b] = edge.map(|v| mesh.vertices()[v]);
            let center = scale(add(a, b), 0.5);
            let ends = add(project(a, around)?, project(b, around)?);
            let bend = sub(project(center, around)?, scale(ends, 0.5));
            (norm(bend) < 0.15 * distance(a, b)).then_some((edge, add(center, bend)))
        };
        let middles = sides
            .iter()
            .filter_map(|(edge, faces)| middle(*edge, faces));
        let middles: HashMap<[usize; 2], Point> = middles.collect();
        mesh.bend_edges(&middles);
    }
}

struct Wrap {
    lattice: Lattice,
    /// Those of the lattice, and then those in which cells are cut.
    points: Vec<Point>,
    sides: Vec<Side>,
    /// Where ways between points cross the surface for the first and for the last time.
    crossings: HashMap<(usize, usize), [f64; 2]>,
    /// The original triangles.
    group: Group,
}

impl Wrap {
    fn new(surface: &LooseSurface, width: f64) -> Result<Self, MeshError> {
        let corners = || surface.triangles.iter().flat_map(|t| &t.corners);
        if surface.triangles.is_empty() {
            return Err(MeshError::Inconsistent);
        }
        let bound = |start: f64, choose: fn(f64, f64) -> f64| -> Point {
            std::array::from_fn(|i| corners().map(|p| p[i]).fold(start, choose))
        };
        let (low, high) = (
            bound(f64::INFINITY, f64::min),
            bound(f64::NEG_INFINITY, f64::max),
        );
        // Some way around the shape has to be free. The odd shift avoids points on planes.
        let origin = [0.5, 0.47, 0.53].map(|x| 3.0 + x);
        let origin: Point = std::array::from_fn(|i| low[i] - origin[i] * width);
        let counts = std::array::from_fn(|i| ((high[i] - low[i]) / width) as usize)
            .map(|count| count.saturating_add(9));
        let lattice = Lattice {
            origin,
            width,
            counts,
        };
        let count = counts.iter().try_fold(1usize, |n, &c| n.checked_mul(c));
        if count.is_none_or(|count| count > LARGEST_LATTICE) {
            return Err(MeshError::TooLarge { shortest: 0.0 });
        }
        let mut parts = Vec::new();
        for triangle in &surface.triangles {
            divide(triangle.corners, 3.0 * width, &mut parts);
        }
        let mut sides = vec![Side::Unknown; lattice.len()];
        let mut crossings: HashMap<(usize, usize), [f64; 2]> = HashMap::default();
        for corners in parts {
            let piece = Piece::new(corners.to_vec(), [[0.0; 3]; 3], 0);
            let low =
                std::array::from_fn(|i| corners.iter().map(|p| p[i]).fold(f64::MAX, f64::min));
            let high =
                std::array::from_fn(|i| corners.iter().map(|p| p[i]).fold(f64::MIN, f64::max));
            for place in lattice.within(low.map(|x| x - width), high.map(|x| x + width)) {
                let index = lattice.index(place);
                let point = lattice.point(place);
                if sides[index] != Side::Near && distance(piece.nearest(point), point) <= width {
                    sides[index] = Side::Near;
                }
                for (way, step) in WAYS.iter().enumerate() {
                    if (0..3).any(|i| place[i] + step[i] >= lattice.counts[i]) {
                        continue;
                    }
                    let step = step.map(|n| n as f64 * width);
                    if let Some(t) = crossing(point, step, corners) {
                        let known = crossings.entry((index, way)).or_insert([t; 2]);
                        *known = [known[0].min(t), known[1].max(t)];
                    }
                }
            }
        }
        Ok(Wrap {
            points: (0..lattice.len())
                .map(|i| lattice.point(lattice.place(i)))
                .collect(),
            lattice,
            sides,
            crossings,
            group: Group::new(surface.pieces().collect()),
        })
    }

    /// Finds the points outside.
    fn flood(&mut self) {
        let mut queue = VecDeque::from([0]);
        self.sides[0] = Side::Outside;
        // Points near the surface close all gaps.
        while let Some(index) = queue.pop_front() {
            for (other, _) in self.lattice.around(index) {
                if self.sides[other] == Side::Unknown {
                    self.sides[other] = Side::Outside;
                    queue.push_back(other);
                }
            }
        }
        for side in &mut self.sides {
            if *side == Side::Unknown {
                *side = Side::Inside;
            }
        }
        // They belong to the side from which they are reached first without a crossing.
        let is_known = |side: Side| side != Side::Near;
        queue.extend((0..self.sides.len()).filter(|&i| is_known(self.sides[i])));
        while let Some(index) = queue.pop_front() {
            for (other, way) in self.lattice.around(index) {
                if self.sides[other] == Side::Near && !self.crossings.contains_key(&way) {
                    self.sides[other] = self.sides[index];
                    queue.push_back(other);
                }
            }
        }
        for side in &mut self.sides {
            if *side == Side::Near {
                *side = Side::Inside;
            }
        }
    }

    /// The place where the way between two points on different sides crosses the surface,
    /// seen from the first one.
    fn cut_between(&self, from: usize, to: usize) -> f64 {
        let (first, second) = (from.min(to), from.max(to));
        let [a, b] = [first, second].map(|i| self.lattice.place(i));
        let step: [usize; 3] = std::array::from_fn(|i| b[i].wrapping_sub(a[i]));
        let way = WAYS.iter().position(|way| *way == step);
        let known = way.and_then(|way| self.crossings.get(&(first, way)));
        // The outermost crossing counts. In a gap there is none.
        let Some([low, high]) = known else {
            return 0.5;
        };
        let t = if self.sides[first] == Side::Outside {
            *low
        } else {
            *high
        };
        if from == first { t } else { 1.0 - t }
    }

    /// Cuts the cells of the lattice and returns those inside.
    fn cut(&mut self) -> Vec<[usize; 4]> {
        let is_cut = |a: Side, b: Side| {
            matches!(
                (a, b),
                (Side::Inside, Side::Outside) | (Side::Outside, Side::Inside)
            )
        };
        let mut cells: Vec<[usize; 4]> = Vec::new();
        for index in 0..self.lattice.len() {
            let place = self.lattice.place(index);
            if (0..3).any(|i| place[i] + 1 >= self.lattice.counts[i]) {
                continue;
            }
            for (number, order) in ORDERS.iter().enumerate() {
                let mut corner = place;
                let mut cell = [index; 4];
                for (axis, v) in order.iter().zip(&mut cell[1..]) {
                    corner[*axis] += 1;
                    *v = self.lattice.index(corner);
                }
                if number >= 3 {
                    cell.swap(2, 3);
                }
                if cell.iter().any(|&v| self.sides[v] == Side::Inside) {
                    cells.push(cell);
                }
            }
        }
        // Points close to the surface move there, unless that turns a cell inside out.
        let mut moves: HashMap<usize, (f64, Point)> = HashMap::default();
        for cell in &cells {
            for (i, &a) in cell.iter().enumerate() {
                for &b in cell[..i].iter().chain(&cell[i + 1..]) {
                    if is_cut(self.sides[a], self.sides[b]) {
                        let t = self.cut_between(a, b);
                        let way = sub(self.points[b], self.points[a]);
                        let length = t * norm(way);
                        if t < NEAR && moves.get(&a).is_none_or(|(known, _)| length < *known) {
                            moves.insert(a, (length, add(self.points[a], scale(way, t))));
                        }
                    }
                }
            }
        }
        loop {
            let position = |v: usize| moves.get(&v).map_or(self.points[v], |(_, point)| *point);
            let least = 0.1 * self.lattice.width.powi(3) / 6.0;
            let turned = cells
                .iter()
                .filter(|cell| signed_volume(cell.map(position)) < least);
            let blocked: Vec<usize> = turned.flatten().copied().collect();
            let count = moves.len();
            blocked.iter().for_each(|v| {
                moves.remove(v);
            });
            if moves.len() == count {
                break;
            }
        }
        let mut cuts: HashMap<[usize; 2], usize> = HashMap::default();
        let mut positions = Vec::new();
        for cell in &cells {
            for (i, &a) in cell.iter().enumerate() {
                for &b in &cell[..i] {
                    let is_free = !moves.contains_key(&a) && !moves.contains_key(&b);
                    if is_free && is_cut(self.sides[a], self.sides[b]) {
                        cuts.entry([a.min(b), a.max(b)]).or_insert_with(|| {
                            let way = sub(self.points[b], self.points[a]);
                            let t = self.cut_between(a, b).clamp(0.02, 0.98);
                            positions.push(add(self.points[a], scale(way, t)));
                            self.points.len() + positions.len() - 1
                        });
                    }
                }
            }
        }
        self.points.append(&mut positions);
        self.sides.resize(self.points.len(), Side::On);
        for (v, (_, point)) in moves {
            self.points[v] = point;
            self.sides[v] = Side::On;
        }
        // Edges are cut in the order of their points, which is the same for all cells there.
        let mut result = Vec::new();
        while let Some(cell) = cells.pop() {
            let edges = (0..4).flat_map(|i| (0..i).map(move |j| (i, j)));
            let cut = edges
                .filter(|&(i, j)| is_cut(self.sides[cell[i]], self.sides[cell[j]]))
                .min_by_key(|&(i, j)| [cell[i].min(cell[j]), cell[i].max(cell[j])]);
            if let Some((i, j)) = cut {
                let new = cuts[&[cell[i].min(cell[j]), cell[i].max(cell[j])]];
                for corner in [i, j] {
                    let mut part = cell;
                    part[corner] = new;
                    cells.push(part);
                }
            } else if cell.iter().any(|&v| self.sides[v] == Side::Inside) {
                result.push(cell);
            }
        }
        result
    }
}

/// The cells inside, whose surface moves to that of the shape.
struct Body {
    points: Vec<Point>,
    cells: Vec<[usize; 4]>,
    incident: Vec<Vec<usize>>,
    /// The outer sides around each point.
    sides: Vec<Vec<[usize; 3]>>,
    width: f64,
}

/// Outer sides of cells, ordered counterclockwise when seen from outside.
fn outer_sides(cells: &[[usize; 4]]) -> Vec<[usize; 3]> {
    let mut open: HashMap<[usize; 3], [usize; 3]> = HashMap::default();
    for cell in cells {
        for face in FACE_VERTICES {
            let side = face.map(|v| cell[v]);
            let mut key = side;
            key.sort_unstable();
            if open.remove(&key).is_none() {
                open.insert(key, side);
            }
        }
    }
    let mut sides: Vec<[usize; 3]> = open.into_values().collect();
    sides.sort_unstable();
    sides
}

impl Body {
    fn new(points: Vec<Point>, mut cells: Vec<[usize; 4]>, width: f64) -> Result<Self, MeshError> {
        // Separate pieces count if they are larger than the lattice.
        let mut parents: Vec<usize> = (0..points.len()).collect();
        let pairs = cells.iter().flat_map(|c| c[1..].iter().map(|&v| [c[0], v]));
        crate::repeat::unite(&mut parents, pairs);
        let mut volumes: HashMap<usize, f64> = HashMap::default();
        let volume = |cell: &[usize; 4]| signed_volume(cell.map(|v| points[v]));
        cells.retain(|cell| volume(cell) > 1e-9 * width.powi(3));
        for cell in &cells {
            *volumes.entry(parents[cell[0]]).or_default() += volume(cell);
        }
        cells.retain(|cell| volumes[&parents[cell[0]]] > 8.0 * width.powi(3));
        if cells.is_empty() {
            return Err(MeshError::Open);
        }
        let mut numbers = vec![NONE; points.len()];
        let mut used = Vec::new();
        for v in cells.iter_mut().flatten() {
            if numbers[*v] == NONE {
                numbers[*v] = used.len();
                used.push(points[*v]);
            }
            *v = numbers[*v];
        }
        let mut incident = vec![Vec::new(); used.len()];
        for (index, cell) in cells.iter().enumerate() {
            cell.iter().for_each(|&v| incident[v].push(index));
        }
        let mut sides = vec![Vec::new(); used.len()];
        for side in outer_sides(&cells) {
            side.iter().for_each(|&v| sides[v].push(side));
        }
        Ok(Body {
            points: used,
            cells,
            incident,
            sides,
            width,
        })
    }

    fn corners(&self, side: &[usize; 3]) -> [Point; 3] {
        side.map(|v| self.points[v])
    }

    /// The nearest original triangle that faces the same way, as a point with a normal and
    /// the name. In a gap there is none.
    fn original(&self, side: &[usize; 3], group: &Group) -> Option<(Point, Point, usize)> {
        let [a, b, c] = self.corners(side);
        let center = scale(add(add(a, b), c), 1.0 / 3.0);
        let normal = unit(cross(sub(b, a), sub(c, a)))?;
        let (point, piece) = group.nearest_piece(center);
        let own = piece.normal_near(center)?;
        let is_near = distance(point, center) < 1.5 * self.width;
        (is_near && dot(own, normal).abs() > 0.3).then_some((point, own, piece.tag))
    }

    /// Moves points of the surface to where the planes of the original triangles meet that
    /// are next to the sides around them. All points stay close to the middle of these.
    ///
    /// This minimizes the squared distances from the planes.
    fn fit(&mut self, group: &Group, faces: &[Group]) {
        /// How much the middle counts, compared to the planes.
        const MIDDLE: f64 = 1e-3;
        for v in 0..self.points.len() {
            let start = self.points[v];
            let mut target = [0.0; 3];
            let mut others = 0.0;
            if self.sides[v].is_empty() {
                // Points inside only make room.
                let around = self.incident[v].iter().flat_map(|&c| self.cells[c]);
                for other in around.filter(|&other| other != v) {
                    target = add(target, self.points[other]);
                    others += 1.0;
                }
                self.move_point(v, scale(target, 1.0 / others));
                continue;
            }
            let mut planes = Vec::new();
            for side in &self.sides[v] {
                let [a, b, c] = self.corners(side);
                target = add(target, scale(add(add(a, b), c), 1.0 / 3.0));
                others += 1.0;
                if let Some((point, normal, name)) = self.original(side, group) {
                    let plane = faces.get(name).and_then(|face| {
                        let (point, piece) = face.nearest_piece(start);
                        let own = piece.normal_near(start)?;
                        // Otherwise it belongs to another part of the same face.
                        (dot(own, normal) > 0.9).then_some((point, own))
                    });
                    planes.push(plane.unwrap_or((point, normal)));
                }
            }
            let middle = scale(target, 1.0 / others);
            // Least squares of the distances from all planes and from the middle.
            let mut matrix = [[0.0; 3]; 3];
            let mut right = scale(sub(middle, start), MIDDLE);
            for (i, row) in matrix.iter_mut().enumerate() {
                row[i] = MIDDLE;
            }
            let share = 1.0 / planes.len().max(1) as f64;
            for (point, normal) in planes {
                let gap = dot(sub(point, start), normal);
                right = add(right, scale(normal, share * gap));
                for (row, x) in matrix.iter_mut().zip(normal) {
                    *row = add(*row, scale(normal, share * x));
                }
            }
            let [a, b, c] = matrix;
            let volume = dot(a, cross(b, c));
            let step = [
                dot(right, cross(b, c)) / volume,
                dot(right, cross(c, a)) / volume,
                dot(right, cross(a, b)) / volume,
            ];
            // Planes that are almost parallel meet far away.
            let length = norm(step);
            let factor = (0.7 * self.width / length).min(1.0);
            self.move_point(v, add(start, scale(step, factor)));
        }
    }

    fn worst(&self, v: usize) -> f64 {
        let around = self.incident[v].iter();
        let qualities = around.map(|&c| quality(self.cells[c].map(|v| self.points[v])));
        qualities.fold(f64::INFINITY, f64::min)
    }

    fn move_point(&mut self, v: usize, target: Point) {
        let start = self.points[v];
        let least = self.worst(v).min(LOWEST_QUALITY);
        for factor in [1.0, 0.5, 0.25] {
            self.points[v] = add(start, scale(sub(target, start), factor));
            if self.worst(v) >= least {
                return;
            }
        }
        self.points[v] = start;
    }

    /// The mesh with names for its boundaries.
    fn finish(self, group: &Group, names: &[String]) -> Result<Mesh, MeshError> {
        let sides = outer_sides(&self.cells);
        let mut known: HashMap<[usize; 3], usize> = HashMap::default();
        let mut names = names.to_vec();
        let sorted = |mut side: [usize; 3]| {
            side.sort_unstable();
            side
        };
        if names.is_empty() {
            names = self.name_smooth_parts(&sides, &mut known);
        } else {
            for side in &sides {
                let name = match self.original(side, group) {
                    Some((_, _, name)) => name,
                    None => {
                        let [a, b, c] = self.corners(side);
                        let center = scale(add(add(a, b), c), 1.0 / 3.0);
                        group.nearest_piece(center).1.tag
                    }
                };
                known.insert(sorted(*side), name);
            }
        }
        // A name without a side would have no facets.
        let mut numbers = vec![NONE; names.len()];
        let mut used = Vec::new();
        let mut keys: Vec<_> = known.iter_mut().collect();
        keys.sort_unstable_by_key(|(_, name)| **name);
        for (_, name) in keys {
            if numbers[*name] == NONE {
                numbers[*name] = used.len();
                used.push(names[*name].clone());
            }
            *name = numbers[*name];
        }
        Ok(Mesh::new(self.points, self.cells, used, |side| {
            known.get(side).copied()
        }))
    }

    /// Gives sides the same name if they are connected without a sharp edge.
    fn name_smooth_parts(
        &self,
        sides: &[[usize; 3]],
        known: &mut HashMap<[usize; 3], usize>,
    ) -> Vec<String> {
        let normal = |side: &[usize; 3]| {
            let [a, b, c] = self.corners(side);
            unit(cross(sub(b, a), sub(c, a))).unwrap_or_default()
        };
        let mut parents: Vec<usize> = (0..sides.len()).collect();
        let mut edges: HashMap<[usize; 2], usize> = HashMap::default();
        let mut pairs = Vec::new();
        for (index, side) in sides.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (side[i], side[(i + 1) % 3]);
                if let Some(other) = edges.insert([a.min(b), a.max(b)], index)
                    && dot(normal(side), normal(&sides[other])) > SMOOTH
                {
                    pairs.push([index, other]);
                }
            }
        }
        crate::repeat::unite(&mut parents, pairs);
        let mut numbers: HashMap<usize, usize> = HashMap::default();
        for (index, side) in sides.iter().enumerate() {
            let next = numbers.len();
            let mut key = *side;
            key.sort_unstable();
            known.insert(key, *numbers.entry(parents[index]).or_insert(next));
        }
        (1..=numbers.len()).map(|n| format!("face_{n}")).collect()
    }
}
