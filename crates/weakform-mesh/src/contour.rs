//! The original shape of a mesh, to which points of other meshes are moved.

use std::collections::{HashMap, HashSet};

use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub, unit};

use crate::{Mesh, NONE, facet_vertices};

/// A side with three corners, or two with [`NONE`] as the last one.
pub(crate) type Key = [usize; 3];

/// Surfaces that meet at a larger angle form an edge, if they are given by curved cells.
const CURVED_ANGLE: f64 = 0.2;
/// The same for flat cells, which may stand for something round.
const FLAT_ANGLE: f64 = 0.55;

/// A segment or triangle with bent sides.
pub(crate) struct Piece {
    /// Any number that belongs to it.
    pub tag: usize,
    corners: Vec<Point>,
    /// The bends of the sides `01`, `12` and `20`.
    bends: [Point; 3],
    low: Point,
    high: Point,
}

/// Pieces that belong together, with a tree of boxes.
#[derive(Default)]
pub(crate) struct Group {
    pieces: Vec<Piece>,
    nodes: Vec<Node>,
}

struct Node {
    low: Point,
    high: Point,
    first: usize,
    count: usize,
    /// Nodes of both halves, if it is divided.
    halves: Option<[usize; 2]>,
}

/// The smooth parts of a boundary, the curves between them and their corners.
pub(crate) struct Contour {
    /// The smooth part that each facet belongs to.
    pub facets: HashMap<Key, usize>,
    /// The boundary that each part belongs to.
    pub boundaries: Vec<usize>,
    /// The curve that each edge between smooth parts of a volume belongs to.
    pub edges: HashMap<Key, usize>,
    /// Vertices that cannot move.
    pub corners: HashSet<usize>,
    /// The largest curvature at vertices on curved parts, with the normal there.
    pub curvatures: HashMap<usize, (f64, Point)>,
    faces: Vec<Group>,
    curves: Vec<Group>,
}

pub(crate) fn key(vertices: &[usize]) -> Key {
    let mut key = [NONE; 3];
    key[..vertices.len()].copy_from_slice(vertices);
    key.sort_unstable();
    key
}

impl Piece {
    pub fn new(corners: Vec<Point>, bends: [Point; 3], tag: usize) -> Self {
        // The curve stays within the box of its corners and twice the bends.
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        let count = corners.len();
        let sides = (0..if count == 3 { 3 } else { 1 }).map(|i| {
            let middle = scale(add(corners[i], corners[(i + 1) % count]), 0.5);
            add(middle, scale(bends[i], 2.0))
        });
        for point in corners.iter().copied().chain(sides) {
            low = std::array::from_fn(|i| low[i].min(point[i]));
            high = std::array::from_fn(|i| high[i].max(point[i]));
        }
        Piece {
            tag,
            corners,
            bends,
            low,
            high,
        }
    }

    fn is_flat(&self) -> bool {
        self.bends == [[0.0; 3]; 3]
    }

    /// The position and its derivatives.
    fn at(&self, u: f64, v: f64) -> (Point, [Point; 2]) {
        let l = [1.0 - u - v, u, v];
        let [a, b] = [self.corners[0], self.corners[1]];
        let c = self.corners.get(2).copied().unwrap_or(a);
        let mut point = a;
        let mut slopes = [sub(b, a), sub(c, a)];
        point = add(point, add(scale(slopes[0], u), scale(slopes[1], v)));
        // Derivatives of the barycentric coordinates by `u` and `v`.
        let changes = [[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]];
        for (side, &bend) in self.bends.iter().enumerate() {
            let (i, j) = (side, (side + 1) % 3);
            point = add(point, scale(bend, 4.0 * l[i] * l[j]));
            for (slope, change) in slopes.iter_mut().zip(changes) {
                let factor = 4.0 * (change[i] * l[j] + l[i] * change[j]);
                *slope = add(*slope, scale(bend, factor));
            }
        }
        (point, slopes)
    }

    /// The place of the closest point on the side from one corner to another.
    fn nearest_on_side(&self, side: usize, target: Point) -> [f64; 2] {
        let place = |t: f64| match side {
            0 => (t, 0.0, [1.0, 0.0]),
            1 => (1.0 - t, t, [-1.0, 1.0]),
            _ => (0.0, 1.0 - t, [0.0, -1.0]),
        };
        let mut t = {
            let (start, end) = (
                self.corners[side],
                self.corners[(side + 1) % self.corners.len()],
            );
            let along = sub(end, start);
            (dot(sub(target, start), along) / dot(along, along)).clamp(0.0, 1.0)
        };
        let steps = if self.is_flat() { 0 } else { 8 };
        for _ in 0..steps {
            let (u, v, way) = place(t);
            let (point, slopes) = self.at(u, v);
            let slope = add(scale(slopes[0], way[0]), scale(slopes[1], way[1]));
            let next = t - dot(sub(point, target), slope) / dot(slope, slope);
            let next = next.clamp(0.0, 1.0);
            let change = (next - t).abs();
            t = next;
            if change < 1e-12 {
                break;
            }
        }
        let (u, v, _) = place(t);
        [u, v]
    }

    pub fn nearest(&self, target: Point) -> Point {
        let [u, v] = self.nearest_place(target);
        self.at(u, v).0
    }

    /// The normal of a triangle at the point that is nearest to another one.
    pub fn normal_near(&self, target: Point) -> Option<Point> {
        let [u, v] = self.nearest_place(target);
        let [a, b] = self.at(u, v).1;
        unit(cross(a, b))
    }

    fn nearest_place(&self, target: Point) -> [f64; 2] {
        if self.corners.len() == 2 {
            return self.nearest_on_side(0, target);
        }
        let (mut u, mut v) = (1.0 / 3.0, 1.0 / 3.0);
        for _ in 0..10 {
            let (point, [a, b]) = self.at(u, v);
            let rest = sub(target, point);
            let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
            let determinant = aa * bb - ab * ab;
            let (ra, rb) = (dot(rest, a), dot(rest, b));
            let du = (bb * ra - ab * rb) / determinant;
            let dv = (aa * rb - ab * ra) / determinant;
            // Points far outside have no use.
            u = (u + du).clamp(-1.0, 2.0);
            v = (v + dv).clamp(-1.0, 2.0);
            if du.abs() + dv.abs() < 1e-12 {
                break;
            }
        }
        if u >= 0.0 && v >= 0.0 && u + v <= 1.0 {
            return [u, v];
        }
        let candidates = [0, 1, 2].map(|side| self.nearest_on_side(side, target));
        let distance = |[u, v]: &[f64; 2]| norm(sub(self.at(*u, *v).0, target));
        let best = candidates
            .iter()
            .min_by(|a, b| distance(a).total_cmp(&distance(b)));
        *best.expect("there are three sides")
    }
}

impl Group {
    pub fn new(pieces: Vec<Piece>) -> Self {
        let mut group = Group {
            pieces,
            nodes: Vec::new(),
        };
        group.divide(0, group.pieces.len());
        group
    }

    fn divide(&mut self, first: usize, count: usize) -> usize {
        let pieces = &mut self.pieces[first..first + count];
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for piece in pieces.iter() {
            low = std::array::from_fn(|i| low[i].min(piece.low[i]));
            high = std::array::from_fn(|i| high[i].max(piece.high[i]));
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            low,
            high,
            first,
            count,
            halves: None,
        });
        if count > 4 {
            let extent = |i: usize| high[i] - low[i];
            let axis = (1..3).fold(0, |a, b| if extent(b) > extent(a) { b } else { a });
            let half = count / 2;
            let middle = |piece: &Piece| piece.low[axis] + piece.high[axis];
            pieces.select_nth_unstable_by(half, |a, b| middle(a).total_cmp(&middle(b)));
            let halves = [
                self.divide(first, half),
                self.divide(first + half, count - half),
            ];
            self.nodes[index].halves = Some(halves);
        }
        index
    }

    fn nearest(&self, target: Point) -> Point {
        self.nearest_piece(target).0
    }

    /// The nearest point with the piece that it is on, of which there must be some.
    pub fn nearest_piece(&self, target: Point) -> (Point, &Piece) {
        let distance = |node: usize| {
            let Node { low, high, .. } = &self.nodes[node];
            norm(std::array::from_fn(|i| {
                (low[i] - target[i]).max(target[i] - high[i]).max(0.0)
            }))
        };
        let mut best = (f64::INFINITY, target, 0);
        let mut stack = vec![0];
        while let Some(index) = stack.pop() {
            if distance(index) >= best.0 {
                continue;
            }
            let node = &self.nodes[index];
            if let Some([a, b]) = node.halves {
                if distance(a) < distance(b) {
                    stack.extend([b, a]);
                } else {
                    stack.extend([a, b]);
                }
                continue;
            }
            for index in node.first..node.first + node.count {
                let piece = &self.pieces[index];
                let point = piece.nearest(target);
                let distance = norm(sub(point, target));
                if distance < best.0 {
                    best = (distance, point, index);
                }
            }
        }
        (best.1, &self.pieces[best.2])
    }
}

impl Contour {
    /// Finds the smooth parts of all boundaries and interfaces.
    pub fn new(mesh: &Mesh) -> Self {
        let dimension = mesh.dimension();
        let angle = if mesh.is_curved() {
            CURVED_ANGLE
        } else {
            FLAT_ANGLE
        };
        let limit = angle.cos();
        let edge_ids: HashMap<[usize; 2], usize> = mesh.edges().iter().copied().zip(0..).collect();
        let bend = |a: usize, b: usize| {
            let edge = edge_ids[&[a.min(b), a.max(b)]];
            let middle = scale(add(mesh.vertices()[a], mesh.vertices()[b]), 0.5);
            if mesh.is_curved() {
                sub(mesh.edge_middle(edge), middle)
            } else {
                [0.0; 3]
            }
        };
        let position = |v: usize| mesh.vertices()[v];
        let piece = |vertices: &[usize]| {
            let mut bends = [[0.0; 3]; 3];
            let sides = if vertices.len() == 3 { 3 } else { 1 };
            for (i, target) in bends.iter_mut().enumerate().take(sides) {
                *target = bend(vertices[i], vertices[(i + 1) % vertices.len()]);
            }
            Piece::new(vertices.iter().map(|&v| position(v)).collect(), bends, 0)
        };
        // Facets with their vertices, seen from their first cell.
        let mut sides: Vec<(Vec<usize>, usize)> = Vec::new();
        for facet in mesh.boundary_facets() {
            let own = mesh.cell_vertices(facet.cell);
            let vertices = facet_vertices(dimension, facet.facet).iter();
            sides.push((vertices.map(|&v| own[v]).collect(), facet.boundary.0));
        }
        let pieces: Vec<Piece> = sides.iter().map(|(vertices, _)| piece(vertices)).collect();
        // Facets that share a vertex in a plane, or an edge in space.
        let mut joints: HashMap<Key, Vec<usize>> = HashMap::new();
        for (index, (vertices, _)) in sides.iter().enumerate() {
            for skipped in 0..vertices.len() {
                let mut joint = vertices.clone();
                joint.remove(skipped);
                joints.entry(key(&joint)).or_default().push(index);
            }
        }
        // The direction of a facet at a joint, which is that along it or its normal.
        let direction = |index: usize, joint: &Key| {
            let vertices = &sides[index].0;
            let place = |v: usize| vertices.iter().position(|&other| other == v);
            if dimension == 2 {
                let t = place(joint[0]).unwrap_or(0) as f64;
                let slope = pieces[index].at(t, 0.0).1[0];
                // Away from the joint.
                return scale(slope, (1.0 - 2.0 * t) / norm(slope));
            }
            let mut l = [0.0; 3];
            for &v in joint.iter().take(2) {
                l[place(v).unwrap_or(0)] = 0.5;
            }
            let [a, b] = pieces[index].at(l[1], l[2]).1;
            let normal = cross(a, b);
            scale(normal, 1.0 / norm(normal))
        };
        let is_smooth = |joint: &Key, around: &[usize]| {
            let &[a, b] = around else { return false };
            if sides[a].1 != sides[b].1 {
                return false;
            }
            let cosine = dot(direction(a, joint), direction(b, joint));
            if dimension == 2 {
                return -cosine > limit;
            }
            // Neighbors with the same orientation pass their common edge in opposite ways.
            let turn = |index: usize| {
                let vertices = &sides[index].0;
                let first = vertices.iter().position(|v| *v == joint[0]).unwrap_or(0);
                vertices[(first + 1) % 3] == joint[1]
            };
            let sign = if turn(a) == turn(b) { -1.0 } else { 1.0 };
            sign * cosine > limit
        };
        let mut groups: Vec<usize> = (0..sides.len()).collect();
        let mut sharp: Vec<Key> = Vec::new();
        for (joint, around) in &joints {
            if is_smooth(joint, around) {
                let [a, b] = [around[0], around[1]].map(|i| root(&mut groups, i));
                groups[a.max(b)] = a.min(b);
            } else {
                sharp.push(*joint);
            }
        }
        sharp.sort_unstable();
        let mut numbers: HashMap<usize, usize> = HashMap::new();
        let mut boundaries = Vec::new();
        let mut members: Vec<Vec<Piece>> = Vec::new();
        let mut facets = HashMap::new();
        for (index, own) in pieces.into_iter().enumerate() {
            let next = numbers.len();
            let group = *numbers.entry(root(&mut groups, index)).or_insert(next);
            if group == next {
                boundaries.push(sides[index].1);
                members.push(Vec::new());
            }
            facets.insert(key(&sides[index].0), group);
            members[group].push(own);
        }
        let faces: Vec<Group> = members.into_iter().map(Group::new).collect();
        let mut contour = Contour {
            curvatures: curvatures(mesh, &sides, &bend),
            facets,
            boundaries,
            edges: HashMap::new(),
            corners: HashSet::new(),
            faces,
            curves: Vec::new(),
        };
        if dimension == 2 {
            contour.corners = sharp.iter().map(|joint| joint[0]).collect();
            return contour;
        }
        contour.find_curves(&sharp, &joints, &piece, limit);
        contour
    }

    /// Connects sharp edges of a volume to smooth curves.
    fn find_curves(
        &mut self,
        sharp: &[Key],
        joints: &HashMap<Key, Vec<usize>>,
        piece: &impl Fn(&[usize]) -> Piece,
        limit: f64,
    ) {
        let mut around: HashMap<usize, Vec<usize>> = HashMap::new();
        for (index, joint) in sharp.iter().enumerate() {
            for &vertex in &joint[..2] {
                around.entry(vertex).or_default().push(index);
            }
        }
        let pieces: Vec<Piece> = sharp.iter().map(|joint| piece(&joint[..2])).collect();
        let away = |index: usize, vertex: usize| {
            let t = if sharp[index][0] == vertex { 0.0 } else { 1.0 };
            let slope = pieces[index].at(t, 0.0).1[0];
            scale(slope, (1.0 - 2.0 * t) / norm(slope))
        };
        let mut groups: Vec<usize> = (0..sharp.len()).collect();
        for (&vertex, edges) in &around {
            let is_smooth = match edges[..] {
                [a, b] => {
                    -dot(away(a, vertex), away(b, vertex)) > limit
                        && joints[&sharp[a]].len() == joints[&sharp[b]].len()
                }
                _ => false,
            };
            if is_smooth {
                let [a, b] = [edges[0], edges[1]].map(|i| root(&mut groups, i));
                groups[a.max(b)] = a.min(b);
            } else {
                self.corners.insert(vertex);
            }
        }
        let mut numbers: HashMap<usize, usize> = HashMap::new();
        let mut members: Vec<Vec<Piece>> = Vec::new();
        for (index, own) in pieces.into_iter().enumerate() {
            let next = numbers.len();
            let group = *numbers.entry(root(&mut groups, index)).or_insert(next);
            if group == next {
                members.push(Vec::new());
            }
            self.edges.insert(sharp[index], group);
            members[group].push(own);
        }
        self.curves = members.into_iter().map(Group::new).collect();
    }

    pub fn on_face(&self, face: usize, target: Point) -> Point {
        self.faces[face].nearest(target)
    }

    pub fn on_curve(&self, curve: usize, target: Point) -> Point {
        self.curves[curve].nearest(target)
    }
}

/// The largest curvatures of facets and the normals at their vertices.
fn curvatures(
    mesh: &Mesh,
    sides: &[(Vec<usize>, usize)],
    bend: &impl Fn(usize, usize) -> Point,
) -> HashMap<usize, (f64, Point)> {
    let mut result: HashMap<usize, (f64, Point)> = HashMap::new();
    if !mesh.is_curved() {
        return result;
    }
    for (vertices, _) in sides {
        let points: Vec<Point> = vertices.iter().map(|&v| mesh.vertices()[v]).collect();
        let normal = match points[..] {
            [a, b, c] => cross(sub(b, a), sub(c, a)),
            [a, b, ..] => [b[1] - a[1], a[0] - b[0], 0.0],
            _ => continue,
        };
        let normal = scale(normal, 1.0 / norm(normal));
        let count = if points.len() == 3 { 3 } else { 1 };
        for i in 0..count {
            let (a, b) = (vertices[i], vertices[(i + 1) % vertices.len()]);
            let along = sub(mesh.vertices()[b], mesh.vertices()[a]);
            let curvature = 8.0 * dot(bend(a, b), normal).abs() / dot(along, along);
            for v in [a, b] {
                let known = result.entry(v).or_insert((0.0, normal));
                if curvature > known.0 {
                    *known = (curvature, normal);
                }
            }
        }
    }
    result.retain(|_, (curvature, _)| *curvature > 0.0);
    result
}

fn root(parents: &mut [usize], mut index: usize) -> usize {
    while parents[index] != index {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    index
}
