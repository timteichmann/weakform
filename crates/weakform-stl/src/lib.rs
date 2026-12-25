//! Import of solids from STL files, which describe their surface by triangles.
//!
//! Triangles in a common plane become one face. Faces that meet at a small angle
//! get the same name, since they usually approximate a single curved surface.
//!
//! The format has no official standard.

mod parser;

use std::collections::HashMap;

use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub, unit};
use weakform_geometry::{Body, Curve, Edge, EdgeUse, Face, Frame, Solid, Surface};

#[derive(Clone, Debug, PartialEq)]
pub enum StlError {
    /// The file does not follow the format.
    Syntax(String),
    /// The triangles do not enclose a volume.
    Invalid(String),
}

impl std::fmt::Display for StlError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            StlError::Syntax(message) => write!(f, "Invalid STL file: {message}"),
            StlError::Invalid(message) => write!(f, "invalid geometry: {message}"),
        }
    }
}

impl std::error::Error for StlError {}

/// Points closer than this are the same, relative to the size of the solid. Files
/// have about seven digits.
const SAME_POINT: f64 = 1e-6;
/// Largest distance of points from the plane or line of a face or edge, relative to
/// the size of the solid.
const FLATNESS: f64 = 1e-5;
/// Triangles with a larger angle between them never belong to one plane.
const PLANE_COSINE: f64 = 0.996;
/// Faces with a smaller angle between them have the same name: 30 degrees.
const SMOOTH_COSINE: f64 = 0.866;

/// Reads the solids in an STL file with text or binary data.
///
/// The files do not contain a unit; `unit` is the length of theirs in meters.
pub fn read_stl(data: &[u8], unit: f64) -> Result<Solid, StlError> {
    let mut surface = weld(&parser::parse(data)?, unit)?;
    surface.connect()?;
    let planes = surface.find_planes();
    surface.build(&planes)
}

/// Reads the triangles alone, which need not enclose a volume.
pub fn read_stl_triangles(data: &[u8], unit: f64) -> Result<Vec<[Point; 3]>, StlError> {
    let triangles = parser::parse(data)?;
    if triangles.is_empty() {
        return Err(StlError::Invalid("No triangles".to_owned()));
    }
    let scaled = |corners: &[Point; 3]| corners.map(|point| scale(point, unit));
    Ok(triangles.iter().map(scaled).collect())
}

/// A surface of triangles that share their corners.
struct Triangulation {
    points: Vec<Point>,
    triangles: Vec<[usize; 3]>,
    /// The triangle beyond each edge, which starts at the corner with the same index.
    neighbors: Vec<[usize; 3]>,
    /// Size of the solid.
    size: f64,
}

/// A plane part of the surface.
struct Plane {
    frame: Frame,
    loops: Vec<Vec<usize>>,
    /// Number of the closed surface it belongs to.
    shell: usize,
    /// Planes with the same number have the same name.
    group: usize,
}

fn root(parents: &mut [usize], mut index: usize) -> usize {
    while parents[index] != index {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    index
}

/// Unites the corners of triangles that are at the same position.
fn weld(triangles: &[[Point; 3]], unit: f64) -> Result<Triangulation, StlError> {
    if triangles.is_empty() {
        return Err(StlError::Invalid("No triangles".to_owned()));
    }
    let corners = || triangles.iter().flatten().map(|&point| scale(point, unit));
    let extent: Point = std::array::from_fn(|axis| {
        let low = corners().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
        let high = corners().map(|p| p[axis]).fold(f64::NEG_INFINITY, f64::max);
        high - low
    });
    let size = norm(extent);
    if !(size > 0.0 && size.is_finite()) {
        return Err(StlError::Invalid("Triangles with zero size".to_owned()));
    }
    let tolerance = SAME_POINT * size;
    // Each point is found in the grid cell around it or one of those next to it.
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut points: Vec<Point> = Vec::new();
    let mut find = |point: Point| -> usize {
        let place = point.map(|x| (x / (4.0 * tolerance)).floor() as i64);
        for i in 0..27 {
            let near = [
                place[0] + i % 3 - 1,
                place[1] + i / 3 % 3 - 1,
                place[2] + i / 9 - 1,
            ];
            let known = grid.get(&near).into_iter().flatten();
            for &index in known {
                if distance(points[index], point) <= tolerance {
                    return index;
                }
            }
        }
        grid.entry(place).or_default().push(points.len());
        points.push(point);
        points.len() - 1
    };
    let triangles: Vec<[usize; 3]> = triangles
        .iter()
        .map(|corners| corners.map(|point| find(scale(point, unit))))
        .filter(|[a, b, c]| a != b && b != c && c != a)
        .collect();
    Ok(Triangulation {
        points,
        triangles,
        neighbors: Vec::new(),
        size,
    })
}

impl Triangulation {
    fn corners(&self, triangle: usize) -> [Point; 3] {
        self.triangles[triangle].map(|index| self.points[index])
    }

    /// The normal of a triangle with twice its area as its length.
    fn normal(&self, triangle: usize) -> Point {
        let [a, b, c] = self.corners(triangle);
        cross(sub(b, a), sub(c, a))
    }

    /// Finds the neighbors of all triangles.
    fn connect(&mut self) -> Result<(), StlError> {
        let mut owners: HashMap<[usize; 2], (usize, usize)> = HashMap::new();
        for (index, corners) in self.triangles.iter().enumerate() {
            for side in 0..3 {
                let edge = [corners[side], corners[(side + 1) % 3]];
                if owners.insert(edge, (index, side)).is_some() {
                    let place = self.points[edge[0]];
                    let message = format!(
                        "Edge with more than two triangles or inconsistent orientation near {place:.4?} m"
                    );
                    return Err(StlError::Invalid(message));
                }
            }
        }
        self.neighbors = vec![[0; 3]; self.triangles.len()];
        for (&[start, end], &(index, side)) in &owners {
            let Some(&(neighbor, _)) = owners.get(&[end, start]) else {
                let place = self.points[start];
                let message = format!("Surface not closed: hole near {place:.4?} m");
                return Err(StlError::Invalid(message));
            };
            self.neighbors[index][side] = neighbor;
        }
        Ok(())
    }

    /// Joins triangles that lie in one plane, starting with the largest ones.
    fn find_planes(&self) -> Vec<usize> {
        const NONE: usize = usize::MAX;
        let tolerance = FLATNESS * self.size;
        let count = self.triangles.len();
        let normals: Vec<Point> = (0..count).map(|index| self.normal(index)).collect();
        // Thin triangles have no reliable normal.
        let is_thin: Vec<bool> = (0..count)
            .map(|index| {
                let [a, b, c] = self.corners(index);
                let longest = distance(a, b).max(distance(b, c)).max(distance(c, a));
                norm(normals[index]) <= tolerance * longest
            })
            .collect();
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by(|&a, &b| {
            norm(normals[b])
                .total_cmp(&norm(normals[a]))
                .then(a.cmp(&b))
        });
        let mut planes = vec![NONE; count];
        for seed in order {
            if planes[seed] != NONE {
                continue;
            }
            planes[seed] = seed;
            let Some(normal) = unit(normals[seed]) else {
                continue;
            };
            let origin = self.corners(seed)[0];
            let mut left = vec![seed];
            while let Some(current) = left.pop() {
                for &next in &self.neighbors[current] {
                    let is_flat = |point: &Point| dot(sub(*point, origin), normal).abs();
                    let belongs = planes[next] == NONE
                        && (is_thin[next]
                            || dot(normals[next], normal) > PLANE_COSINE * norm(normals[next]))
                        && self
                            .corners(next)
                            .iter()
                            .map(is_flat)
                            .all(|d| d <= tolerance);
                    if belongs {
                        planes[next] = seed;
                        left.push(next);
                    }
                }
            }
        }
        planes
    }

    /// The outlines of a plane part, given by the corners along them.
    fn outlines(&self, members: &[usize], planes: &[usize]) -> Vec<Vec<usize>> {
        let is_border = |triangle: usize, side: usize| {
            planes[self.neighbors[triangle][side]] != planes[triangle]
        };
        let mut starts: Vec<(usize, usize)> = members
            .iter()
            .flat_map(|&index| (0..3).map(move |side| (index, side)))
            .filter(|&(index, side)| is_border(index, side))
            .collect();
        let mut is_done: HashMap<(usize, usize), bool> = HashMap::new();
        starts.sort_unstable();
        let mut loops = Vec::new();
        for start in starts {
            if is_done.contains_key(&start) {
                continue;
            }
            let mut outline = Vec::new();
            let mut current = start;
            loop {
                is_done.insert(current, true);
                let (mut triangle, mut side) = current;
                outline.push(self.triangles[triangle][side]);
                // Turns around the end of the edge to the next one of the outline.
                let pivot = self.triangles[triangle][(side + 1) % 3];
                side = (side + 1) % 3;
                while !is_border(triangle, side) {
                    triangle = self.neighbors[triangle][side];
                    let corners = self.triangles[triangle];
                    side = corners
                        .iter()
                        .position(|&corner| corner == pivot)
                        .expect("neighbors share the corner");
                }
                current = (triangle, side);
                if current == start {
                    break;
                }
            }
            loops.push(outline);
        }
        loops
    }

    fn build(&self, planes: &[usize]) -> Result<Solid, StlError> {
        let count = self.triangles.len();
        let mut shells: Vec<usize> = (0..count).collect();
        let mut groups: Vec<usize> = (0..count).collect();
        let mut members: HashMap<usize, Vec<usize>> = HashMap::new();
        for triangle in 0..count {
            members.entry(planes[triangle]).or_default().push(triangle);
            for &next in &self.neighbors[triangle] {
                let (a, b) = (root(&mut shells, triangle), root(&mut shells, next));
                shells[a.max(b)] = a.min(b);
            }
        }
        let mut seeds: Vec<usize> = members.keys().copied().collect();
        // Names follow the order in the file.
        seeds.sort_unstable_by_key(|seed| members[seed][0]);
        let normals: HashMap<usize, Point> = seeds
            .iter()
            .filter_map(|&seed| Some((seed, unit(self.normal(seed))?)))
            .collect();
        for triangle in 0..count {
            for &next in &self.neighbors[triangle] {
                let (a, b) = (planes[triangle], planes[next]);
                let (Some(&first), Some(&second)) = (normals.get(&a), normals.get(&b)) else {
                    continue;
                };
                if a != b && dot(first, second) > SMOOTH_COSINE {
                    let (a, b) = (root(&mut groups, a), root(&mut groups, b));
                    groups[a.max(b)] = a.min(b);
                }
            }
        }
        let mut faces = Vec::new();
        for &seed in &seeds {
            let frame = normals
                .get(&seed)
                .and_then(|&normal| Frame::new(self.corners(seed)[0], normal, None));
            let Some(frame) = frame else {
                let place = self.corners(seed)[0];
                let message = format!("Triangle with zero area near {place:.4?} m");
                return Err(StlError::Invalid(message));
            };
            faces.push(Plane {
                frame,
                loops: self.outlines(&members[&seed], planes),
                shell: root(&mut shells, seed),
                group: root(&mut groups, seed),
            });
        }
        self.assemble(faces)
    }

    /// Creates the solid from its plane parts.
    fn assemble(&self, faces: Vec<Plane>) -> Result<Solid, StlError> {
        // Points in the middle of straight edges are left out.
        let mut around: HashMap<usize, Vec<usize>> = HashMap::new();
        for outline in faces.iter().flat_map(|face| &face.loops) {
            for (index, &corner) in outline.iter().enumerate() {
                let next = outline[(index + 1) % outline.len()];
                for (from, to) in [(corner, next), (next, corner)] {
                    let others = around.entry(from).or_default();
                    if !others.contains(&to) {
                        others.push(to);
                    }
                }
            }
        }
        let is_corner = |index: usize| -> bool {
            let [a, b] = around[&index][..] else {
                return true;
            };
            let [a, b, middle] = [a, b, index].map(|i| self.points[i]);
            let Some(direction) = unit(sub(b, a)) else {
                return true;
            };
            let offset = sub(middle, a);
            let foot = add(a, scale(direction, dot(offset, direction)));
            // Not at a sharp point either, where the edge turns back.
            distance(foot, middle) > FLATNESS * self.size
                || dot(sub(middle, a), sub(b, middle)) <= 0.0
        };
        let mut solid = Solid::default();
        let mut vertices: HashMap<usize, usize> = HashMap::new();
        let mut edges: HashMap<[usize; 2], usize> = HashMap::new();
        let mut names: Vec<usize> = Vec::new();
        for face in &faces {
            let mut loops = Vec::new();
            for outline in &face.loops {
                let corners: Vec<usize> = outline
                    .iter()
                    .copied()
                    .filter(|&index| is_corner(index))
                    .collect();
                if corners.len() < 3 {
                    let place = self.points[outline[0]];
                    let message = format!("Face with zero area near {place:.4?} m");
                    return Err(StlError::Invalid(message));
                }
                let ends = corners.iter().zip(corners.iter().cycle().skip(1));
                let uses = ends.map(|(&start, &end)| {
                    let [first, second] = [start, end].map(|index| {
                        *vertices.entry(index).or_insert_with(|| {
                            solid.vertices.push(self.points[index]);
                            solid.vertices.len() - 1
                        })
                    });
                    let key = [first.min(second), first.max(second)];
                    let edge = *edges.entry(key).or_insert_with(|| {
                        solid.edges.push(Edge {
                            curve: Curve::Line {
                                start: solid.vertices[key[0]],
                                end: solid.vertices[key[1]],
                            },
                            vertices: key,
                            mesh_size: None,
                        });
                        solid.edges.len() - 1
                    });
                    EdgeUse {
                        edge,
                        reversed: first > second,
                    }
                });
                loops.push(uses.collect());
            }
            let number = names.iter().position(|&group| group == face.group);
            let number = number.unwrap_or_else(|| {
                names.push(face.group);
                names.len() - 1
            });
            solid.faces.push(Face {
                name: format!("face_{}", number + 1),
                surface: Surface::Plane(face.frame),
                loops,
                mesh_size: None,
            });
        }
        solid.bodies = self.find_bodies(&faces)?;
        solid.validate().map_err(StlError::Invalid)?;
        Ok(solid)
    }

    /// Sorts closed surfaces into bodies and cavities within them.
    fn find_bodies(&self, faces: &[Plane]) -> Result<Vec<Body>, StlError> {
        let mut shells: Vec<usize> = faces.iter().map(|face| face.shell).collect();
        shells.sort_unstable();
        shells.dedup();
        let volume = |shell: usize| self.solid_angle_or_volume(faces, shell, None);
        let (outer, inner): (Vec<usize>, Vec<usize>) =
            shells.iter().partition(|&&shell| volume(shell) > 0.0);
        if outer.is_empty() {
            let message = "Inverted triangle orientation";
            return Err(StlError::Invalid(message.to_owned()));
        }
        if shells.len() == 1 {
            return Ok(Vec::new());
        }
        let mut owners: HashMap<usize, usize> = HashMap::new();
        for (index, &shell) in outer.iter().enumerate() {
            owners.insert(shell, index);
        }
        for &cavity in &inner {
            let face = faces.iter().find(|face| face.shell == cavity);
            let point = face.expect("every shell has faces").frame.origin;
            // The smallest body around the cavity.
            let around = outer.iter().filter(|&&shell| {
                self.solid_angle_or_volume(faces, shell, Some(point)).abs() > 1.0
            });
            let Some(owner) = around.min_by(|&&a, &&b| volume(a).total_cmp(&volume(b))) else {
                let message = "Cavity outside of all bodies";
                return Err(StlError::Invalid(message.to_owned()));
            };
            owners.insert(cavity, owners[owner]);
        }
        let is_single = outer.len() == 1;
        let bodies = (0..outer.len()).map(|index| Body {
            name: format!("body_{}", index + 1),
            faces: (0..faces.len())
                .filter(|&face| owners[&faces[face].shell] == index)
                .collect(),
        });
        Ok(if is_single {
            Vec::new()
        } else {
            bodies.collect()
        })
    }

    /// The volume in a closed surface, or how much of the view from a point it fills:
    /// 4π from inside and 0 from outside.
    ///
    /// The sum of the solid angles of triangles.
    fn solid_angle_or_volume(&self, faces: &[Plane], shell: usize, view: Option<Point>) -> f64 {
        let mut total = 0.0;
        for face in faces.iter().filter(|face| face.shell == shell) {
            // Triangles between the first corner and each edge add up to the face,
            // with a sign for those outside of it.
            let first = self.points[face.loops[0][0]];
            for outline in &face.loops {
                for (index, &corner) in outline.iter().enumerate() {
                    let next = self.points[outline[(index + 1) % outline.len()]];
                    let corners = [first, self.points[corner], next];
                    let origin = view.unwrap_or([0.0; 3]);
                    let [a, b, c] = corners.map(|point| sub(point, origin));
                    let product = dot(a, cross(b, c));
                    if view.is_none() {
                        total += product / 6.0;
                        continue;
                    }
                    let [la, lb, lc] = [a, b, c].map(norm);
                    let below = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
                    total += 2.0 * product.atan2(below);
                }
            }
        }
        total
    }
}
