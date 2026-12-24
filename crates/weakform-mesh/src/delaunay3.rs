//! Incremental Delaunay tetrahedralization.

use std::collections::{HashMap, HashSet};

use weakform_geometry::vector::{Point, cross, dot, norm, sub};

use crate::FACE_VERTICES;
use crate::predicates::{in_sphere, orient3};
use crate::recover::recover;

const NONE: usize = usize::MAX;

/// The region of cells that belong to no body.
const OUTSIDE: usize = usize::MAX;

/// Number of auxiliary vertices that enclose all others and come before them.
pub(crate) const ENCLOSING: usize = 4;

#[derive(Clone, Copy)]
struct Cell {
    vertices: [usize; 4],
    /// Neighbor `i` is opposite vertex `i`.
    neighbors: [usize; 4],
    region: usize,
    alive: bool,
}

#[derive(Clone, Copy, PartialEq, PartialOrd, Eq, Ord)]
enum Change {
    Nothing,
    /// There are other cells at the vertex.
    Cells,
    /// The vertex is new.
    New,
}

pub(crate) struct Delaunay3 {
    points: Vec<Point>,
    cells: Vec<Cell>,
    free: Vec<usize>,
    recent: usize,
    /// Faces that insertions must not remove, with sorted vertices.
    /// Each comes with the bodies that it bounds, which are one or two.
    pub walls: HashMap<[usize; 3], Vec<usize>>,
    /// What happened at each vertex since `missing_edges` and `missing_faces` were called.
    changes: Vec<[Change; 2]>,
}

/// The space that a new point would be connected to.
pub(crate) struct Cavity {
    point: Point,
    region: usize,
    cells: Vec<usize>,
    /// Outward facing faces and the cells beyond them.
    faces: Vec<([usize; 3], usize)>,
}

impl Cavity {
    /// Whether a cell disappears when the point is connected.
    pub fn replaces(&self, cell: usize) -> bool {
        self.cells.contains(&cell)
    }
}

pub(crate) fn sorted3(mut face: [usize; 3]) -> [usize; 3] {
    face.sort_unstable();
    face
}

impl Delaunay3 {
    /// Creates a tetrahedralization for points within the given bounds.
    pub fn new(low: Point, high: Point) -> Self {
        let size = 50.0 * (0..3).map(|i| high[i] - low[i]).fold(0.0, f64::max);
        let corners = [
            [-1.0, -1.0, -1.0],
            [1.0, 1.0, -1.0],
            [-1.0, 1.0, 1.0],
            [1.0, -1.0, 1.0],
        ];
        let points: Vec<Point> = corners
            .map(|c| std::array::from_fn(|i| (low[i] + high[i]) / 2.0 + size * c[i]))
            .to_vec();
        let positive = orient3(points[0], points[1], points[2], points[3]) > 0.0;
        Delaunay3 {
            points,
            cells: vec![Cell {
                vertices: if positive { [0, 1, 2, 3] } else { [0, 2, 1, 3] },
                neighbors: [NONE; 4],
                region: OUTSIDE,
                alive: true,
            }],
            free: Vec::new(),
            recent: 0,
            walls: HashMap::new(),
            changes: vec![[Change::New; 2]; ENCLOSING],
        }
    }

    pub fn points(&self) -> &[Point] {
        &self.points
    }

    /// Indices of all current cells.
    pub fn cells(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.cells.len()).filter(|&c| self.cells[c].alive)
    }

    pub fn vertices(&self, cell: usize) -> [usize; 4] {
        self.cells[cell].vertices
    }

    pub fn corners(&self, cell: usize) -> [Point; 4] {
        self.cells[cell].vertices.map(|v| self.points[v])
    }

    /// Whether the cell still exists with these vertices.
    pub fn exists(&self, cell: usize, vertices: [usize; 4]) -> bool {
        self.cells[cell].alive && self.cells[cell].vertices == vertices
    }

    pub fn is_inside(&self, cell: usize) -> bool {
        self.cells[cell].region != OUTSIDE
    }

    /// The body around a cell, which must be inside of one.
    pub fn body(&self, cell: usize) -> usize {
        self.cells[cell].region
    }

    fn locate(&self, point: Point) -> Option<usize> {
        let mut current = self.recent;
        'walk: for step in 0..self.cells.len() + 10 {
            let cell = &self.cells[current];
            for turn in 0..4 {
                // Varying the first face prevents endless cycles.
                let i = (turn + step) % 4;
                let [a, b, c] = FACE_VERTICES[i].map(|v| self.points[cell.vertices[v]]);
                if orient3(a, b, c, point) > 0.0 {
                    current = cell.neighbors[i];
                    if current == NONE {
                        return None;
                    }
                    continue 'walk;
                }
            }
            return Some(current);
        }
        None
    }

    /// Finds the cells to replace when inserting a point.
    ///
    /// Returns `None` if the point exists already, is outside, or cannot be
    /// connected without removing a wall.
    pub fn cavity(&self, point: Point) -> Option<Cavity> {
        let start = self.locate(point)?;
        let mut members = HashSet::from([start]);
        let mut cells = vec![start];
        let mut faces = Vec::new();
        let mut next = 0;
        while next < cells.len() {
            let cell = &self.cells[cells[next]];
            next += 1;
            for i in 0..4 {
                let neighbor = cell.neighbors[i];
                if members.contains(&neighbor) {
                    continue;
                }
                let face = FACE_VERTICES[i].map(|v| cell.vertices[v]);
                let conflict = neighbor != NONE
                    && !self.is_wall(face)
                    && in_sphere(self.corners(neighbor), point) > 0.0;
                if conflict {
                    members.insert(neighbor);
                    cells.push(neighbor);
                } else {
                    faces.push((face, neighbor));
                }
            }
        }
        faces.retain(|(face, neighbor)| {
            // A neighbor that joined later makes this an inner face, not a wall.
            !members.contains(neighbor) || self.is_wall(*face)
        });
        let valid = faces.iter().all(|&(face, neighbor)| {
            let [a, b, c] = face.map(|v| self.points[v]);
            !members.contains(&neighbor) && orient3(a, b, c, point) < 0.0
        });
        valid.then(|| Cavity {
            point,
            region: self.cells[start].region,
            cells,
            faces,
        })
    }

    pub fn is_wall(&self, face: [usize; 3]) -> bool {
        !self.walls.is_empty() && self.walls.contains_key(&sorted3(face))
    }

    /// Smallest distance between the point of a cavity and the planes of its walls.
    pub fn wall_distance(&self, cavity: &Cavity) -> f64 {
        cavity
            .faces
            .iter()
            .filter(|(face, _)| self.is_wall(*face))
            .map(|(face, _)| {
                let [a, b, c] = face.map(|v| self.points[v]);
                let normal = cross(sub(b, a), sub(c, a));
                dot(normal, sub(a, cavity.point)) / norm(normal)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// Connects the point of a cavity and returns the new cells.
    ///
    /// The cavity must have been computed since the last change.
    pub fn fill(&mut self, cavity: Cavity) -> Vec<usize> {
        self.points.push(cavity.point);
        let vertex = self.points.len() - 1;
        self.changes.push([Change::New; 2]);
        for &cell in &cavity.cells {
            for v in self.cells[cell].vertices {
                for change in &mut self.changes[v] {
                    *change = (*change).max(Change::Cells);
                }
            }
            self.cells[cell].alive = false;
            self.free.push(cell);
        }
        let mut created = Vec::with_capacity(cavity.faces.len());
        let mut open_faces: HashMap<[usize; 2], (usize, usize)> = HashMap::new();
        for ([a, b, c], neighbor) in cavity.faces {
            let cell = Cell {
                vertices: [a, c, b, vertex],
                neighbors: [NONE, NONE, NONE, neighbor],
                region: cavity.region,
                alive: true,
            };
            let index = match self.free.pop() {
                Some(index) => {
                    self.cells[index] = cell;
                    index
                }
                None => {
                    self.cells.push(cell);
                    self.cells.len() - 1
                }
            };
            if neighbor != NONE {
                let other = &mut self.cells[neighbor];
                let side = (0..4)
                    .find(|&i| ![a, b, c].contains(&other.vertices[i]))
                    .expect("neighbors share only one face");
                other.neighbors[side] = index;
            }
            for (side, edge) in [(0, [c, b]), (1, [a, b]), (2, [a, c])] {
                let edge = [edge[0].min(edge[1]), edge[0].max(edge[1])];
                match open_faces.remove(&edge) {
                    Some((other, other_side)) => {
                        self.cells[index].neighbors[side] = other;
                        self.cells[other].neighbors[other_side] = index;
                    }
                    None => {
                        open_faces.insert(edge, (index, side));
                    }
                }
            }
            created.push(index);
        }
        debug_assert!(open_faces.is_empty());
        self.recent = created[0];
        created
    }

    /// Finds the `wanted` edges that are missing.
    ///
    /// Those between old vertices whose cells have not changed since the last call must have
    /// been there.
    pub fn missing_edges<K>(&mut self, wanted: impl Iterator<Item = (K, [usize; 2])>) -> Vec<K> {
        self.missing(0, wanted, |v| {
            crate::EDGE_VERTICES.map(|edge| edge.map(|i| v[i]))
        })
    }

    /// Like [`Self::missing_edges`] for faces.
    pub fn missing_faces<K>(&mut self, wanted: impl Iterator<Item = (K, [usize; 3])>) -> Vec<K> {
        self.missing(1, wanted, |v| FACE_VERTICES.map(|face| face.map(|i| v[i])))
    }

    fn missing<K, const N: usize, const M: usize>(
        &mut self,
        kind: usize,
        wanted: impl Iterator<Item = (K, [usize; N])>,
        parts: impl Fn([usize; 4]) -> [[usize; N]; M],
    ) -> Vec<K> {
        let sorted = |mut part: [usize; N]| {
            part.sort_unstable();
            part
        };
        let has_changed = |part: &[usize; N]| {
            let mut changes = part.iter().map(|&v| self.changes[v][kind]);
            changes.clone().any(|change| change == Change::New)
                || changes.all(|change| change == Change::Cells)
        };
        let mut candidates: HashMap<[usize; N], Vec<K>> = HashMap::new();
        for (key, part) in wanted.filter(|(_, part)| has_changed(part)) {
            candidates.entry(sorted(part)).or_default().push(key);
        }
        for cell in self.cells() {
            for part in parts(self.vertices(cell)) {
                if !candidates.is_empty() && has_changed(&part) {
                    candidates.remove(&sorted(part));
                }
            }
        }
        for changes in &mut self.changes {
            changes[kind] = Change::Nothing;
        }
        // These have to be looked at again.
        for part in candidates.keys() {
            for &v in part {
                self.changes[v][kind] = Change::Cells;
            }
        }
        candidates.into_values().flatten().collect()
    }

    /// Changes the connections until the cells contain all `wanted` triangles, of which those
    /// with the indices in `missing` are not there yet.
    ///
    /// Returns the indices of triangles for which this fails. Then nothing is changed.
    pub fn recover(&mut self, wanted: &[[usize; 3]], missing: &[usize]) -> Vec<usize> {
        let mut cells: Vec<_> = self.cells().map(|cell| self.vertices(cell)).collect();
        let open = recover(&self.points, &mut cells, wanted, missing);
        if !open.is_empty() {
            return open;
        }
        self.cells = cells
            .into_iter()
            .map(|vertices| Cell {
                vertices,
                neighbors: [NONE; 4],
                region: OUTSIDE,
                alive: true,
            })
            .collect();
        self.free.clear();
        self.recent = 0;
        let mut sides: HashMap<[usize; 3], (usize, usize)> = HashMap::new();
        for index in 0..self.cells.len() {
            for (side, face) in FACE_VERTICES.iter().enumerate() {
                let key = sorted3(face.map(|i| self.cells[index].vertices[i]));
                match sides.remove(&key) {
                    Some((other, other_side)) => {
                        self.cells[index].neighbors[side] = other;
                        self.cells[other].neighbors[other_side] = index;
                    }
                    None => {
                        sides.insert(key, (index, side));
                    }
                }
            }
        }
        open
    }

    /// Finds the body around each cell from the walls that separate them.
    ///
    /// Returns whether the walls form closed surfaces that do not overlap.
    pub fn classify(&mut self) -> bool {
        let start = self
            .cells()
            .find(|&c| self.vertices(c).contains(&0))
            .expect("the enclosing corners are always connected");
        let mut visited = vec![false; self.cells.len()];
        visited[start] = true;
        self.cells[start].region = OUTSIDE;
        let mut stack = vec![start];
        let mut closed = true;
        while let Some(current) = stack.pop() {
            let cell = self.cells[current];
            for i in 0..4 {
                let neighbor = cell.neighbors[i];
                if neighbor == NONE {
                    continue;
                }
                let face = sorted3(FACE_VERTICES[i].map(|v| cell.vertices[v]));
                let region = match self.walls.get(&face).map(Vec::as_slice) {
                    None => cell.region,
                    Some(&[body]) if cell.region == OUTSIDE => body,
                    Some(&[body]) if cell.region == body => OUTSIDE,
                    Some(&[a, b]) if cell.region == a => b,
                    Some(&[a, b]) if cell.region == b => a,
                    Some(_) => return false,
                };
                if std::mem::replace(&mut visited[neighbor], true) {
                    closed &= self.cells[neighbor].region == region;
                } else {
                    self.cells[neighbor].region = region;
                    stack.push(neighbor);
                }
            }
        }
        closed
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn degenerate_grid_is_tetrahedralized() {
        // All points of a regular grid lie on common spheres and planes.
        let n = 5;
        let mut mesh = Delaunay3::new([0.0; 3], [1.0; 3]);
        for i in 0..n * n * n {
            let point = [i % n, i / n % n, i / (n * n)].map(|x| x as f64 / (n - 1) as f64);
            let cavity = mesh.cavity(point).unwrap();
            mesh.fill(cavity);
        }
        assert!(mesh.cavity([0.25, 0.5, 0.75]).is_none(), "duplicate point");
        let mut volume = 0.0;
        for cell in mesh.cells() {
            let [a, b, c, d] = mesh.corners(cell);
            assert!(orient3(a, b, c, d) > 0.0);
            if mesh.vertices(cell).iter().all(|&v| v >= ENCLOSING) {
                volume += crate::signed_volume([a, b, c, d]);
            }
            for &point in mesh.points() {
                assert!(in_sphere([a, b, c, d], point) <= 0.0);
            }
        }
        assert!((volume - 1.0).abs() < 1e-12);
    }
}
