//! Reconnects tetrahedra so that they contain given triangles.
//!
//! Where surfaces almost touch, for instance next to a tangential contact, new points would
//! only lead to ever smaller elements until all triangles are part of a Delaunay mesh.
//! There, local changes of the connections find a mesh without further points.
//!
//! Edges and faces are recovered by flips. Removing an edge triangulates the ring around it by
//! dynamic programming, here with the fewest crossings.

use weakform_geometry::hash::HashSet;
use weakform_geometry::vector::Point;

use crate::predicates::orient3;
use crate::{EDGE_VERTICES, FACE_VERTICES};

/// Most cells around an edge that is removed.
const MAX_RING: usize = 16;
/// Most changes for one edge or triangle.
const MAX_STEPS: usize = 60;

/// What the cells should contain, and what they must not cross.
#[derive(Clone, Copy)]
enum Goal {
    Edge([usize; 2]),
    Face([usize; 3]),
}

struct Recovery<'a> {
    points: &'a [Point],
    cells: Vec<Option<[usize; 4]>>,
    free: Vec<usize>,
    /// Cells at each vertex.
    incident: Vec<Vec<usize>>,
    /// Edges and faces that have to remain, sorted.
    edges: HashSet<[usize; 2]>,
    faces: HashSet<[usize; 3]>,
}

fn sorted<const N: usize>(mut part: [usize; N]) -> [usize; N] {
    part.sort_unstable();
    part
}

/// Changes cells until they contain the `wanted` triangles, of which those with the indices
/// in `missing` are not there yet.
///
/// Returns the indices of triangles that could not be recovered.
pub(crate) fn recover(
    points: &[Point],
    cells: &mut Vec<[usize; 4]>,
    wanted: &[[usize; 3]],
    missing: &[usize],
) -> Vec<usize> {
    let mut incident = vec![Vec::new(); points.len()];
    for (index, cell) in cells.iter().enumerate() {
        cell.iter().for_each(|&v| incident[v].push(index));
    }
    let edges_of = |&[a, b, c]: &[usize; 3]| [[a, b], [b, c], [c, a]].map(sorted);
    let mut recovery = Recovery {
        points,
        cells: cells.iter().copied().map(Some).collect(),
        free: Vec::new(),
        incident,
        edges: wanted.iter().flat_map(edges_of).collect(),
        faces: wanted.iter().copied().map(sorted).collect(),
    };
    let mut open = missing.to_vec();
    // One change may only be possible after another one.
    for _ in 0..3 {
        let count = open.len();
        open.retain(|&index| {
            let triangle = wanted[index];
            let mut has_edges = true;
            for edge in edges_of(&triangle) {
                has_edges &= recovery.recover(Goal::Edge(edge));
            }
            !(has_edges && recovery.recover(Goal::Face(triangle)))
        });
        if open.is_empty() || open.len() == count {
            break;
        }
    }
    *cells = recovery.cells.into_iter().flatten().collect();
    open
}

impl Recovery<'_> {
    fn orient(&self, [a, b, c, d]: [usize; 4]) -> f64 {
        let [a, b, c, d] = [a, b, c, d].map(|v| self.points[v]);
        orient3(a, b, c, d)
    }

    fn cells_with<const N: usize>(&self, part: [usize; N]) -> impl Iterator<Item = usize> {
        let near = part.iter().map(|&v| &self.incident[v]);
        let fewest = near.min_by_key(|cells| cells.len()).into_iter().flatten();
        fewest.copied().filter(move |&c| {
            let has_all = |cell: &[usize; 4]| part.iter().all(|v| cell.contains(v));
            self.cells[c].as_ref().is_some_and(has_all)
        })
    }

    fn replace(&mut self, old: &[usize], new: &[[usize; 4]]) {
        for &index in old {
            for v in self.cells[index].take().into_iter().flatten() {
                self.incident[v].retain(|&c| c != index);
            }
            self.free.push(index);
        }
        for &cell in new {
            let index = self.free.pop().unwrap_or_else(|| {
                self.cells.push(None);
                self.cells.len() - 1
            });
            self.cells[index] = Some(cell);
            cell.iter().for_each(|&v| self.incident[v].push(index));
        }
    }

    fn recover(&mut self, goal: Goal) -> bool {
        for step in 0..MAX_STEPS {
            let is_there = match goal {
                Goal::Edge(edge) => self.cells_with(edge).next().is_some(),
                Goal::Face(face) => self.cells_with(face).next().is_some(),
            };
            if is_there {
                return true;
            }
            let (faces, edges) = self.obstacles(goal);
            // Another order in each step prevents cycles.
            let start = |count: usize| if count == 0 { 0 } else { step % count };
            let removed = (0..faces.len())
                .map(|i| faces[(i + start(faces.len())) % faces.len()])
                .any(|face| self.remove_face(face))
                || [0, 1].into_iter().any(|limit| {
                    (0..edges.len())
                        .map(|i| edges[(i + start(edges.len())) % edges.len()])
                        .any(|edge| self.remove_edge(edge, goal, limit))
                });
            if !removed {
                return false;
            }
        }
        false
    }

    /// Faces and edges close to the corners of a goal whose removal could make room for it.
    fn obstacles(&self, goal: Goal) -> (Vec<[usize; 3]>, Vec<[usize; 2]>) {
        let mut faces = Vec::new();
        let mut edges = Vec::new();
        match goal {
            Goal::Edge([a, b]) => {
                for (from, to) in [(a, b), (b, a)] {
                    for &index in &self.incident[from] {
                        let Some(cell) = self.cells[index] else {
                            continue;
                        };
                        let side = cell.iter().position(|&v| v == from).unwrap_or(0);
                        let face = FACE_VERTICES[side].map(|i| cell[i]);
                        if face.contains(&to) || !self.crosses(face, [from, to]) {
                            continue;
                        }
                        faces.push(face);
                        edges.extend((0..3).map(|i| [face[i], face[(i + 1) % 3]]));
                    }
                }
            }
            Goal::Face(face) => {
                for v in face {
                    for cell in self.incident[v].iter().filter_map(|&c| self.cells[c]) {
                        let pairs = EDGE_VERTICES.map(|pair| pair.map(|i| cell[i]));
                        let may_cross = |&edge: &[usize; 2]| {
                            !edge.iter().any(|v| face.contains(v)) && !self.are_apart(face, edge)
                        };
                        edges.extend(pairs.into_iter().filter(may_cross));
                    }
                }
            }
        }
        edges.iter_mut().for_each(|edge| edge.sort_unstable());
        edges.sort_unstable();
        edges.dedup();
        edges.retain(|edge| {
            let blocks = match goal {
                Goal::Edge(_) => true,
                Goal::Face(face) => self.crosses(face, *edge),
            };
            blocks && !self.edges.contains(edge)
        });
        faces.retain(|&face| !self.faces.contains(&sorted(face)));
        (faces, edges)
    }

    /// Whether the boxes around a triangle and an edge do not touch.
    fn are_apart(&self, face: [usize; 3], edge: [usize; 2]) -> bool {
        (0..3).any(|axis| {
            let [a, b, c] = face.map(|v| self.points[v][axis]);
            let [p, q] = edge.map(|v| self.points[v][axis]);
            p.max(q) < a.min(b).min(c) || p.min(q) > a.max(b).max(c)
        })
    }

    /// Whether a triangle and an edge without common corners meet.
    fn crosses(&self, [a, b, c]: [usize; 3], [p, q]: [usize; 2]) -> bool {
        if [a, b, c].iter().any(|&v| v == p || v == q) {
            return false;
        }
        // Most are apart along an axis, which takes far less time to find out.
        if self.are_apart([a, b, c], [p, q]) {
            return false;
        }
        let ends = [p, q].map(|end| self.orient([a, b, c, end]));
        if ends[0] * ends[1] > 0.0 || ends == [0.0; 2] {
            return false;
        }
        let sides = [[a, b], [b, c], [c, a]].map(|[s, t]| self.orient([p, q, s, t]));
        sides.iter().all(|&s| s >= 0.0) || sides.iter().all(|&s| s <= 0.0)
    }

    /// Replaces two cells with a common face by three around a new edge.
    fn remove_face(&mut self, face: [usize; 3]) -> bool {
        let cells: Vec<_> = self.cells_with(face).collect();
        let &[first, second] = &cells[..] else {
            return false;
        };
        let apex = |index: usize| {
            let cell = self.cells[index].unwrap_or_default();
            cell.into_iter().find(|v| !face.contains(v))
        };
        let (Some(mut p), Some(mut q)) = (apex(first), apex(second)) else {
            return false;
        };
        let [a, b, c] = face;
        if self.orient([a, b, c, p]) < 0.0 {
            std::mem::swap(&mut p, &mut q);
        }
        let new = [[a, b], [b, c], [c, a]].map(|[s, t]| [s, t, q, p]);
        if !new.iter().all(|&cell| self.orient(cell) > 0.0) {
            return false;
        }
        self.replace(&cells, &new);
        true
    }

    /// Fills the space around an edge without it. At most `limit` of the new edges or faces
    /// may cross the goal.
    fn remove_edge(&mut self, [p, q]: [usize; 2], goal: Goal, limit: usize) -> bool {
        let around: Vec<_> = self.cells_with([p, q]).collect();
        let count = around.len();
        if !(3..=MAX_RING).contains(&count) {
            return false;
        }
        // Each cell leads from one vertex of the ring to the next one.
        let mut steps = [[usize::MAX; 2]; MAX_RING];
        for (step, &index) in steps.iter_mut().zip(&around) {
            let cell = self.cells[index].unwrap_or_default();
            let mut others = cell.into_iter().filter(|&v| v != p && v != q);
            let (Some(s), Some(t)) = (others.next(), others.next()) else {
                return false;
            };
            *step = if self.orient([p, q, s, t]) > 0.0 {
                [s, t]
            } else {
                [t, s]
            };
        }
        let steps = &steps[..count];
        let next = |v: usize| steps.iter().find(|step| step[0] == v).map(|step| step[1]);
        let mut ring: Vec<usize> = steps.iter().map(|step| step[0]).min().into_iter().collect();
        while ring.len() < count {
            let Some(following) = next(ring[ring.len() - 1]) else {
                return false;
            };
            ring.push(following);
        }
        let is_unique = (1..count).all(|i| !ring[..i].contains(&ring[i]));
        if !is_unique || next(ring[count - 1]) != Some(ring[0]) {
            return false;
        }
        // The best triangles between the vertices `i` to `j` of the ring, by the crossings
        // that they cause.
        const IMPOSSIBLE: usize = usize::MAX / 4;
        let mut best = [[(0, 0); MAX_RING]; MAX_RING];
        for length in 2..count {
            for i in 0..count - length {
                let j = i + length;
                let is_new = length < count - 1;
                let own = match goal {
                    Goal::Face(face) if is_new => {
                        usize::from(self.crosses(face, [ring[i], ring[j]]))
                    }
                    _ => 0,
                };
                best[i][j] = (IMPOSSIBLE, 0);
                for k in i + 1..j {
                    let sum: usize = best[i][k].0 + best[k][j].0 + own;
                    if sum > limit || sum >= best[i][j].0 {
                        continue;
                    }
                    let triangle = [ring[i], ring[k], ring[j]];
                    let sum = match goal {
                        Goal::Edge(edge) => sum + usize::from(self.crosses(triangle, edge)),
                        Goal::Face(_) => sum,
                    };
                    let [a, b, c] = triangle;
                    if sum < best[i][j].0
                        && self.orient([a, b, c, q]) > 0.0
                        && self.orient([a, c, b, p]) > 0.0
                    {
                        best[i][j] = (sum, k);
                    }
                }
            }
        }
        if best[0][count - 1].0 > limit {
            return false;
        }
        let mut new = Vec::new();
        let mut stack = vec![(0, count - 1)];
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let k = best[i][j].1;
            let [a, b, c] = [ring[i], ring[k], ring[j]];
            new.extend([[a, b, c, q], [a, c, b, p]]);
            stack.extend([(i, k), (k, j)]);
        }
        self.replace(&around, &new);
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_triangle_between_flat_cells_is_recovered() {
        // The edge from the bottom to a point closely above the triangle crosses it.
        let height = 1e-3;
        let at = |degrees: f64, z: f64| [degrees.to_radians().cos(), degrees.to_radians().sin(), z];
        let points = [
            at(0.0, 0.0),
            at(120.0, 0.0),
            at(240.0, 0.0),
            [0.1, 0.05, height],
            [0.0, 0.0, -1.0],
        ];
        let mut cells = vec![[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]];
        for cell in &mut cells {
            let [a, b, c, d] = cell.map(|v| points[v]);
            if orient3(a, b, c, d) < 0.0 {
                cell.swap(0, 1);
            }
        }
        let volume = |cells: &[[usize; 4]]| -> f64 {
            cells
                .iter()
                .map(|cell| {
                    let [a, b, c, d] = cell.map(|v| points[v]);
                    orient3(a, b, c, d)
                })
                .sum()
        };
        let before = volume(&cells);
        assert_eq!(recover(&points, &mut cells, &[[0, 1, 2]], &[0]), []);
        assert_eq!(cells.len(), 2);
        assert!((volume(&cells) - before).abs() < 1e-12);
    }
}
