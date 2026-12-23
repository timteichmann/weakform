//! Improvement of the shape of tetrahedra.

use std::collections::{HashMap, HashSet};

use weakform_geometry::vector::{Point, add, cross, distance, scale, sub, unit};

use crate::delaunay3::sorted3;
use crate::{EDGE_VERTICES, FACE_VERTICES, signed_volume};

/// Shape quality of a tetrahedron: 1 if it is regular, 0 if flat, negative if inverted.
pub fn quality(corners: [Point; 4]) -> f64 {
    let squares: f64 = EDGE_VERTICES
        .iter()
        .map(|&[a, b]| distance(corners[a], corners[b]).powi(2))
        .sum();
    6.0 * std::f64::consts::SQRT_2 * signed_volume(corners) / (squares / 6.0).powf(1.5)
}

/// Elements that are better than this are left alone.
const GOOD: f64 = 0.6;
const MAX_PASSES: usize = 12;
/// Longest ring of elements around an edge that is reconnected.
const MAX_RING: usize = 8;

pub(crate) struct Optimizer {
    points: Vec<Point>,
    /// Removed cells are `None`.
    cells: Vec<Option<[usize; 4]>>,
    /// The body that each cell belongs to.
    bodies: Vec<usize>,
    /// Cells around each vertex.
    incident: Vec<Vec<usize>>,
    /// Vertices below this index are on the surface and do not move.
    fixed: usize,
    surface: HashSet<[usize; 3]>,
}

impl Optimizer {
    pub fn new(
        points: Vec<Point>,
        cells: Vec<([usize; 4], usize)>,
        fixed: usize,
        surface: HashSet<[usize; 3]>,
    ) -> Self {
        let mut incident = vec![Vec::new(); points.len()];
        for (index, (cell, _)) in cells.iter().enumerate() {
            cell.iter().for_each(|&v| incident[v].push(index));
        }
        Optimizer {
            points,
            bodies: cells.iter().map(|&(_, body)| body).collect(),
            cells: cells.into_iter().map(|(cell, _)| Some(cell)).collect(),
            incident,
            fixed,
            surface,
        }
    }

    pub fn run(&mut self) {
        for _ in 0..MAX_PASSES {
            let mut changes = 0;
            for index in 0..self.cells.len() {
                let is_bad = |cell| self.quality_of(cell) < GOOD;
                if self.cells[index].is_some_and(is_bad) {
                    changes += usize::from(self.reconnect(index));
                }
            }
            for vertex in self.fixed..self.points.len() {
                changes += usize::from(self.smooth(vertex));
            }
            if changes == 0 {
                return;
            }
        }
    }

    /// The points, cells and bodies of the cells, without unused vertices.
    pub fn finish(self) -> (Vec<Point>, Vec<[usize; 4]>, Vec<usize>) {
        let mut indices = HashMap::new();
        let mut points = Vec::new();
        // Surface vertices keep their index because they identify boundary faces.
        for (vertex, &point) in self.points.iter().enumerate() {
            if vertex < self.fixed || !self.incident[vertex].is_empty() {
                indices.insert(vertex, points.len());
                points.push(point);
            }
        }
        let (cells, bodies) = self
            .cells
            .iter()
            .zip(&self.bodies)
            .filter_map(|(cell, &body)| Some((cell.as_ref()?.map(|v| indices[&v]), body)))
            .unzip();
        (points, cells, bodies)
    }

    fn quality_of(&self, cell: [usize; 4]) -> f64 {
        quality(cell.map(|v| self.points[v]))
    }

    fn worst(&self, cells: impl IntoIterator<Item = [usize; 4]>) -> f64 {
        cells
            .into_iter()
            .map(|cell| self.quality_of(cell))
            .fold(f64::INFINITY, f64::min)
    }

    fn cell(&self, index: usize) -> [usize; 4] {
        self.cells[index].expect("incident cells exist")
    }

    fn replace(&mut self, old: &[usize], new: &[[usize; 4]]) {
        // Changes never reach across a surface.
        let body = self.bodies[old[0]];
        for &index in old {
            for v in self.cell(index) {
                self.incident[v].retain(|&other| other != index);
            }
            self.cells[index] = None;
        }
        for (position, &cell) in new.iter().enumerate() {
            let index = match old.get(position) {
                Some(&index) => index,
                None => {
                    self.cells.push(None);
                    self.bodies.push(body);
                    self.cells.len() - 1
                }
            };
            self.cells[index] = Some(cell);
            cell.iter().for_each(|&v| self.incident[v].push(index));
        }
    }

    /// Tries to improve a cell by connecting vertices differently.
    fn reconnect(&mut self, index: usize) -> bool {
        let cell = self.cell(index);
        EDGE_VERTICES
            .iter()
            .any(|&[a, b]| self.remove_edge(cell[a], cell[b]))
            || FACE_VERTICES
                .iter()
                .any(|face| self.remove_face(index, face.map(|v| cell[v])))
    }

    /// Replaces the cells around an inner edge by cells that do not contain it.
    fn remove_edge(&mut self, a: usize, b: usize) -> bool {
        let around: Vec<usize> = self.incident[a]
            .iter()
            .copied()
            .filter(|&c| self.cell(c).contains(&b))
            .collect();
        if around.len() < 3 || around.len() > MAX_RING {
            return false;
        }
        // Each cell leads from one vertex of the ring to the next one.
        let mut next = HashMap::new();
        for &c in &around {
            let cell = self.cell(c);
            let others: Vec<usize> = cell.into_iter().filter(|&v| v != a && v != b).collect();
            let corners = [a, b, others[0], others[1]].map(|v| self.points[v]);
            if signed_volume(corners) > 0.0 {
                next.insert(others[0], others[1]);
            } else {
                next.insert(others[1], others[0]);
            }
        }
        let start = self
            .cell(around[0])
            .into_iter()
            .find(|v| next.contains_key(v));
        let mut ring: Vec<usize> = start.into_iter().collect();
        while let Some(&v) = ring.last().and_then(|v| next.get(v)) {
            if v == ring[0] {
                break;
            }
            if ring.len() > around.len() {
                return false;
            }
            ring.push(v);
        }
        // Around an edge on the surface the ring is not closed.
        if ring.len() != around.len() || next.get(&ring[ring.len() - 1]) != Some(&ring[0]) {
            return false;
        }
        // On thin parts the edge can be closed off by surface faces on both sides.
        if ring
            .iter()
            .any(|&v| self.surface.contains(&sorted3([a, b, v])))
        {
            return false;
        }
        let current = self.worst(around.iter().map(|&c| self.cell(c)));
        let count = ring.len();
        let best = (0..count)
            .map(|apex| {
                let mut cells = Vec::with_capacity(2 * count - 4);
                for i in 1..count - 1 {
                    let [p, q, r] = [apex, apex + i, apex + i + 1].map(|k| ring[k % count]);
                    cells.push([p, q, r, b]);
                    cells.push([p, r, q, a]);
                }
                (self.worst(cells.iter().copied()), cells)
            })
            .max_by(|x, y| x.0.total_cmp(&y.0));
        match best {
            Some((quality, cells)) if quality > current + 1e-6 => {
                self.replace(&around, &cells);
                true
            }
            _ => false,
        }
    }

    /// Replaces two cells with a common face by three around a new edge.
    ///
    /// The face must be ordered counterclockwise when seen from outside the cell.
    fn remove_face(&mut self, index: usize, [a, b, c]: [usize; 3]) -> bool {
        if self.surface.contains(&sorted3([a, b, c])) {
            return false;
        }
        let other = self.incident[a].iter().copied().find(|&other| {
            let cell = self.cell(other);
            other != index && cell.contains(&b) && cell.contains(&c)
        });
        let Some(other) = other else {
            return false;
        };
        let apex = |cell: [usize; 4]| {
            cell.into_iter()
                .find(|v| ![a, b, c].contains(v))
                .expect("a cell has four vertices")
        };
        let (below, above) = (apex(self.cell(index)), apex(self.cell(other)));
        let cells = [
            [below, above, a, b],
            [below, above, b, c],
            [below, above, c, a],
        ];
        let current = self.worst([self.cell(index), self.cell(other)]);
        if self.worst(cells) <= current + 1e-6 {
            return false;
        }
        self.replace(&[index, other], &cells);
        true
    }

    /// Moves an inner vertex to improve the worst cell around it.
    fn smooth(&mut self, vertex: usize) -> bool {
        let cells: Vec<[usize; 4]> = self.incident[vertex]
            .iter()
            .map(|&c| self.cell(c))
            .collect();
        if cells.is_empty() {
            return false;
        }
        let mut current = self.worst(cells.iter().copied());
        if current >= GOOD {
            return false;
        }
        let mut improved = false;
        for _ in 0..3 {
            let position = self.points[vertex];
            let mut center = [0.0; 3];
            let mut worst: Option<([usize; 4], f64)> = None;
            for &cell in &cells {
                for v in cell {
                    center = add(center, self.points[v]);
                }
                let quality = self.quality_of(cell);
                if worst.is_none_or(|(_, q)| quality < q) {
                    worst = Some((cell, quality));
                }
            }
            // The moved vertex is part of every cell and does not count.
            let count = cells.len() as f64;
            let center = scale(sub(center, scale(position, count)), 1.0 / (3.0 * count));
            let mut steps = vec![sub(center, position)];
            if let Some((cell, _)) = worst {
                let local = cell.iter().position(|&v| v == vertex).unwrap_or(0);
                let [a, b, c] = FACE_VERTICES[local].map(|i| self.points[cell[i]]);
                if let Some(outward) = unit(cross(sub(b, a), sub(c, a))) {
                    steps.push(scale(outward, -0.3 * distance(a, b)));
                }
            }
            let mut best = position;
            for step in steps {
                for factor in [1.0, 0.5, 0.25, 0.1] {
                    self.points[vertex] = add(position, scale(step, factor));
                    let quality = self.worst(cells.iter().copied());
                    if quality > current + 1e-4 {
                        current = quality;
                        best = self.points[vertex];
                    }
                }
            }
            self.points[vertex] = best;
            if best == position {
                break;
            }
            improved = true;
        }
        improved
    }
}
