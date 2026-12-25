//! Incremental Delaunay triangulation in the plane.
//!
//! A new point replaces all triangles whose circles contain it, with circles that are measured on
//! the surface.

use weakform_geometry::hash::{HashMap, HashSet};

use crate::predicates::{in_circle, orient2};

pub(crate) type Point2 = [f64; 2];
/// Converts distances in a chart to lengths on its surface.
pub(crate) type Metric = [f64; 3];

const NONE: usize = usize::MAX;

#[derive(Clone, Copy)]
struct Triangle {
    vertices: [usize; 3],
    /// Neighbor `i` is opposite vertex `i`.
    neighbors: [usize; 3],
    inside: bool,
    alive: bool,
    /// The last search for a cavity that selected the triangle.
    search: usize,
}

/// The first three points are the corners of a triangle that encloses all others.
pub(crate) struct Delaunay2 {
    points: Vec<Point2>,
    triangles: Vec<Triangle>,
    free: Vec<usize>,
    recent: usize,
    /// The number of searches for cavities so far.
    search: usize,
    /// Edges that insertions must not remove, with sorted end points.
    pub walls: HashSet<[usize; 2]>,
}

pub(crate) fn sorted2([a, b]: [usize; 2]) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

impl Delaunay2 {
    /// Creates a triangulation for points within the given bounds.
    pub fn new(low: Point2, high: Point2) -> Self {
        let center = [(low[0] + high[0]) / 2.0, (low[1] + high[1]) / 2.0];
        let size = 50.0 * (high[0] - low[0]).max(high[1] - low[1]);
        Delaunay2 {
            points: vec![
                [center[0] - size, center[1] - size],
                [center[0] + size, center[1] - size],
                [center[0], center[1] + size],
            ],
            triangles: vec![Triangle {
                vertices: [0, 1, 2],
                neighbors: [NONE; 3],
                inside: false,
                alive: true,
                search: 0,
            }],
            free: Vec::new(),
            recent: 0,
            search: 0,
            walls: HashSet::default(),
        }
    }

    pub fn point(&self, vertex: usize) -> Point2 {
        self.points[vertex]
    }

    fn corners(&self, triangle: usize) -> [Point2; 3] {
        self.triangles[triangle].vertices.map(|v| self.points[v])
    }

    /// Indices of all current triangles.
    pub fn triangles(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.triangles.len()).filter(|&t| self.triangles[t].alive)
    }

    pub fn vertices(&self, triangle: usize) -> [usize; 3] {
        self.triangles[triangle].vertices
    }

    /// Whether the triangle still exists with these vertices.
    pub fn exists(&self, triangle: usize, vertices: [usize; 3]) -> bool {
        self.triangles[triangle].alive && self.triangles[triangle].vertices == vertices
    }

    pub fn is_inside(&self, triangle: usize) -> bool {
        self.triangles[triangle].inside
    }

    /// A triangle that contains the point, or `None` outside of the triangulation.
    pub fn locate(&self, point: Point2) -> Option<usize> {
        let mut current = self.recent;
        'walk: for step in 0..self.triangles.len() + 10 {
            let corners = self.corners(current);
            for turn in 0..3 {
                // Varying the first edge prevents endless cycles.
                let i = (turn + step) % 3;
                if orient2(corners[(i + 1) % 3], corners[(i + 2) % 3], point) < 0.0 {
                    current = self.triangles[current].neighbors[i];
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

    /// Inserts a point and returns its index and the new triangles.
    ///
    /// Circles are those of the given metric, which converts distances as
    /// described for [`Chart::metric`](weakform_geometry::Chart::metric).
    ///
    /// Nothing changes and `None` is returned if the point exists already, is
    /// outside, or cannot be connected without removing a wall.
    pub fn insert(&mut self, point: Point2, metric: Metric) -> Option<(usize, Vec<usize>)> {
        let start = self.locate(point)?;
        let inside = self.triangles[start].inside;
        let mut cavity = vec![start];
        self.search += 1;
        self.triangles[start].search = self.search;
        let stretched = |[u, v]: Point2| {
            let [a, b, c] = metric;
            [a * u + b * v, c * v]
        };
        let center = stretched(point);
        let mut next = 0;
        while next < cavity.len() {
            let triangle = self.triangles[cavity[next]];
            next += 1;
            for i in 0..3 {
                let edge = [1, 2].map(|k| triangle.vertices[(i + k) % 3]);
                let neighbor = triangle.neighbors[i];
                let is_free = neighbor != NONE && !self.is_selected(neighbor);
                let conflict = is_free && !self.walls.contains(&sorted2(edge)) && {
                    let [a, b, c] = self.corners(neighbor).map(stretched);
                    in_circle(a, b, c, center) > 0.0
                };
                if conflict {
                    self.triangles[neighbor].search = self.search;
                    cavity.push(neighbor);
                }
            }
        }
        let is_uniform = metric[1] == 0.0 && metric[0] == metric[2];
        let mut rim = self.rim(&cavity);
        while let Some(&(_, _, hidden)) = rim
            .iter()
            .find(|&&([a, b], ..)| orient2(self.points[a], self.points[b], point) <= 0.0)
        {
            // The point must see all of the rim. This can only fail because of
            // walls, or because the triangles followed a different metric.
            if is_uniform || hidden == start {
                return None;
            }
            cavity = self.connected(start, hidden);
            rim = self.rim(&cavity);
        }
        let rim: Vec<([usize; 2], usize)> = rim
            .into_iter()
            .map(|(edge, neighbor, _)| (edge, neighbor))
            .collect();
        if self.loses_wall(&cavity) {
            return None;
        }

        self.points.push(point);
        let vertex = self.points.len() - 1;
        for &triangle in &cavity {
            self.triangles[triangle].alive = false;
            self.free.push(triangle);
        }
        let mut created = Vec::with_capacity(rim.len());
        // New triangles by the first and by the second vertex of their rim edge.
        let (mut starting, mut ending) = (HashMap::default(), HashMap::default());
        for &([a, b], neighbor) in &rim {
            let triangle = Triangle {
                vertices: [a, b, vertex],
                neighbors: [NONE, NONE, neighbor],
                inside,
                alive: true,
                search: 0,
            };
            let index = match self.free.pop() {
                Some(index) => {
                    self.triangles[index] = triangle;
                    index
                }
                None => {
                    self.triangles.push(triangle);
                    self.triangles.len() - 1
                }
            };
            if neighbor != NONE {
                let other = &mut self.triangles[neighbor];
                let side = (0..3)
                    .find(|&i| other.vertices[i] != a && other.vertices[i] != b)
                    .expect("neighbors share only one edge");
                other.neighbors[side] = index;
            }
            starting.insert(a, index);
            ending.insert(b, index);
            created.push(index);
        }
        for &index in &created {
            let [a, b, _] = self.triangles[index].vertices;
            self.triangles[index].neighbors[0] = starting[&b];
            self.triangles[index].neighbors[1] = ending[&a];
        }
        self.recent = created[0];
        Some((vertex, created))
    }

    /// Whether a triangle belongs to the current cavity.
    fn is_selected(&self, triangle: usize) -> bool {
        self.triangles[triangle].search == self.search
    }

    /// Edges around the cavity, with the triangles outside and inside.
    fn rim(&self, cavity: &[usize]) -> Vec<([usize; 2], usize, usize)> {
        let mut rim = Vec::new();
        for &index in cavity {
            let triangle = self.triangles[index];
            for i in 0..3 {
                let neighbor = triangle.neighbors[i];
                if neighbor == NONE || !self.is_selected(neighbor) {
                    let edge = [1, 2].map(|k| triangle.vertices[(i + k) % 3]);
                    rim.push((edge, neighbor, index));
                }
            }
        }
        rim
    }

    /// Reduces the cavity to the part that is still connected to `start` without the
    /// triangle `removed`.
    fn connected(&mut self, start: usize, removed: usize) -> Vec<usize> {
        let previous = self.search;
        self.search += 1;
        self.triangles[start].search = self.search;
        let mut result = vec![start];
        let mut next = 0;
        while next < result.len() {
            for neighbor in self.triangles[result[next]].neighbors {
                if ![NONE, removed].contains(&neighbor)
                    && self.triangles[neighbor].search == previous
                {
                    self.triangles[neighbor].search = self.search;
                    result.push(neighbor);
                }
            }
            next += 1;
        }
        result
    }

    /// Whether removing the cavity would remove a wall that lies inside it.
    fn loses_wall(&self, cavity: &[usize]) -> bool {
        cavity.iter().any(|&t| {
            let Triangle {
                vertices: v,
                neighbors,
                ..
            } = self.triangles[t];
            (0..3).any(|i| {
                let edge = sorted2([v[(i + 1) % 3], v[(i + 2) % 3]]);
                let is_inner = neighbors[i] != NONE && self.is_selected(neighbors[i]);
                is_inner && self.walls.contains(&edge)
            })
        })
    }

    pub fn edges(&self) -> HashSet<[usize; 2]> {
        self.triangles()
            .flat_map(|t| {
                let [a, b, c] = self.vertices(t);
                [[a, b], [b, c], [c, a]].map(sorted2)
            })
            .collect()
    }

    /// Marks triangles as inside if an odd number of walls separates them from the outside.
    pub fn classify(&mut self) {
        let start = self
            .triangles()
            .find(|&t| self.vertices(t).contains(&0))
            .expect("the enclosing corners are always connected");
        let mut visited = vec![false; self.triangles.len()];
        visited[start] = true;
        self.triangles[start].inside = false;
        let mut stack = vec![start];
        while let Some(current) = stack.pop() {
            let triangle = self.triangles[current];
            for i in 0..3 {
                let neighbor = triangle.neighbors[i];
                if neighbor == NONE || std::mem::replace(&mut visited[neighbor], true) {
                    continue;
                }
                let edge = [1, 2].map(|k| triangle.vertices[(i + k) % 3]);
                let crosses = self.walls.contains(&sorted2(edge));
                self.triangles[neighbor].inside = triangle.inside != crosses;
                stack.push(neighbor);
            }
        }
    }
}
