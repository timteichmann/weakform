//! The cells of a mesh that contain points.

use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub};

use crate::Mesh;

/// Points this far outside, in barycentric coordinates, still count as inside.
const INSIDE: f64 = 1e-9;
/// Cells that are passed before the tree is used.
const LONGEST_WALK: usize = 60;

struct Node {
    low: Point,
    high: Point,
    first: usize,
    count: usize,
    halves: Option<[usize; 2]>,
}

/// Finds cells by position, taking them as if their sides were straight.
pub struct Locator<'a> {
    mesh: &'a Mesh,
    cells: Vec<usize>,
    nodes: Vec<Node>,
}

impl<'a> Locator<'a> {
    pub fn new(mesh: &'a Mesh) -> Self {
        let mut locator = Locator {
            mesh,
            cells: (0..mesh.cell_count()).collect(),
            nodes: Vec::new(),
        };
        let boxes: Vec<[Point; 2]> = (0..mesh.cell_count()).map(|c| locator.extent(c)).collect();
        locator.divide(&boxes, 0, mesh.cell_count());
        locator
    }

    pub fn mesh(&self) -> &'a Mesh {
        self.mesh
    }

    fn corners(&self, cell: usize) -> impl Iterator<Item = Point> + '_ {
        let vertices = self.mesh.cell_vertices(cell).iter();
        vertices.map(|&v| self.mesh.vertices()[v])
    }

    fn extent(&self, cell: usize) -> [Point; 2] {
        let start = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        self.corners(cell).fold(start, |[low, high], p| {
            [
                std::array::from_fn(|i| low[i].min(p[i])),
                std::array::from_fn(|i| high[i].max(p[i])),
            ]
        })
    }

    fn divide(&mut self, boxes: &[[Point; 2]], first: usize, count: usize) -> usize {
        let cells = &mut self.cells[first..first + count];
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for &cell in cells.iter() {
            low = std::array::from_fn(|i| low[i].min(boxes[cell][0][i]));
            high = std::array::from_fn(|i| high[i].max(boxes[cell][1][i]));
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            low,
            high,
            first,
            count,
            halves: None,
        });
        if count > 6 {
            let extent = |i: usize| high[i] - low[i];
            let axis = (1..3).fold(0, |a, b| if extent(b) > extent(a) { b } else { a });
            let half = count / 2;
            let middle = |cell: &usize| boxes[*cell][0][axis] + boxes[*cell][1][axis];
            cells.select_nth_unstable_by(half, |a, b| middle(a).total_cmp(&middle(b)));
            let halves = [
                self.divide(boxes, first, half),
                self.divide(boxes, first + half, count - half),
            ];
            self.nodes[index].halves = Some(halves);
        }
        index
    }

    /// Barycentric coordinates in a cell, of which negative ones belong to points outside.
    pub fn coordinates(&self, cell: usize, point: Point) -> [f64; 4] {
        let [o, a, b, c] = self.mesh.cell_points(cell);
        let [a, b, c, offset] = [a, b, c, point].map(|p| sub(p, o));
        let volume = dot(a, cross(b, c));
        let mut result = [
            0.0,
            dot(offset, cross(b, c)) / volume,
            dot(a, cross(offset, c)) / volume,
            dot(a, cross(b, offset)) / volume,
        ];
        result[self.mesh.dimension() + 1..].fill(0.0);
        result[0] = 1.0 - result[1..].iter().sum::<f64>();
        result
    }

    /// The distance to a point of the cell that is near, though not always the nearest.
    fn distance(&self, cell: usize, coordinates: &[f64; 4], point: Point) -> f64 {
        let inside = coordinates.map(|l| l.max(0.0));
        let sum: f64 = inside.iter().sum();
        let corners = self.corners(cell).zip(inside);
        let near = corners.fold([0.0; 3], |sum, (p, l)| add(sum, scale(p, l)));
        norm(sub(scale(near, 1.0 / sum), point))
    }

    /// The cell that contains a point, or one next to it if there is none, with the
    /// barycentric coordinates. The search starts at a cell and may exclude others.
    ///
    /// Returns `None` if all cells are excluded.
    pub fn find(
        &self,
        point: Point,
        start: usize,
        is_allowed: impl Fn(usize) -> bool,
    ) -> Option<(usize, [f64; 4])> {
        let mut cell = start;
        for _ in 0..LONGEST_WALK {
            let coordinates = self.coordinates(cell, point);
            let own = coordinates[..=self.mesh.dimension()].iter();
            let lowest = own.zip(0..).min_by(|a, b| a.0.total_cmp(b.0));
            let Some((&lowest, facet)) = lowest else {
                break;
            };
            if lowest >= -INSIDE {
                if is_allowed(cell) {
                    return Some((cell, coordinates));
                }
                break;
            }
            match self.mesh.neighbor(cell, facet) {
                Some(next) => cell = next,
                None => break,
            }
        }
        self.search(point, is_allowed)
    }

    /// The cell that contains a point with the reference coordinates there, which are those
    /// of a point nearby if it is outside of all cells. See [`Locator::find`].
    pub fn place(
        &self,
        point: Point,
        start: usize,
        is_allowed: impl Fn(usize) -> bool,
    ) -> Option<(usize, Point)> {
        const STEPS: usize = 20;
        let (cell, straight) = self.find(point, start, &is_allowed)?;
        let exact = |cell: usize, mut place: [f64; 4]| {
            if self.mesh.cell_bends(cell).is_none() {
                return place;
            }
            for _ in 0..STEPS {
                let own = self.mesh.position(cell, [place[1], place[2], place[3]]);
                // The straight cell tells the way well enough.
                let [origin, ..] = self.mesh.cell_points(cell);
                let step = self.coordinates(cell, add(origin, sub(point, own)));
                for (place, step) in place[1..].iter_mut().zip(&step[1..]) {
                    *place += step;
                }
                place[0] = 1.0 - place[1..].iter().sum::<f64>();
                if step[1..].iter().all(|step| step.abs() < 1e-12) {
                    break;
                }
            }
            place
        };
        let lowest = |place: &[f64; 4]| place.iter().copied().fold(f64::INFINITY, f64::min);
        let mut best = (cell, exact(cell, straight));
        if lowest(&best.1) < -INSIDE {
            // Curved sides move points to cells nearby.
            for facet in 0..=self.mesh.dimension() {
                let other = self.mesh.neighbor(cell, facet);
                if let Some(other) = other.filter(|&other| is_allowed(other)) {
                    let place = exact(other, self.coordinates(other, point));
                    if lowest(&place) > lowest(&best.1) {
                        best = (other, place);
                    }
                }
            }
        }
        let (cell, place) = best;
        let inside = place.map(|l| l.max(0.0));
        let sum: f64 = inside.iter().sum();
        Some((cell, [1, 2, 3].map(|i| inside[i] / sum)))
    }

    fn search(
        &self,
        point: Point,
        is_allowed: impl Fn(usize) -> bool,
    ) -> Option<(usize, [f64; 4])> {
        let gap = |node: usize| {
            let Node { low, high, .. } = &self.nodes[node];
            norm(std::array::from_fn(|i| {
                (low[i] - point[i]).max(point[i] - high[i]).max(0.0)
            }))
        };
        let mut best = (f64::INFINITY, None);
        let mut stack = vec![0];
        while let Some(index) = stack.pop() {
            if gap(index) >= best.0 {
                continue;
            }
            let node = &self.nodes[index];
            if let Some([a, b]) = node.halves {
                let is_first = gap(a) < gap(b);
                stack.extend(if is_first { [b, a] } else { [a, b] });
                continue;
            }
            let cells = &self.cells[node.first..node.first + node.count];
            for &cell in cells.iter().filter(|&&cell| is_allowed(cell)) {
                let coordinates = self.coordinates(cell, point);
                if coordinates.iter().all(|&l| l >= -INSIDE) {
                    return Some((cell, coordinates));
                }
                let distance = self.distance(cell, &coordinates, point);
                if distance < best.0 {
                    best = (distance, Some((cell, coordinates)));
                }
            }
        }
        best.1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::box_mesh;

    #[test]
    fn points_are_found_from_any_start() {
        let mesh = box_mesh([1.0, 2.0, 1.0], [5, 6, 4]);
        let locator = Locator::new(&mesh);
        for i in 0..200 {
            let t = f64::from(i);
            let point = [0.37 * t, 0.71 * t, 0.13 * t].map(f64::fract);
            let start = (37 * i as usize) % mesh.cell_count();
            let (cell, l) = locator.find(point, start, |_| true).unwrap();
            assert!(l.iter().all(|&l| l > -1e-8));
            let corners = locator.corners(cell).zip(l);
            let again = corners.fold([0.0; 3], |sum, (p, l)| add(sum, scale(p, l)));
            assert!(norm(sub(again, point)) < 1e-12);
        }
        // Outside, and with some cells excluded.
        let (cell, _) = locator.find([1.1, 0.5, 0.5], 0, |_| true).unwrap();
        assert!(locator.corners(cell).any(|p| p[0] == 1.0));
        let (cell, _) = locator.find([0.1; 3], 0, |cell| cell > 300).unwrap();
        assert!(cell > 300);
        assert!(locator.find([0.1; 3], 0, |_| false).is_none());
    }
}
