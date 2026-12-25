//! Sizes that depend on the direction.
//!
//! A metric is a symmetric matrix `M` in which edges `e` of the wanted length satisfy
//! `e M e = 1`. Cells that are long along a layer and thin across it are regular in the
//! metric of that layer.
//!
//! Such metrics are common in mesh adaptation.

use weakform_geometry::vector::{Point, dot, scale};

/// The entries `xx, yy, zz, xy, yz, zx` of a symmetric matrix. In a plane, `zz` is 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Metric(pub [f64; 6]);

impl Metric {
    /// The same size in all directions.
    pub fn uniform(size: f64, dimension: usize) -> Self {
        let value = size.powi(-2);
        let unused = if dimension == 3 { value } else { 1.0 };
        Metric([value, value, unused, 0.0, 0.0, 0.0])
    }

    pub fn from_matrix(m: [Point; 3]) -> Self {
        Metric([m[0][0], m[1][1], m[2][2], m[0][1], m[1][2], m[2][0]])
    }

    pub fn matrix(&self) -> [Point; 3] {
        let [xx, yy, zz, xy, yz, zx] = self.0;
        [[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]]
    }

    pub fn apply(&self, v: Point) -> Point {
        self.matrix().map(|row| dot(row, v))
    }

    /// The length of a vector.
    pub fn length(&self, v: Point) -> f64 {
        dot(v, self.apply(v)).max(0.0).sqrt()
    }

    pub fn determinant(&self) -> f64 {
        let [xx, yy, zz, xy, yz, zx] = self.0;
        xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * zx) + zx * (xy * yz - yy * zx)
    }

    /// Eigenvalues with their directions.
    ///
    /// By the rotations of Jacobi.
    pub fn eigen(&self) -> [(f64, Point); 3] {
        let mut a = self.matrix();
        let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        // Rotations that remove one entry after another.
        for _ in 0..30 {
            let size: f64 = (0..3).map(|i| a[i][i].abs()).sum();
            let rest = a[0][1].abs() + a[1][2].abs() + a[2][0].abs();
            if rest <= 1e-15 * size {
                break;
            }
            for (p, q) in [(0, 1), (1, 2), (0, 2)] {
                if a[p][q] == 0.0 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let sign = if theta < 0.0 { -1.0 } else { 1.0 };
                let t = sign / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for row in &mut a {
                    (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
                }
                for k in 0..3 {
                    (a[p][k], a[q][k]) = (c * a[p][k] - s * a[q][k], s * a[p][k] + c * a[q][k]);
                    (v[p][k], v[q][k]) = (c * v[p][k] - s * v[q][k], s * v[p][k] + c * v[q][k]);
                }
            }
        }
        std::array::from_fn(|i| (a[i][i], v[i]))
    }

    /// The matrix with other eigenvalues.
    pub fn map(&self, change: impl Fn(f64) -> f64) -> Self {
        Metric::from_eigen(self.eigen().map(|(value, axis)| (change(value), axis)))
    }

    pub fn from_eigen(parts: [(f64, Point); 3]) -> Self {
        let mut matrix = [[0.0; 3]; 3];
        for (value, axis) in parts {
            for (i, row) in matrix.iter_mut().enumerate() {
                for (j, entry) in row.iter_mut().enumerate() {
                    *entry += value * axis[i] * axis[j];
                }
            }
        }
        Metric::from_matrix(matrix)
    }

    pub fn scaled(&self, factor: f64) -> Self {
        Metric(self.0.map(|entry| factor * entry))
    }

    /// The metric for cells of the same shape, a number of which fill one of this metric.
    pub fn scaled_in(&self, number: f64, dimension: usize) -> Self {
        let mut result = self.scaled(number.powf(2.0 / dimension as f64));
        if dimension == 2 {
            result.0[2] = 1.0;
        }
        result
    }

    /// The sum of matrices with weights.
    pub fn combine(parts: impl IntoIterator<Item = (f64, Metric)>) -> Self {
        let mut sum = [0.0; 6];
        for (weight, metric) in parts {
            for (sum, entry) in sum.iter_mut().zip(metric.0) {
                *sum += weight * entry;
            }
        }
        Metric(sum)
    }

    /// The largest sizes that both metrics allow in all directions.
    ///
    /// Both matrices are diagonal in a common basis.
    pub fn intersect(&self, other: &Metric) -> Self {
        // In the space where the first metric is the identity.
        let to = self.map(|value| value.sqrt().recip());
        let back = self.map(f64::sqrt);
        let inner = other.between(&to);
        inner.map(|value| value.max(1.0)).between(&back)
    }

    /// The product `S M S` with a symmetric matrix.
    fn between(&self, side: &Metric) -> Self {
        let columns = side.matrix().map(|column| self.apply(column));
        let row =
            |i: usize| -> Point { std::array::from_fn(|j| dot(side.matrix()[i], columns[j])) };
        Metric::from_matrix([row(0), row(1), row(2)])
    }

    /// The metric at a distance `way` from a place with this one, if sizes grow by a rate.
    ///
    /// All sizes grow by the same factor.
    pub fn grown(&self, way: Point, rate: f64) -> Self {
        self.scaled((1.0 + rate * self.length(way)).powi(-2))
    }

    pub fn is_valid(&self) -> bool {
        self.0.iter().all(|entry| entry.is_finite())
            && self.eigen().iter().all(|(value, _)| *value > 0.0)
    }
}

/// The length of an edge whose ends have different metrics.
pub fn edge_length(edge: Point, start: &Metric, end: &Metric) -> f64 {
    let (a, b) = (start.length(edge), end.length(edge));
    let ratio = a / b;
    if (ratio - 1.0).abs() < 1e-3 {
        return (a + b) / 2.0;
    }
    // The size changes exponentially along the edge.
    (a - b) / ratio.ln()
}

/// The metric in which a simplex with these sides from its first corner is regular.
pub fn metric_of_cell(points: &[Point; 4], dimension: usize) -> Metric {
    use weakform_geometry::vector::{cross, sub};
    // The matrix that maps a regular simplex to the cell.
    let sides = [1, 2, 3].map(|i| sub(points[i], points[0]));
    let root = f64::sqrt;
    // The matrix with the sides of a regular simplex as columns.
    let regular: [Point; 3] = if dimension == 3 {
        [
            [1.0, 0.5, 0.5],
            [0.0, root(3.0) / 2.0, root(3.0) / 6.0],
            [0.0, 0.0, root(2.0 / 3.0)],
        ]
    } else {
        [
            [1.0, 0.5, 0.0],
            [0.0, root(3.0) / 2.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    };
    let volume = dot(sides[0], cross(sides[1], sides[2]));
    let inverse = [
        cross(sides[1], sides[2]),
        cross(sides[2], sides[0]),
        cross(sides[0], sides[1]),
    ]
    .map(|row| scale(row, 1.0 / volume));
    // J = regular * inverse maps the cell to the regular one.
    let j: [Point; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|k| (0..3).map(|l| regular[i][l] * inverse[l][k]).sum())
    });
    Metric::from_matrix(std::array::from_fn(|a| {
        std::array::from_fn(|b| (0..3).map(|i| j[i][a] * j[i][b]).sum())
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: &Metric, b: &Metric) -> bool {
        a.0.iter().zip(b.0).all(|(x, y)| (x - y).abs() < 1e-9)
    }

    #[test]
    fn eigenvalues_restore_the_matrix() {
        let metric = Metric([4.0, 3.0, 9.0, 1.0, -0.5, 2.0]);
        assert!(close(&metric.map(|x| x), &metric));
        let product: f64 = metric.eigen().iter().map(|(value, _)| value).product();
        assert!((product - metric.determinant()).abs() < 1e-9);
    }

    #[test]
    fn intersections_allow_no_larger_sizes() {
        let first = Metric([4.0, 1.0, 1.0, 0.5, 0.0, 0.1]);
        let second = Metric([1.0, 9.0, 1.0, 0.0, 0.7, 0.0]);
        let both = first.intersect(&second);
        for i in 0..50 {
            let angle = f64::from(i);
            let way = [angle.cos(), angle.sin(), (2.0 * angle).cos()];
            let least = first.length(way).max(second.length(way));
            assert!(both.length(way) > least - 1e-9);
        }
        assert!(close(&first.intersect(&first.scaled(0.1)), &first));
    }

    #[test]
    fn cells_are_regular_in_their_own_metric() {
        let points = [[0.0; 3], [2.0, 0.0, 0.0], [0.3, 1.0, 0.1], [0.2, 0.4, 0.05]];
        let metric = metric_of_cell(&points, 3);
        for i in 0..4 {
            for j in 0..i {
                let edge = std::array::from_fn(|k| points[i][k] - points[j][k]);
                assert!((metric.length(edge) - 1.0).abs() < 1e-9);
            }
        }
    }
}
