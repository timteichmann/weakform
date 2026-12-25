//! Geometric tests with exactly correct signs.
//!
//! Each test is first evaluated with ordinary arithmetic. Only if rounding
//! could have changed the sign, it is repeated with exact arithmetic.
//!
//! Exact numbers are expansions of floating point numbers. The bounds for the rounding errors are
//! simpler and more generous thanusual.

use weakform_geometry::vector::Point;

/// An exact number: the sum of components that do not overlap, smallest first.
#[derive(Clone, Default)]
struct Exact(Vec<f64>);

/// The rounded sum and its rounding error.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_part = sum - a;
    let a_part = sum - b_part;
    (sum, (a - a_part) + (b - b_part))
}

impl Exact {
    fn difference(a: f64, b: f64) -> Self {
        let (sum, error) = two_sum(a, -b);
        Exact([error, sum].into_iter().filter(|&x| x != 0.0).collect())
    }

    fn add_component(&mut self, value: f64) {
        let mut carry = value;
        let mut kept = 0;
        for index in 0..self.0.len() {
            let (sum, error) = two_sum(carry, self.0[index]);
            carry = sum;
            if error != 0.0 {
                self.0[kept] = error;
                kept += 1;
            }
        }
        self.0.truncate(kept);
        if carry != 0.0 {
            self.0.push(carry);
        }
    }

    fn plus(mut self, other: &Exact) -> Self {
        for &component in &other.0 {
            self.add_component(component);
        }
        self
    }

    fn times(&self, other: &Exact) -> Self {
        let mut result = Exact(Vec::with_capacity(2 * self.0.len() * other.0.len()));
        for &a in &self.0 {
            for &b in &other.0 {
                let product = a * b;
                result.add_component(a.mul_add(b, -product));
                result.add_component(product);
            }
        }
        result
    }

    fn negated(mut self) -> Self {
        self.0.iter_mut().for_each(|x| *x = -*x);
        self
    }

    /// The largest component, which has the sign of the number.
    fn sign(&self) -> f64 {
        self.0.last().copied().unwrap_or(0.0)
    }
}

/// Returns an approximate determinant, or an exact sign if that is uncertain.
fn filtered(value: f64, magnitude: f64, exact: impl FnOnce() -> Exact) -> f64 {
    // Generous compared with the rounding error bounds of all tests below.
    const RELATIVE_ERROR: f64 = 64.0 * f64::EPSILON;
    if magnitude == 0.0 || value.abs() > RELATIVE_ERROR * magnitude {
        value
    } else {
        exact().sign()
    }
}

fn determinant(rows: [&[Exact]; 3]) -> Exact {
    let minor = |i: usize, j: usize| {
        let product = rows[1][i].times(&rows[2][j]);
        product.plus(&rows[1][j].times(&rows[2][i]).negated())
    };
    let first = rows[0][0].times(&minor(1, 2));
    let second = rows[0][1].times(&minor(0, 2)).negated();
    first.plus(&second).plus(&rows[0][2].times(&minor(0, 1)))
}

fn exact_offsets<const D: usize>(point: [f64; D], origin: [f64; D]) -> Vec<Exact> {
    (0..D)
        .map(|i| Exact::difference(point[i], origin[i]))
        .collect()
}

fn exact_square(vector: &[Exact]) -> Exact {
    vector
        .iter()
        .fold(Exact::default(), |sum, x| sum.plus(&x.times(x)))
}

/// Value and magnitude of the determinant of three rows.
fn float_determinant(a: Point, b: Point, c: Point) -> (f64, f64) {
    let (mut value, mut magnitude) = (0.0, 0.0);
    for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
        let (left, right) = (b[j] * c[k], b[k] * c[j]);
        value += a[i] * (left - right);
        magnitude += a[i].abs() * (left.abs() + right.abs());
    }
    (value, magnitude)
}

/// Positive if `a`, `b`, `c` turn counterclockwise, zero if they are on a line.
pub(crate) fn orient2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    let left = (a[0] - c[0]) * (b[1] - c[1]);
    let right = (a[1] - c[1]) * (b[0] - c[0]);
    filtered(left - right, left.abs() + right.abs(), || {
        let (u, v) = (exact_offsets(a, c), exact_offsets(b, c));
        u[0].times(&v[1]).plus(&u[1].times(&v[0]).negated())
    })
}

/// Positive if `d` is inside the circle through the counterclockwise `a`, `b`, `c`.
pub(crate) fn in_circle(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let lifted = [a, b, c].map(|p| {
        let [x, y] = [p[0] - d[0], p[1] - d[1]];
        [x, y, x * x + y * y]
    });
    let (value, magnitude) = float_determinant(lifted[0], lifted[1], lifted[2]);
    filtered(value, magnitude, || {
        let [a, b, c] = [a, b, c].map(|p| {
            let mut row = exact_offsets(p, d);
            row.push(exact_square(&row));
            row
        });
        determinant([&a, &b, &c])
    })
}

/// Positive if the tetrahedron `a`, `b`, `c`, `d` is positively oriented.
pub(crate) fn orient3(a: Point, b: Point, c: Point, d: Point) -> f64 {
    let offset = |p: Point| [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let (value, magnitude) = float_determinant(offset(b), offset(c), offset(d));
    filtered(value, magnitude, || {
        let [b, c, d] = [b, c, d].map(|p| exact_offsets(p, a));
        determinant([&b, &c, &d])
    })
}

/// Positive if `e` is inside the sphere through a positively oriented tetrahedron.
pub(crate) fn in_sphere([a, b, c, d]: [Point; 4], e: Point) -> f64 {
    let rows = [a, b, c, d].map(|p| [p[0] - e[0], p[1] - e[1], p[2] - e[2]]);
    // Each row together with the sign and the rows of its minor.
    const EXPANSION: [(usize, f64, [usize; 3]); 4] = [
        (0, 1.0, [1, 2, 3]),
        (1, -1.0, [0, 2, 3]),
        (2, 1.0, [0, 1, 3]),
        (3, -1.0, [0, 1, 2]),
    ];
    let (mut value, mut magnitude) = (0.0, 0.0);
    for (row, sign, [i, j, k]) in EXPANSION {
        let square: f64 = rows[row].iter().map(|x| x * x).sum();
        let (minor, size) = float_determinant(rows[i], rows[j], rows[k]);
        value += sign * square * minor;
        magnitude += square * size;
    }
    filtered(value, magnitude, || {
        let rows = [a, b, c, d].map(|p| exact_offsets(p, e));
        EXPANSION
            .into_iter()
            .fold(Exact::default(), |sum, (row, sign, [i, j, k])| {
                let minor = determinant([&rows[i], &rows[j], &rows[k]]);
                let term = exact_square(&rows[row]).times(&minor);
                sum.plus(&if sign > 0.0 { term } else { term.negated() })
            })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const TETRAHEDRON: [Point; 4] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];

    #[test]
    fn signs_follow_the_conventions() {
        let [a, b, c] = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        assert!(orient2(a, b, c) > 0.0 && orient2(b, a, c) < 0.0);
        assert!(in_circle(a, b, c, [0.5, 0.5]) > 0.0);
        assert!(in_circle(a, b, c, [1.1, 1.1]) < 0.0);
        let [a, b, c, d] = TETRAHEDRON;
        assert!(orient3(a, b, c, d) > 0.0 && orient3(b, a, c, d) < 0.0);
        assert!(in_sphere(TETRAHEDRON, [0.5; 3]) > 0.0);
        assert!(in_sphere(TETRAHEDRON, [1.1; 3]) < 0.0);
    }

    #[test]
    fn degenerate_and_nearly_degenerate_cases_are_exact() {
        assert_eq!(
            in_circle([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]),
            0.0
        );
        assert_eq!(in_sphere(TETRAHEDRON, [1.0; 3]), 0.0);
        // The next representable numbers around a point of the sphere.
        let (below, above) = (1.0_f64.next_down(), 1.0_f64.next_up());
        assert!(in_sphere(TETRAHEDRON, [1.0, 1.0, below]) > 0.0);
        assert!(in_sphere(TETRAHEDRON, [1.0, 1.0, above]) < 0.0);
        // Points on the line y = x, except for the last bit of one coordinate.
        let (a, b) = ([0.1, 0.1], [0.7, 0.7]);
        assert_eq!(orient2(a, b, [0.3, 0.3]), 0.0);
        assert!(orient2(a, b, [0.3, 0.3_f64.next_up()]) > 0.0);
        assert!(orient2(a, b, [0.3, 0.3_f64.next_down()]) < 0.0);
        let (a, b, c) = ([0.1; 3], [0.9, 0.9, 0.2], [0.3, 0.3, 0.7]);
        assert_eq!(orient3(a, b, c, [0.6, 0.6, 0.123]), 0.0);
        let sign = orient3(a, b, c, [0.6, 0.6_f64.next_up(), 0.123]);
        assert!(sign != 0.0 && sign * orient3(a, b, c, [0.6, 0.7, 0.123]) > 0.0);
    }
}
