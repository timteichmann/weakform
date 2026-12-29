//! Pieces of a surface with the functions that live on them.

use weakform_mesh::Point;

/// Largest number of functions of the trace, and of the flux.
pub(super) const TRACES: usize = 6;
pub(super) const FLUXES: usize = 3;

/// A line or a triangle, which may be bent, with continuous functions of degree one or two
/// for the trace and discontinuous ones of one degree less for the flux.
#[derive(Clone, Debug)]
pub(super) struct Panel {
    /// Numbers of the corners. Panels that touch share them.
    pub corners: Vec<usize>,
    /// The corners, and then the middles of the edges if the panel is bent: that between the
    /// first two corners, for triangles followed by those opposite of the first and of the
    /// second corner.
    pub nodes: Vec<Point>,
    /// The unknown of each function of the trace, in the same order.
    pub unknowns: Vec<usize>,
    /// 1 or -1, so that the normal points to the outside.
    pub side: f64,
    /// Factor of all functions, for images.
    pub sign: f64,
    /// Whether the integral of a function of the flux does not depend on the shape of the
    /// panel, as for the flux of a curl. The function is divided by the size then.
    pub has_forms: bool,
}

/// A point on a panel.
#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    pub point: Point,
    /// Towards the outside.
    pub normal: Point,
    /// Its share in integrals.
    pub weight: f64,
    pub traces: [f64; TRACES],
    /// The normal times the gradient of each function of the trace.
    pub curls: [Point; TRACES],
    pub fluxes: [f64; FLUXES],
    pub shares: Shares,
}

pub(super) fn cross(a: Point, b: Point) -> Point {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i] * b[j] - a[j] * b[i])
}

pub(super) fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Shares of the corners in a point. The last one is not used on lines.
pub(super) type Shares = [f64; 3];

/// Values and derivatives of the functions of a degree. On lines, the derivative is that by the
/// share of the second corner; on triangles, those by the shares of the second and third one.
fn functions(is_line: bool, count: usize, [a, b, c]: Shares) -> [[f64; TRACES]; 3] {
    let mut all = [[0.0; TRACES]; 3];
    let [values, first, second] = &mut all;
    match (is_line, count) {
        (true, 2) => {
            values[..2].copy_from_slice(&[a, b]);
            first[..2].copy_from_slice(&[-1.0, 1.0]);
        }
        (true, _) => {
            values[..3].copy_from_slice(&[a * (2.0 * a - 1.0), b * (2.0 * b - 1.0), 4.0 * a * b]);
            first[..3].copy_from_slice(&[1.0 - 4.0 * a, 4.0 * b - 1.0, 4.0 * (a - b)]);
        }
        (false, 3) => {
            values[..3].copy_from_slice(&[a, b, c]);
            first[..3].copy_from_slice(&[-1.0, 1.0, 0.0]);
            second[..3].copy_from_slice(&[-1.0, 0.0, 1.0]);
        }
        (false, _) => {
            let corner = |x: f64| x * (2.0 * x - 1.0);
            *values = [
                corner(a),
                corner(b),
                corner(c),
                4.0 * a * b,
                4.0 * b * c,
                4.0 * c * a,
            ];
            let slope = |x: f64| 4.0 * x - 1.0;
            *first = [-slope(a), slope(b), 0.0, 4.0 * (a - b), 4.0 * c, -4.0 * c];
            *second = [-slope(a), 0.0, slope(c), -4.0 * b, 4.0 * b, 4.0 * (a - c)];
        }
    }
    all
}

impl Panel {
    pub fn is_line(&self) -> bool {
        self.corners.len() == 2
    }

    /// Number of functions of the flux.
    pub fn flux_count(&self) -> usize {
        match (self.unknowns.len() > self.corners.len(), self.is_line()) {
            (false, _) => 1,
            (true, true) => 2,
            (true, false) => 3,
        }
    }

    /// The constant and the slopes along all axes of a function that has given values for the
    /// functions of the flux.
    pub fn linear(&self, values: &[f64]) -> Vec<f64> {
        let axes = self.corners.len();
        let mut result = vec![0.0; 1 + axes];
        let [first, .., _] = values else {
            result[0] = values[0];
            return result;
        };
        let start = self.nodes[0];
        let ways: Vec<Point> = (1..axes)
            .map(|i| std::array::from_fn(|axis| self.nodes[i][axis] - start[axis]))
            .collect();
        let rises: Vec<f64> = values[1..].iter().map(|value| value - first).collect();
        let slope = match ways.as_slice() {
            [way] => way.map(|x| x * rises[0] / dot(*way, *way)),
            _ => {
                let (a, b) = (ways[0], ways[1]);
                let normal = cross(a, b);
                let (first, second) = (cross(b, normal), cross(normal, a));
                let size = dot(normal, normal);
                std::array::from_fn(|i| (rises[0] * first[i] + rises[1] * second[i]) / size)
            }
        };
        result[0] = first - dot(slope, start);
        result[1..].copy_from_slice(&slope[..axes]);
        result
    }

    pub fn point(&self, shares: Shares) -> Point {
        let [values, ..] = functions(self.is_line(), self.nodes.len(), shares);
        let mut point = [0.0; 3];
        for (node, value) in self.nodes.iter().zip(values) {
            for (sum, x) in point.iter_mut().zip(node) {
                *sum += value * x;
            }
        }
        point
    }

    /// The derivatives of the position by the shares of the second and of the third corner of
    /// a triangle.
    pub fn tangents(&self, shares: Shares) -> [Point; 2] {
        let [_, first, second] = functions(false, self.nodes.len(), shares);
        [first, second].map(|slopes| {
            std::array::from_fn(|axis| {
                let parts = self.nodes.iter().zip(slopes);
                parts.map(|(node, slope)| slope * node[axis]).sum()
            })
        })
    }

    /// The point with some shares of the corners. The weight is that for the reference panel.
    pub fn place(&self, shares: Shares, weight: f64) -> Place {
        let is_line = self.is_line();
        let shape = functions(is_line, self.nodes.len(), shares);
        let mut sums = [[0.0; 3]; 3];
        for (i, node) in self.nodes.iter().enumerate() {
            for (sum, values) in sums.iter_mut().zip(&shape) {
                for (sum, x) in sum.iter_mut().zip(node) {
                    *sum += values[i] * x;
                }
            }
        }
        let [point, first, second] = sums;
        // The perpendicular to a line in its plane
        let second = if is_line { [0.0, 0.0, 1.0] } else { second };
        let normal = cross(first, second);
        let size = dot(normal, normal).sqrt();
        let [values, by_first, by_second] = functions(is_line, self.unknowns.len(), shares);
        let factor = self.sign * self.side / size;
        let mut curls = [[0.0; 3]; TRACES];
        for (i, curl) in curls.iter_mut().enumerate().take(self.unknowns.len()) {
            *curl = std::array::from_fn(|axis| {
                factor * (by_first[i] * second[axis] - by_second[i] * first[axis])
            });
        }
        let fluxes = match self.flux_count() {
            1 => [1.0, 0.0, 0.0],
            2 => [shares[0], shares[1], 0.0],
            _ => shares,
        };
        let flux_factor = if self.has_forms {
            self.sign / size
        } else {
            self.sign
        };
        Place {
            point,
            normal: normal.map(|x| x * self.side / size),
            weight: weight * size,
            traces: values.map(|value| value * self.sign),
            curls,
            fluxes: fluxes.map(|value| value * flux_factor),
            shares,
        }
    }
}
