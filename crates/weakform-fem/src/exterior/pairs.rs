//! Integrals over pairs of panels.

use super::kernel::{Kernel, Values};
use super::panel::{FLUXES, Panel, Place, Shares, TRACES, dot};
use std::f64::consts::PI;

use crate::quadrature::{gauss_points, simplex};

/// Integrals over two panels.
pub(super) trait Sum {
    /// Adds the values for a point on each panel.
    fn add(&mut self, x: &Place, y: &Place);

    /// Adds the values for all pairs of points on both panels.
    fn add_all(&mut self, x: &[Place], y: &[Place]) {
        add_each(self, x, y);
    }
}

fn add_each(sum: &mut (impl Sum + ?Sized), x: &[Place], y: &[Place]) {
    for x in x {
        for y in y {
            sum.add(x, y);
        }
    }
}

/// The part of the operators for two panels: rows belong to the first one.
#[derive(Clone, Copy)]
pub(super) struct Block {
    kernel: Kernel,
    /// Numbers of functions of the trace and of the flux.
    counts: (usize, usize),
    /// The potential of charges on the second panel.
    pub single: [[f64; FLUXES]; FLUXES],
    /// The potential of dipoles there.
    pub double: [[f64; TRACES]; FLUXES],
    /// The flux of dipoles.
    pub steep: [[f64; TRACES]; TRACES],
}

/// Points with their shares and weights on both panels of a pair.
type PairPoint = ([Shares; 2], f64);

/// Points for each distance between panels.
pub(super) struct Rules {
    far: Vec<(Shares, f64)>,
    near: Vec<(Shares, f64)>,
    /// For pairs with some number of common corners.
    touching: [Vec<PairPoint>; 4],
}

/// Points on lines whose number suits the neighborhood of a logarithm.
const LINE_POINTS: usize = 12;
/// Points in each of four directions for triangles that touch.
const TRIANGLE_POINTS: usize = 5;
/// Panels farther away than this, compared to their size, need fewer points.
const FAR: f64 = 2.5;
/// Closer panels are divided.
const NEAR: f64 = 0.6;
/// A panel is divided this many times at most, for those that nearly touch.
const DEEPEST: usize = 12;

impl Rules {
    pub fn new(is_line: bool) -> Self {
        let rule = |degree: usize| -> Vec<(Shares, f64)> {
            if is_line {
                let points = gauss_points(degree / 2 + 1).into_iter();
                points.map(|(s, w)| ([1.0 - s, s, 0.0], w)).collect()
            } else {
                let points = simplex(2, degree).into_iter();
                points
                    .map(|([x, y, _], w)| ([1.0 - x - y, x, y], w))
                    .collect()
            }
        };
        Rules {
            far: rule(if is_line { 6 } else { 5 }),
            near: rule(if is_line { 12 } else { 8 }),
            touching: if is_line {
                [Vec::new(), line_corner(), line_same(), Vec::new()]
            } else {
                [
                    Vec::new(),
                    triangle_corner(),
                    triangle_edge(),
                    triangle_same(),
                ]
            },
        }
    }

    /// Points for panels that are not close to others.
    pub fn places(&self, panel: &Panel) -> Vec<Place> {
        let points = self.far.iter();
        points
            .map(|&(shares, weight)| panel.place(shares, weight))
            .collect()
    }

    /// Points for integrals over a panel alone.
    pub fn own(&self, panel: &Panel) -> Vec<Place> {
        let points = self.near.iter();
        points
            .map(|&(shares, weight)| panel.place(shares, weight))
            .collect()
    }

    /// Points for integrals over a panel seen from a position, more of them close to it. Fails
    /// at the panel itself.
    pub fn around(&self, panel: &Panel, position: [f64; 3]) -> Option<Vec<Place>> {
        let mut places = Vec::new();
        let mut parts = vec![(whole(panel.is_line()), 0)];
        while let Some((part, depth)) = parts.pop() {
            let (distance, size) = Ball::of_part(panel, part).distance(position);
            if distance > NEAR * size {
                let points = if distance > FAR * size {
                    &self.far
                } else {
                    &self.near
                };
                let share = share_of(panel.is_line(), part);
                let points = points.iter();
                places.extend(
                    points.map(|&(shares, weight)| panel.place(mix(part, shares), weight * share)),
                );
            } else if depth == DEEPEST {
                return None;
            } else {
                let halves = halves(panel.is_line(), part).into_iter();
                parts.extend(halves.map(|part| (part, depth + 1)));
            }
        }
        Some(places)
    }

    /// Integrates over a pair, given the points of both panels for a large distance.
    pub fn integrate(
        &self,
        [x, y]: [(&Panel, &[Place]); 2],
        [center_x, center_y]: [&Ball; 2],
        block: &mut impl Sum,
    ) {
        let gap = center_x.gap(center_y);
        if gap > FAR {
            block.add_all(x.1, y.1);
            return;
        }
        let (x, y) = (x.0, y.0);
        let common = x.corners.iter().filter(|c| y.corners.contains(c)).count();
        if common == 0 {
            let whole = whole(x.is_line());
            self.divide([(x, whole), (y, whole)], 0, block);
            return;
        }
        // Common corners come first, in the same order.
        let order = |own: &Panel, other: &Panel| -> [usize; 3] {
            let count = own.corners.len();
            let mut order: Vec<usize> = (0..count).collect();
            order.sort_by_key(|&i| match other.corners.contains(&own.corners[i]) {
                true => own.corners[i],
                false => usize::MAX,
            });
            order.push(2);
            [order[0], order[1], order[2]]
        };
        let orders = [order(x, y), order(y, x)];
        let place = |panel: &Panel, order: [usize; 3], shares: Shares| {
            let mut own = [0.0; 3];
            for (i, share) in order.into_iter().zip(shares) {
                own[i] = share;
            }
            panel.place(own, 1.0)
        };
        for &([first, second], weight) in &self.touching[common] {
            let mut first = place(x, orders[0], first);
            first.weight *= weight;
            block.add(&first, &place(y, orders[1], second));
        }
    }

    /// Integrates over parts of panels that do not touch.
    fn divide(&self, parts: [(&Panel, [Shares; 3]); 2], depth: usize, block: &mut impl Sum) {
        let balls = parts.map(|(panel, part)| Ball::of_part(panel, part));
        let gap = balls[0].gap(&balls[1]);
        if gap > NEAR || depth == DEEPEST {
            let points = if gap > FAR { &self.far } else { &self.near };
            let [x, y] = parts.map(|(panel, part)| -> Vec<Place> {
                let size = share_of(panel.is_line(), part);
                let points = points.iter();
                points
                    .map(|&(shares, weight)| panel.place(mix(part, shares), weight * size))
                    .collect()
            });
            block.add_all(&x, &y);
            return;
        }
        let larger = usize::from(balls[1].radius > balls[0].radius);
        let (panel, part) = parts[larger];
        for part in halves(panel.is_line(), part) {
            let mut parts = parts;
            parts[larger] = (panel, part);
            self.divide(parts, depth + 1, block);
        }
    }
}

impl Block {
    /// For pairs of panels like the given one.
    pub fn new(kernel: Kernel, panel: &Panel) -> Self {
        Block {
            kernel,
            counts: (panel.unknowns.len(), panel.flux_count()),
            single: [[0.0; FLUXES]; FLUXES],
            double: [[0.0; TRACES]; FLUXES],
            steep: [[0.0; TRACES]; TRACES],
        }
    }
}

impl Sum for Block {
    fn add_all(&mut self, x: &[Place], y: &[Place]) {
        match (self.kernel, y.len()) {
            (Kernel::Space, ..=8) => self.add_points(x, &Points::<8>::new(y)),
            (Kernel::Space, ..=16) => self.add_points(x, &Points::<16>::new(y)),
            _ => add_each(self, x, y),
        }
    }

    fn add(&mut self, x: &Place, y: &Place) {
        let (kernel, (traces, fluxes)) = (self.kernel, self.counts);
        let values = kernel.at(x, y);
        let weight = x.weight * y.weight * kernel.weight(x, y);
        let (single, double) = (weight * values.potential, weight * values.dipole);
        for i in 0..fluxes {
            let factor = single * x.fluxes[i];
            for (sum, value) in self.single[i].iter_mut().zip(&y.fluxes) {
                *sum += factor * value;
            }
            let factor = double * x.fluxes[i];
            for (sum, value) in self.double[i].iter_mut().zip(&y.traces) {
                *sum += factor * value;
            }
        }
        if kernel == Kernel::Current {
            self.add_swirl(weight, &values, [x, y], traces);
            return;
        }
        let mutual = weight * values.mutual;
        for i in 0..traces {
            let curl = x.curls[i].map(|value| mutual * value);
            for (sum, other) in self.steep[i].iter_mut().zip(&y.curls).take(traces) {
                *sum += dot(curl, *other);
            }
        }
    }
}

/// The points of a panel, with one array for each quantity. The last ones may have no weight.
struct Points<const POINTS: usize> {
    weight: [f64; POINTS],
    point: [[f64; POINTS]; 3],
    normal: [[f64; POINTS]; 3],
    fluxes: [[f64; POINTS]; FLUXES],
    traces: [[f64; POINTS]; TRACES],
    curls: [[[f64; POINTS]; 3]; TRACES],
}

impl<const POINTS: usize> Points<POINTS> {
    fn new(places: &[Place]) -> Self {
        /// Points without a weight must not meet others.
        const FAR_AWAY: f64 = 1e100;
        let mut all = Points {
            weight: [0.0; POINTS],
            point: [[FAR_AWAY; POINTS]; 3],
            normal: [[0.0; POINTS]; 3],
            fluxes: [[0.0; POINTS]; FLUXES],
            traces: [[0.0; POINTS]; TRACES],
            curls: [[[0.0; POINTS]; 3]; TRACES],
        };
        for (i, place) in places.iter().enumerate() {
            all.weight[i] = place.weight;
            for axis in 0..3 {
                all.point[axis][i] = place.point[axis];
                all.normal[axis][i] = place.normal[axis];
                for (all, own) in all.curls.iter_mut().zip(&place.curls) {
                    all[axis][i] = own[axis];
                }
            }
            for (all, own) in all.fluxes.iter_mut().zip(place.fluxes) {
                all[i] = own;
            }
            for (all, own) in all.traces.iter_mut().zip(place.traces) {
                all[i] = own;
            }
        }
        all
    }
}

fn product<const POINTS: usize>(a: &[f64; POINTS], b: &[f64; POINTS]) -> f64 {
    // Four sums at a time, which the compiler turns into vectors
    let mut sums = [0.0; 4];
    for (a, b) in a.as_chunks::<4>().0.iter().zip(b.as_chunks::<4>().0) {
        for (sum, (a, b)) in sums.iter_mut().zip(a.iter().zip(b)) {
            *sum += a * b;
        }
    }
    sums[0] + sums[1] + sums[2] + sums[3]
}

impl Block {
    /// Adds pairs of points in space. The functions depend on one point and the kernel on both,
    /// so that the sums over one panel are the same for all functions on the other one.
    fn add_points<const POINTS: usize>(&mut self, x: &[Place], y: &Points<POINTS>) {
        let (traces, fluxes) = self.counts;
        let mut single = [[0.0; POINTS]; FLUXES];
        let mut double = [[0.0; POINTS]; FLUXES];
        let mut steep = [[[0.0; POINTS]; 3]; TRACES];
        for x in x {
            let mut potential = [0.0; POINTS];
            let mut dipole = [0.0; POINTS];
            for j in 0..POINTS {
                let way = [0, 1, 2].map(|axis| x.point[axis] - y.point[axis][j]);
                let square = way[0] * way[0] + way[1] * way[1] + way[2] * way[2];
                let along =
                    way[0] * y.normal[0][j] + way[1] * y.normal[1][j] + way[2] * y.normal[2][j];
                let value = x.weight * y.weight[j] / (4.0 * PI * square.sqrt());
                potential[j] = value;
                dipole[j] = value * along / square;
            }
            for i in 0..fluxes {
                for j in 0..POINTS {
                    single[i][j] += x.fluxes[i] * potential[j];
                    double[i][j] += x.fluxes[i] * dipole[j];
                }
            }
            for i in 0..traces {
                for axis in 0..3 {
                    let factor = x.curls[i][axis];
                    for j in 0..POINTS {
                        steep[i][axis][j] += factor * potential[j];
                    }
                }
            }
        }
        for i in 0..fluxes {
            for j in 0..fluxes {
                self.single[i][j] += product(&single[i], &y.fluxes[j]);
            }
            for j in 0..traces {
                self.double[i][j] += product(&double[i], &y.traces[j]);
            }
        }
        for i in 0..traces {
            for j in 0..traces {
                self.steep[i][j] += (0..3)
                    .map(|axis| product(&steep[i][axis], &y.curls[j][axis]))
                    .sum::<f64>();
            }
        }
    }

    /// The flux of dipoles for a vector around the axis. The curl of its part along a fixed
    /// direction has a component around the axis and one along the surface.
    fn add_swirl(&mut self, weight: f64, values: &Values, places: [&Place; 2], traces: usize) {
        let [cosine, sine] = values.squares.map(|value| weight * value);
        let mutual = weight * values.mutual;
        // Along the surface, with both of its components, for a potential of one
        let [first, second] = places.map(|place| {
            let [across, along, _] = place.normal;
            [along, -across].map(|value| value / place.point[0])
        });
        let parts = [
            cosine * first[0] * second[0] + mutual * first[1] * second[1],
            sine * second[0],
            sine * first[0],
        ];
        let [x, y] = places;
        for i in 0..traces {
            let (value, slope) = (x.traces[i], -x.curls[i][2]);
            for j in 0..traces {
                let (other, other_slope) = (y.traces[j], -y.curls[j][2]);
                self.steep[i][j] += slope * (cosine * other_slope + parts[1] * other)
                    + value * (parts[0] * other + parts[2] * other_slope);
            }
        }
    }
}

/// A ball around a panel.
#[derive(Clone, Debug)]
pub(super) struct Ball {
    center: [f64; 3],
    radius: f64,
}

impl Ball {
    pub fn new(panel: &Panel) -> Self {
        Ball::of_part(panel, whole(panel.is_line()))
    }

    fn of_part(panel: &Panel, part: [Shares; 3]) -> Self {
        let count = panel.corners.len();
        let center = panel.point(mix(part, [1.0 / count as f64; 3]));
        // Middles of edges matter if they are bent.
        let mut points: Vec<Shares> = part[..count].to_vec();
        if panel.nodes.len() > count {
            for i in 0..count {
                points.push(half(part[i], part[(i + 1) % count]));
            }
        }
        let distance = |shares: Shares| {
            let point = panel.point(shares);
            let way = std::array::from_fn(|i| point[i] - center[i]);
            dot(way, way).sqrt()
        };
        Ball {
            center,
            radius: points.into_iter().map(distance).fold(0.0, f64::max),
        }
    }

    /// The distance of a point from the ball, and the diameter of the ball.
    pub fn distance(&self, point: [f64; 3]) -> (f64, f64) {
        let way = std::array::from_fn(|i| self.center[i] - point[i]);
        (dot(way, way).sqrt() - self.radius, 2.0 * self.radius)
    }

    /// The distance between balls compared to the diameter of the larger one.
    fn gap(&self, other: &Ball) -> f64 {
        let way = std::array::from_fn(|i| self.center[i] - other.center[i]);
        let distance = dot(way, way).sqrt() - self.radius - other.radius;
        distance / (2.0 * self.radius.max(other.radius))
    }
}

fn whole(is_line: bool) -> [Shares; 3] {
    let mut corners = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    if is_line {
        corners[2] = [0.0; 3];
    }
    corners
}

fn mix(part: [Shares; 3], shares: Shares) -> Shares {
    std::array::from_fn(|i| (0..3).map(|corner| shares[corner] * part[corner][i]).sum())
}

fn half(a: Shares, b: Shares) -> Shares {
    std::array::from_fn(|i| (a[i] + b[i]) / 2.0)
}

/// The size of a part compared to the whole panel.
fn share_of(is_line: bool, [a, b, c]: [Shares; 3]) -> f64 {
    if is_line {
        return (b[1] - a[1]).abs();
    }
    let ways = [b, c].map(|other| [other[1] - a[1], other[2] - a[2]]);
    (ways[0][0] * ways[1][1] - ways[0][1] * ways[1][0]).abs()
}

fn halves(is_line: bool, [a, b, c]: [Shares; 3]) -> Vec<[Shares; 3]> {
    let ab = half(a, b);
    if is_line {
        return vec![[a, ab, c], [ab, b, c]];
    }
    let (bc, ca) = (half(b, c), half(c, a));
    vec![[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
}

/// Gauss points that move towards zero, where the integrand has a logarithm. The new variable
/// is a power of the old one.
fn graded(count: usize) -> impl Iterator<Item = (f64, f64)> {
    const POWER: i32 = 5;
    let points = gauss_points(count).into_iter();
    points.map(|(t, weight)| {
        let factor = f64::from(POWER) * t.powi(POWER - 1);
        (t.powi(POWER), weight * factor)
    })
}

/// A line with itself. The integrand depends on the distance along it most of all.
fn line_same() -> Vec<PairPoint> {
    let mut points = Vec::new();
    for (distance, first) in graded(LINE_POINTS) {
        for (t, second) in gauss_points(LINE_POINTS) {
            let (s, weight) = (t * (1.0 - distance), first * second * (1.0 - distance));
            let ends = [s, s + distance].map(|s| [1.0 - s, s, 0.0]);
            points.push((ends, weight));
            points.push(([ends[1], ends[0]], weight));
        }
    }
    points
}

/// Lines that begin at the same point.
fn line_corner() -> Vec<PairPoint> {
    let mut points = Vec::new();
    for (size, first) in graded(LINE_POINTS) {
        for (share, second) in gauss_points(LINE_POINTS) {
            let ends = [size, size * share].map(|s| [1.0 - s, s, 0.0]);
            let weight = first * second * size;
            points.push((ends, weight));
            points.push(([ends[1], ends[0]], weight));
        }
    }
    points
}

/// Points in four directions, such that nothing is singular in them.
fn four(transform: impl Fn([f64; 4]) -> Vec<([[f64; 2]; 2], f64)>) -> Vec<PairPoint> {
    let points = gauss_points(TRIANGLE_POINTS);
    let shares = |[x, y]: [f64; 2]| [1.0 - x, x - y, y];
    let mut all = Vec::new();
    for &(size, a) in &points {
        for &(first, b) in &points {
            for &(second, c) in &points {
                for &(third, d) in &points {
                    let weight = a * b * c * d * size.powi(3);
                    for (pair, factor) in transform([size, first, second, third]) {
                        let pair = pair.map(|point| shares(point.map(|x| size * x)));
                        all.push((pair, weight * factor));
                    }
                }
            }
        }
    }
    all
}

fn triangle_same() -> Vec<PairPoint> {
    four(|[_, a, b, c]| {
        let factor = a * a * b;
        let pairs = [
            [[1.0, 1.0 - a + a * b], [1.0 - a * b * c, 1.0 - a]],
            [[1.0, a * (1.0 - b + b * c)], [1.0 - a * b, a * (1.0 - b)]],
            [[1.0 - a * b * c, a * (1.0 - b * c)], [1.0, a * (1.0 - b)]],
        ];
        let both = pairs.into_iter().flat_map(|[x, y]| [[x, y], [y, x]]);
        both.map(|pair| (pair, factor)).collect()
    })
}

fn triangle_edge() -> Vec<PairPoint> {
    four(|[_, a, b, c]| {
        let (square, less) = (a * a, a * a * b);
        vec![
            ([[1.0, a * c], [1.0 - a * b, a * (1.0 - b)]], square),
            ([[1.0, a], [1.0 - a * b * c, a * b * (1.0 - c)]], less),
            ([[1.0 - a * b, a * (1.0 - b)], [1.0, a * b * c]], less),
            ([[1.0 - a * b * c, a * b * (1.0 - c)], [1.0, a]], less),
            ([[1.0 - a * b * c, a * (1.0 - b * c)], [1.0, a * b]], less),
        ]
    })
}

fn triangle_corner() -> Vec<PairPoint> {
    four(|[_, a, b, c]| {
        let (x, y) = ([1.0, a], [b, b * c]);
        vec![([x, y], b), ([y, x], b)]
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// All rules for pairs that touch are exact for polynomials.
    #[test]
    fn pairs_of_panels_are_covered() {
        // The integral of a product of shares over a triangle, relative to twice its area
        let triangle = |[i, j, k]: [i32; 3]| {
            let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
            factorial(i) * factorial(j) * factorial(k) / factorial(i + j + k + 2)
        };
        let line = |[i, j, _]: [i32; 3]| {
            let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
            factorial(i) * factorial(j) / factorial(i + j + 1)
        };
        for is_line in [true, false] {
            let exact = |powers| match is_line {
                true => line(powers),
                false => triangle(powers),
            };
            for rule in &Rules::new(is_line).touching {
                if rule.is_empty() {
                    continue;
                }
                for (first, second) in [
                    ([0, 0, 0], [0, 0, 0]),
                    ([1, 0, 0], [0, 2, 0]),
                    ([0, 1, 0], [1, 1, 0]),
                    ([2, 0, 0], [0, 1, 0]),
                    ([0, 1, 1], [1, 0, 1]),
                    ([0, 0, 2], [0, 1, 0]),
                ] {
                    if is_line && first[2] + second[2] > 0 {
                        continue;
                    }
                    let value = |shares: Shares, powers: [i32; 3]| -> f64 {
                        let pairs = shares.iter().zip(powers);
                        pairs.map(|(x, power)| x.powi(power)).product()
                    };
                    let sum: f64 = rule
                        .iter()
                        .map(|([x, y], weight)| weight * value(*x, first) * value(*y, second))
                        .sum();
                    let expected = exact(first) * exact(second);
                    assert!(
                        (sum - expected).abs() < 1e-9,
                        "{is_line} {first:?} {second:?}: {sum} {expected}"
                    );
                }
            }
        }
    }
}
