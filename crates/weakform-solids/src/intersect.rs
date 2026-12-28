//! Intersections of curves and surfaces.

use std::sync::Arc;

use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub, unit};
use weakform_geometry::{Curve, SplineCurve, Surface};

use crate::curves::{Bounds, closest};
use crate::region::{Region, common_direction};

/// Whether a curve runs along a surface.
pub(crate) fn lies_on(curve: &Curve, surface: &Surface, tolerance: f64) -> bool {
    let near = |i: i32| {
        let point = curve.point(f64::from(i) / 8.0);
        surface.signed_distance(point).0.abs() <= 2.0 * tolerance
    };
    // The middle and the ends rule out most curves.
    [4, 0, 8, 1, 7, 2, 6, 3, 5].into_iter().all(near)
}

/// A place where a curve meets a surface.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Piercing {
    pub parameter: f64,
    /// Whether the curve only touches the surface.
    pub touches: bool,
}

/// Finds all places where a curve meets a surface along which it does not run.
pub(crate) fn pierce(curve: &Curve, surface: &Surface, tolerance: f64) -> Vec<Piercing> {
    let speed = match curve {
        Curve::Line { start, end } => distance(*start, *end),
        _ => {
            let speeds = (0..=64).map(|i| norm(curve.evaluate(f64::from(i) / 64.0)[1]));
            1.3 * speeds.fold(0.0, f64::max)
        }
    };
    let gap = |t: f64| surface.signed_distance(curve.point(t)).0;
    let mut found: Vec<Piercing> = Vec::new();
    // The distance from a surface changes at most as fast as the position.
    let mut stack = vec![(0.0, 1.0, gap(0.0), gap(1.0))];
    while let Some((a, b, at_a, at_b)) = stack.pop() {
        let middle = (a + b) / 2.0;
        let at_middle = gap(middle);
        if at_middle.abs() > 0.5 * speed * (b - a) + tolerance {
            continue;
        }
        if b - a > 1.0 / 2048.0 {
            stack.push((middle, b, at_middle, at_b));
            stack.push((a, middle, at_a, at_middle));
            continue;
        }
        for (low, high, at_low, at_high) in
            [(a, middle, at_a, at_middle), (middle, b, at_middle, at_b)]
        {
            if (at_low > 0.0) != (at_high > 0.0) {
                let parameter = root(&gap, [low, high], [at_low, at_high]);
                // The distance from a surface that ends somewhere can jump there.
                if gap(parameter).abs() <= tolerance {
                    found.push(Piercing {
                        parameter,
                        touches: false,
                    });
                }
            }
        }
        // The curve can also cross the surface twice in between.
        let side = if at_middle > 0.0 { 1.0 } else { -1.0 };
        if [at_a, at_b].iter().all(|at| side * at > 0.0) {
            let t = lowest_place(&|t| side * gap(t), [a, b]);
            let at_lowest = gap(t);
            if side * at_lowest < -tolerance {
                for (low, high, values) in [(a, t, [at_a, at_lowest]), (t, b, [at_lowest, at_b])] {
                    let parameter = root(&gap, [low, high], values);
                    if gap(parameter).abs() <= tolerance {
                        found.push(Piercing {
                            parameter,
                            touches: false,
                        });
                    }
                }
                continue;
            }
        }
        // The lowest place can also be close to one of the ends.
        let change = (at_a - at_middle).abs() + (at_b - at_middle).abs();
        if at_a.abs().min(at_b.abs()).min(at_middle.abs()) <= tolerance + change {
            let (parameter, value) = lowest(&gap, [a, b]);
            if value <= tolerance {
                found.push(Piercing {
                    parameter,
                    touches: true,
                });
            }
        }
    }
    for t in [0.0, 1.0] {
        if gap(t).abs() <= tolerance {
            found.push(Piercing {
                parameter: t,
                touches: true,
            });
        }
    }
    // Real crossings come first, since both kinds are found at some places.
    found.sort_by_key(|piercing| piercing.touches);
    let mut places: Vec<Piercing> = Vec::new();
    for piercing in found {
        let point = curve.point(piercing.parameter);
        let is_known =
            |other: &Piercing| distance(curve.point(other.parameter), point) <= 10.0 * tolerance;
        if !places.iter().any(is_known) {
            places.push(piercing);
        }
    }
    places.sort_by(|a, b| a.parameter.total_cmp(&b.parameter));
    // A curve that touches a surface can cross it several times within the tolerance.
    let stays = |a: &Piercing, b: &Piercing| {
        [0.25, 0.5, 0.75].into_iter().all(|part| {
            let t = a.parameter + part * (b.parameter - a.parameter);
            gap(t).abs() <= tolerance
        })
    };
    places.chunk_by(stays).map(contact).collect()
}

/// The place that stands for neighboring ones at the same contact.
fn contact(places: &[Piercing]) -> Piercing {
    let end = places.iter().find(|p| [0.0, 1.0].contains(&p.parameter));
    let crossings: Vec<f64> = places
        .iter()
        .filter(|place| !place.touches)
        .map(|place| place.parameter)
        .collect();
    let count = crossings.len();
    let parameter = match end {
        Some(end) => end.parameter,
        None if count > 0 => (crossings[(count - 1) / 2] + crossings[count / 2]) / 2.0,
        None => places[0].parameter,
    };
    Piercing {
        parameter,
        touches: count.is_multiple_of(2),
    }
}

/// The root of a function between two places at which its signs differ.
fn root(function: &impl Fn(f64) -> f64, [mut a, mut b]: [f64; 2], values: [f64; 2]) -> f64 {
    let [mut at_a, mut at_b] = values;
    for round in 0..80 {
        if at_a == 0.0 || b - a < 1e-16 {
            return a;
        }
        // Halving every third time guarantees progress.
        let next = if round % 3 == 2 {
            (a + b) / 2.0
        } else {
            (a - at_a * (b - a) / (at_b - at_a)).clamp(a, b)
        };
        let value = function(next);
        if value == 0.0 {
            return next;
        }
        if (value > 0.0) == (at_a > 0.0) {
            (a, at_a) = (next, value);
        } else {
            (b, at_b) = (next, value);
        }
    }
    if at_a.abs() < at_b.abs() { a } else { b }
}

/// The place where the magnitude of a function is lowest, with this magnitude.
fn lowest(function: &impl Fn(f64) -> f64, range: [f64; 2]) -> (f64, f64) {
    let place = lowest_place(&|t| function(t).abs(), range);
    (place, function(place).abs())
}

/// The place where a function is lowest, if it has only one such place.
fn lowest_place(function: &impl Fn(f64) -> f64, [mut a, mut b]: [f64; 2]) -> f64 {
    for _ in 0..40 {
        let third = (b - a) / 3.0;
        if function(a + third) < function(b - third) {
            b -= third;
        } else {
            a += third;
        }
    }
    (a + b) / 2.0
}

/// Two surfaces that intersect within a box.
pub(crate) struct Pair<'a> {
    pub surfaces: [&'a Surface; 2],
    pub bounds: Bounds,
    pub tolerance: f64,
}

impl Pair<'_> {
    /// Moves a point to the intersection, within the plane across a direction.
    fn correct(&self, start: Point, along: Option<Point>) -> Option<Point> {
        let mut point = start;
        let size = distance(self.bounds.low, self.bounds.high);
        for _ in 0..30 {
            let [a, b] = self.surfaces.map(|surface| surface.signed_distance(point));
            let across = |normal: Point| match along {
                Some(along) => sub(normal, scale(along, dot(normal, along))),
                None => normal,
            };
            let (p, q) = (across(a.1), across(b.1));
            let (pp, pq, qq) = (dot(p, p), dot(p, q), dot(q, q));
            // Damping matters only where the surfaces are parallel.
            let damping = 1e-12;
            let determinant = (pp + damping) * (qq + damping) - pq * pq;
            let x = -(a.0 * (qq + damping) - b.0 * pq) / determinant;
            let y = -(b.0 * (pp + damping) - a.0 * pq) / determinant;
            let step = add(scale(p, x), scale(q, y));
            if !step.iter().all(|x| x.is_finite()) || norm(step) > size {
                return None;
            }
            point = add(point, step);
            if norm(step) <= 1e-14 * size {
                break;
            }
        }
        let gaps = self
            .surfaces
            .map(|surface| surface.signed_distance(point).0.abs());
        (gaps[0].max(gaps[1]) <= 0.05 * self.tolerance).then_some(point)
    }

    fn direction(&self, point: Point) -> Option<Point> {
        let [a, b] = self
            .surfaces
            .map(|surface| surface.signed_distance(point).1);
        common_direction(a, b)
    }

    /// Follows the intersection from a point on it, in both directions.
    ///
    /// This is a marching method along the cross product of the normals.
    pub fn trace(&self, seed: Point) -> Option<Curve> {
        let start = self.correct(seed, None)?;
        if distance(start, seed) > 10.0 * self.tolerance {
            return None;
        }
        let direction = self.direction(start)?;
        let (mut nodes, is_closed) = self.follow(start, direction);
        if !is_closed {
            let (back, _) = self.follow(start, scale(direction, -1.0));
            let back = back.into_iter().skip(1).rev();
            let back = back.map(|(point, along)| (point, scale(along, -1.0)));
            nodes = back.chain(nodes).collect();
        }
        let points: Vec<Point> = nodes.iter().map(|node| node.0).collect();
        if nodes.len() < 2 || distance(points[0], points[1]) <= self.tolerance && points.len() == 2
        {
            return None;
        }
        let limit = 0.05 * self.tolerance;
        straight(&points, limit)
            .or_else(|| ellipse(&points, limit))
            .or_else(|| spline(&nodes))
    }

    /// Points along the intersection with its direction there, and whether it is closed.
    fn follow(&self, start: Point, direction: Point) -> (Vec<(Point, Point)>, bool) {
        let size = distance(self.bounds.low, self.bounds.high);
        let mut nodes = vec![(start, direction)];
        let mut step = size / 100.0;
        while nodes.len() < 20_000 {
            let (point, along) = nodes[nodes.len() - 1];
            if nodes.len() > 1 && !self.bounds.contains(point) {
                return (nodes, false);
            }
            let next = self.advance(point, along, step);
            let Some((next, next_along)) = next else {
                step /= 2.0;
                if step < 0.01 * self.tolerance {
                    return (nodes, false);
                }
                continue;
            };
            // Whether the start lies on this piece.
            let chord = sub(next, point);
            let part = dot(sub(start, point), chord) / dot(chord, chord);
            let foot = add(point, scale(chord, part));
            if nodes.len() > 2
                && part > 0.0
                && part <= 1.0 + 1e-9
                && distance(foot, start) <= 0.1 * norm(chord)
                && dot(along, direction) > 0.9
            {
                if distance(point, start) < 1e-3 * step && nodes.len() > 3 {
                    nodes.pop();
                }
                nodes.push((start, direction));
                return (nodes, true);
            }
            nodes.push((next, next_along));
            step = (1.5 * step).min(size / 20.0);
        }
        (nodes, false)
    }

    /// One step along the intersection if a cubic curve follows it closely enough.
    fn advance(&self, point: Point, along: Point, step: f64) -> Option<(Point, Point)> {
        let next = self.correct(add(point, scale(along, step)), Some(along))?;
        let chord = unit(sub(next, point))?;
        let next_along = match self.direction(next) {
            Some(direction) if dot(direction, chord) < 0.0 => scale(direction, -1.0),
            Some(direction) => direction,
            // The surfaces are parallel at this point, but not before and after it.
            None => {
                let shift = 1e-3 * step;
                let after = self.correct(add(next, scale(chord, shift)), Some(chord))?;
                unit(sub(after, next))?
            }
        };
        let turn = dot(along, chord).min(dot(chord, next_along));
        if turn < 0.98 {
            return None;
        }
        let length = distance(point, next);
        for t in [0.3, 0.5, 0.7] {
            let guess = hermite([(point, along), (next, next_along)], length, t);
            let exact = self.correct(guess, Some(chord))?;
            if distance(guess, exact) > 0.05 * self.tolerance {
                return None;
            }
        }
        Some((next, next_along))
    }

    /// Points on all parts of the intersection that can be in a region of the first or
    /// the second surface.
    pub fn seeds(&self, regions: [&Region; 2]) -> Vec<Point> {
        if self.surfaces.iter().all(|s| matches!(s, Surface::Plane(_))) {
            // Straight lines always reach the boundaries.
            return Vec::new();
        }
        // It suffices to search one surface, and the simplest one is the fastest.
        let effort = |surface: &Surface| match surface {
            Surface::Plane(_) => 1,
            Surface::Patch(_) => 100,
            _ => 2,
        };
        let first = usize::from(effort(self.surfaces[0]) > effort(self.surfaces[1]));
        let (region, other) = (regions[first], self.surfaces[1 - first]);
        let window = region.window();
        let [low, high] = window.unwrap_or([
            [0.0, -std::f64::consts::FRAC_PI_2],
            [std::f64::consts::TAU, std::f64::consts::FRAC_PI_2],
        ]);
        let place = |position: [f64; 2]| match (&region.surface, window) {
            (Surface::Sphere { frame, radius }, None) => {
                let (sin, cos) = position[0].sin_cos();
                let (height, distance) = position[1].sin_cos();
                frame.global([
                    radius * distance * cos,
                    radius * distance * sin,
                    radius * height,
                ])
            }
            _ => region.point(position),
        };
        const COUNT: usize = 16;
        let size = distance(self.bounds.low, self.bounds.high);
        let mut seeds = Vec::new();
        let cell = [0, 1].map(|i| (high[i] - low[i]) / COUNT as f64);
        let mut stack: Vec<([f64; 2], [f64; 2])> = (0..COUNT * COUNT)
            .map(|k| {
                let index = [k % COUNT, k / COUNT];
                (
                    [0, 1].map(|i| low[i] + (index[i] as f64 + 0.5) * cell[i]),
                    cell.map(|width| 0.5 * width),
                )
            })
            .collect();
        while let Some((center, half)) = stack.pop() {
            let middle = place(center);
            let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
                .map(|s| place([center[0] + s[0] * half[0], center[1] + s[1] * half[1]]));
            let reach = corners.map(|p| distance(p, middle));
            let reach = 1.2 * reach.into_iter().fold(0.0, f64::max);
            let nearest =
                [0, 1, 2].map(|i| middle[i].clamp(self.bounds.low[i], self.bounds.high[i]));
            let at_middle = other.signed_distance(middle).0;
            if at_middle.abs() > reach || distance(nearest, middle) > reach {
                continue;
            }
            let is_other = |&p: &Point| (other.signed_distance(p).0 > 0.0) != (at_middle > 0.0);
            if reach < size / 50.0
                && let Some(&corner) = corners.iter().find(|corner| is_other(corner))
            {
                // A point between both sides, from which the search converges.
                let curve = Curve::Line {
                    start: middle,
                    end: corner,
                };
                let gap = |t: f64| other.signed_distance(curve.point(t)).0;
                let t = root(&gap, [0.0, 1.0], [at_middle, gap(1.0)]);
                if let Some(seed) = self.correct(curve.point(t), None)
                    && distance(seed, middle) < 2.0 * reach
                {
                    seeds.push(seed);
                    continue;
                }
            }
            // Faces can be much larger than the common part of both. Curves smaller than this
            // are lost.
            if reach > size / 600.0 {
                let width = |axis: usize| {
                    let mut end = center;
                    end[axis] += half[axis];
                    distance(place(end), middle)
                };
                let longer = usize::from(width(1) > width(0));
                let mut part = half;
                part[longer] *= 0.5;
                stack.extend([-1.0, 1.0].map(|side| {
                    let mut middle = center;
                    middle[longer] += side * part[longer];
                    (middle, part)
                }));
            }
        }
        seeds
    }
}

/// A point of the cubic curve between two points with given directions.
fn hermite([(p, u), (q, v)]: [(Point, Point); 2], length: f64, t: f64) -> Point {
    let s = 1.0 - t;
    let points = [
        p,
        add(p, scale(u, length / 3.0)),
        sub(q, scale(v, length / 3.0)),
        q,
    ];
    let weights = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let terms = points.into_iter().zip(weights);
    terms.fold([0.0; 3], |sum, (point, weight)| {
        add(sum, scale(point, weight))
    })
}

fn spline(nodes: &[(Point, Point)]) -> Option<Curve> {
    let mut knots = vec![0.0; 4];
    let mut points = vec![nodes[0].0];
    let mut end = 0.0;
    for ends in nodes.windows(2) {
        let [(p, u), (q, v)] = [ends[0], ends[1]];
        let length = distance(p, q);
        points.push(add(p, scale(u, length / 3.0)));
        points.push(sub(q, scale(v, length / 3.0)));
        end += length;
        knots.extend([end; 2]);
    }
    knots.extend([end; 2]);
    points.push(nodes[nodes.len() - 1].0);
    Some(Curve::Spline {
        curve: Arc::new(SplineCurve::new(3, &points, knots, None).ok()?),
        start: 0.0,
        end,
    })
}

/// The straight line through points in a row, if there is one.
fn straight(points: &[Point], limit: f64) -> Option<Curve> {
    let (start, end) = (points[0], points[points.len() - 1]);
    let direction = unit(sub(end, start))?;
    let is_near = |&point: &Point| norm(cross(sub(point, start), direction)) <= limit;
    points
        .iter()
        .all(is_near)
        .then_some(Curve::Line { start, end })
}

/// The part of an ellipse through points in a row, if there is one.
fn ellipse(points: &[Point], limit: f64) -> Option<Curve> {
    if points.len() < 7 {
        return None;
    }
    let count = points.len() as f64;
    let sum = points.iter().fold([0.0; 3], |sum, &p| add(sum, p));
    let origin = scale(sum, 1.0 / count);
    // The points are all in one plane.
    let far = |from: Point| {
        let distances = points.iter().map(|&p| (distance(p, from), p));
        distances.max_by(|a, b| a.0.total_cmp(&b.0))
    };
    let (size, first) = far(origin)?;
    let x = unit(sub(first, origin))?;
    let across = |p: Point| {
        let offset = sub(p, origin);
        sub(offset, scale(x, dot(offset, x)))
    };
    let widest = points.iter().map(|&p| across(p));
    let y = unit(widest.max_by(|&a, &b| norm(a).total_cmp(&norm(b)))?)?;
    let normal = cross(x, y);
    if points
        .iter()
        .any(|&p| dot(sub(p, origin), normal).abs() > limit)
    {
        return None;
    }
    let flat: Vec<[f64; 2]> = points
        .iter()
        .map(|&p| [x, y].map(|axis| dot(sub(p, origin), axis) / size))
        .collect();
    let [a, b, c, d, e] = conic(&flat)?;
    let determinant = 4.0 * a * c - b * b;
    if determinant <= 1e-6 * (a * a + b * b + c * c) {
        return None;
    }
    let center = [
        (b * e - 2.0 * c * d) / determinant,
        (b * d - 2.0 * a * e) / determinant,
    ];
    // The principal axes, and the lengths of the half axes along them.
    let level = 1.0 + a * center[0].powi(2) + b * center[0] * center[1] + c * center[1].powi(2);
    let angle = 0.5 * b.atan2(a - c);
    let axes = [angle, angle + std::f64::consts::FRAC_PI_2].map(|angle| {
        let (sin, cos) = angle.sin_cos();
        let curvature = a * cos * cos + b * cos * sin + c * sin * sin;
        let radius = size * (level / curvature).sqrt();
        scale(add(scale(x, cos), scale(y, sin)), radius)
    });
    if !axes.iter().flatten().all(|x| x.is_finite()) {
        return None;
    }
    let center = add(
        origin,
        add(scale(x, size * center[0]), scale(y, size * center[1])),
    );
    let angle_at = |p: Point| {
        let [cos, sin] = axes.map(|axis| dot(sub(p, center), axis) / dot(axis, axis));
        sin.atan2(cos)
    };
    let start_angle = angle_at(points[0]);
    let mut last = start_angle;
    for &point in &points[1..] {
        let turn = std::f64::consts::TAU;
        let angle = angle_at(point);
        last = angle + ((last - angle) / turn).round() * turn;
    }
    let curve = Curve::Arc {
        center,
        x: axes[0],
        y: axes[1],
        start_angle,
        sweep: last - start_angle,
    };
    let is_near = |&point: &Point| closest(&curve, point).1 <= limit;
    points.iter().all(is_near).then_some(curve)
}

/// Coefficients of `a x² + b x y + c y² + d x + e y = 1` for points on a conic.
fn conic(points: &[[f64; 2]]) -> Option<[f64; 5]> {
    // Orthogonal columns are more precise than normal equations.
    let mut columns: [Vec<f64>; 5] = std::array::from_fn(|i| {
        let term = |&[x, y]: &[f64; 2]| [x * x, x * y, y * y, x, y][i];
        points.iter().map(term).collect()
    });
    let product = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut upper = [[0.0; 5]; 5];
    let mut rest = vec![1.0; points.len()];
    let mut right = [0.0; 5];
    for i in 0..5 {
        let before = product(&columns[i], &columns[i]).sqrt();
        for _ in 0..2 {
            for j in 0..i {
                let (known, others) = columns.split_at_mut(i);
                let part = product(&known[j], &others[0]);
                upper[j][i] += part;
                let pairs = others[0].iter_mut().zip(&known[j]);
                pairs.for_each(|(x, y)| *x -= part * y);
            }
        }
        let length = product(&columns[i], &columns[i]).sqrt();
        if length <= 1e-12 * before || before == 0.0 {
            return None;
        }
        upper[i][i] = length;
        columns[i].iter_mut().for_each(|x| *x /= length);
        right[i] = product(&columns[i], &rest);
        let pairs = rest.iter_mut().zip(&columns[i]);
        pairs.for_each(|(x, y)| *x -= right[i] * y);
    }
    let mut result = [0.0; 5];
    for i in (0..5).rev() {
        let known: f64 = (i + 1..5).map(|j| upper[i][j] * result[j]).sum();
        result[i] = (right[i] - known) / upper[i][i];
    }
    Some(result)
}

#[cfg(test)]
mod tests {
    use weakform_geometry::Frame;

    use super::*;

    #[test]
    fn a_long_line_pierces_a_thin_cylinder_twice() {
        let frame = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let cylinder = Surface::Cylinder { frame, radius: 1.0 };
        // Wherever the cylinder is along the line.
        for i in 0..40 {
            let before = 4000.0 + 0.13 * f64::from(i);
            let line = Curve::Line {
                start: [-before, 0.3, 0.0],
                end: [10000.0 - before, 0.3, 0.0],
            };
            let found = pierce(&line, &cylinder, 1e-6);
            assert_eq!(found.len(), 2, "{i}: {found:?}");
            let half = (1.0_f64 - 0.09).sqrt();
            for (piercing, x) in found.iter().zip([-half, half]) {
                assert!(!piercing.touches);
                let place = line.point(piercing.parameter)[0];
                assert!((place - x).abs() < 1e-6, "{place} instead of {x}");
            }
        }
    }
}
