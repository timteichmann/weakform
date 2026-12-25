//! Searches along curves.

use std::f64::consts::FRAC_PI_2;

use weakform_geometry::Curve;
use weakform_geometry::vector::{Point, distance, dot, sub, unit};

/// Number of straight pieces that stand for a curve in rough searches.
const PIECES: usize = 32;

pub(crate) fn parameters(curve: &Curve) -> impl Iterator<Item = f64> + Clone + use<> {
    let count = match curve {
        Curve::Line { .. } => 1,
        _ => PIECES,
    };
    (0..=count).map(move |i| i as f64 / count as f64)
}

pub(crate) fn samples(curve: &Curve) -> Vec<Point> {
    parameters(curve).map(|t| curve.point(t)).collect()
}

/// Follows a curve to the place next to a parameter that is closest to a point.
fn refine(curve: &Curve, point: Point, start: f64) -> (f64, f64) {
    let gap = |t: f64| distance(curve.point(t), point);
    let mut best = (start, gap(start));
    for _ in 0..30 {
        let [position, slope, _] = curve.evaluate(best.0);
        let step = dot(sub(point, position), slope) / dot(slope, slope);
        let mut factor = 1.0;
        let next = loop {
            let t = (best.0 + factor * step).clamp(0.0, 1.0);
            let next = (t, gap(t));
            if next.1 < best.1 || factor < 1e-3 {
                break next;
            }
            factor *= 0.5;
        };
        if next.1 >= best.1 {
            break;
        }
        best = next;
    }
    best
}

/// The places of a curve that are closer to a point than those next to them.
///
/// Those that are certainly further away than `limit` allows for the lowest distance so far are
/// left out.
fn nearest(curve: &Curve, point: Point, limit: impl Fn(f64) -> f64) -> Vec<(f64, f64)> {
    let places: Vec<(f64, Point)> = parameters(curve).map(|t| (t, curve.point(t))).collect();
    let gaps: Vec<f64> = places.iter().map(|&(_, p)| distance(p, point)).collect();
    let mut starts: Vec<(f64, f64, f64)> = Vec::new();
    for (index, &gap) in gaps.iter().enumerate() {
        let neighbors = [index.wrapping_sub(1), index + 1];
        if neighbors
            .iter()
            .any(|&i| gaps.get(i).is_some_and(|&other| other < gap))
        {
            continue;
        }
        let lengths = neighbors.map(|i| {
            let other = places.get(i);
            other.map_or(0.0, |other| distance(other.1, places[index].1))
        });
        // The curve between two places can be longer than the straight line.
        let reach = 1.5 * lengths[0].max(lengths[1]);
        starts.push((places[index].0, gap, gap - reach));
    }
    starts.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut lowest = f64::INFINITY;
    let mut found = Vec::new();
    for (start, _, bound) in starts {
        if bound <= limit(lowest) {
            let place = refine(curve, point, start);
            lowest = lowest.min(place.1);
            found.push(place);
        }
    }
    found
}

/// The parameters at which a curve passes a point. There can be several.
pub(crate) fn passages(curve: &Curve, point: Point, tolerance: f64) -> Vec<f64> {
    let mut found: Vec<f64> = Vec::new();
    for (t, gap) in nearest(curve, point, |_| tolerance) {
        if gap <= tolerance && found.iter().all(|other| (other - t).abs() > 1e-3) {
            found.push(t);
        }
    }
    found
}

/// The parameter of the closest point of a curve, with its distance.
pub(crate) fn closest(curve: &Curve, point: Point) -> (f64, f64) {
    let places = nearest(curve, point, |lowest| lowest).into_iter();
    places
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .expect("there are always samples")
}

/// A box that contains some points.
#[derive(Clone, Copy)]
pub(crate) struct Bounds {
    pub low: Point,
    pub high: Point,
}

impl Bounds {
    pub fn new<'a>(points: impl Iterator<Item = &'a Point> + Clone, margin: f64) -> Self {
        let fold = |start: f64, choose: fn(f64, f64) -> f64, margin: f64| {
            std::array::from_fn(|i| points.clone().map(|p| p[i]).fold(start, choose) + margin)
        };
        Bounds {
            low: fold(f64::INFINITY, f64::min, -margin),
            high: fold(f64::NEG_INFINITY, f64::max, margin),
        }
    }

    pub fn of_curve(curve: &Curve, margin: f64) -> Self {
        let points = samples(curve);
        let steps = points.windows(2).map(|p| distance(p[0], p[1]));
        // Pieces that turn by half a circle extend beyond their ends by half their distance.
        let bulge = match curve {
            Curve::Line { .. } => 0.0,
            _ => 0.5 * steps.fold(0.0, f64::max),
        };
        Bounds::new(points.iter(), margin + bulge)
    }

    pub fn overlaps(&self, other: &Bounds) -> bool {
        (0..3).all(|i| self.low[i] <= other.high[i] && other.low[i] <= self.high[i])
    }

    pub fn contains(&self, point: Point) -> bool {
        (0..3).all(|i| self.low[i] <= point[i] && point[i] <= self.high[i])
    }
}

/// Parameters of the points where two curves cross or touch in a single point.
pub(crate) fn crossings(a: &Curve, b: &Curve, tolerance: f64) -> Vec<[f64; 2]> {
    let gap = |s: f64, t: f64| distance(a.point(s), b.point(t));
    let pieces = |curve: &Curve| -> Vec<(f64, f64, Bounds)> {
        let ends: Vec<f64> = parameters(curve).collect();
        ends.windows(2)
            .map(|t| {
                let points = [curve.point(t[0]), curve.point(t[1])];
                let margin = match curve {
                    Curve::Line { .. } => tolerance,
                    _ => tolerance + 0.5 * distance(points[0], points[1]),
                };
                (t[0], t[1], Bounds::new(points.iter(), margin))
            })
            .collect()
    };
    let (first, second) = (pieces(a), pieces(b));
    let mut found: Vec<[f64; 2]> = Vec::new();
    for (s0, s1, box_a) in &first {
        for (t0, t1, box_b) in &second {
            if !box_a.overlaps(box_b) {
                continue;
            }
            let (mut s, mut t) = ((s0 + s1) / 2.0, (t0 + t1) / 2.0);
            for _ in 0..30 {
                let ([p, u, _], [q, v, _]) = (a.evaluate(s), b.evaluate(t));
                let offset = sub(q, p);
                let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
                let (fu, fv) = (dot(offset, u), dot(offset, v));
                // A slight damping copes with parallel curves.
                let determinant = uu * vv * (1.0 + 1e-9) - uv * uv;
                let step = [
                    (fu * vv - fv * uv) / determinant,
                    (fu * uv - fv * uu) / determinant,
                ];
                let next = [
                    (s + step[0].clamp(-0.1, 0.1)).clamp(0.0, 1.0),
                    (t + step[1].clamp(-0.1, 0.1)).clamp(0.0, 1.0),
                ];
                let change = (next[0] - s).abs() + (next[1] - t).abs();
                [s, t] = next;
                if change < 1e-14 {
                    break;
                }
            }
            if gap(s, t) > tolerance {
                continue;
            }
            // Where curves run along each other, their ends matter instead.
            let leaves = [-0.02, 0.02].iter().any(|shift| {
                let nearby = a.point((s + shift).clamp(0.0, 1.0));
                closest(b, nearby).1 > tolerance
            });
            let is_new =
                |&[other, _]: &[f64; 2]| distance(a.point(other), a.point(s)) > 10.0 * tolerance;
            if leaves && found.iter().all(is_new) {
                found.push([s, t]);
            }
        }
    }
    // Around a contact, curves stay close to each other for a while. Its middle counts.
    let away = |s: f64| closest(b, a.point(s)).1;
    let mut found: Vec<([f64; 2], f64)> = found.into_iter().map(|p| (p, away(p[0]))).collect();
    found.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut result: Vec<[f64; 2]> = Vec::new();
    for (place, _) in found {
        if !result
            .iter()
            .any(|other| stay_close(a, b, [other[0], place[0]], tolerance))
        {
            result.push(place);
        }
    }
    result
}

/// Parameters at which a curve crosses itself.
///
/// The curve is divided into parts that turn too little for this, which then cross each other.
pub(crate) fn self_crossings(curve: &Curve, tolerance: f64) -> Vec<f64> {
    let mut ends = vec![0.0];
    let mut turn = 0.0;
    let mut before: Option<Point> = None;
    for t in parameters(curve) {
        let along = unit(curve.evaluate(t)[1]);
        if let (Some(before), Some(along)) = (before, along) {
            turn += dot(before, along).clamp(-1.0, 1.0).acos();
        }
        before = along;
        if turn > FRAC_PI_2 && t < 1.0 {
            ends.push(t);
            turn = 0.0;
        }
    }
    ends.push(1.0);
    let parts: Vec<([f64; 2], Curve)> = ends
        .windows(2)
        .map(|ends| ([ends[0], ends[1]], curve.part(ends[0], ends[1])))
        .collect();
    let mut found = Vec::new();
    for (index, (first, a)) in parts.iter().enumerate() {
        for (second, b) in &parts[..index] {
            for [s, t] in crossings(a, b, tolerance) {
                let s = first[0] + s * (first[1] - first[0]);
                let t = second[0] + t * (second[1] - second[0]);
                // Neighboring parts meet at their ends.
                if (0.01..0.99).contains(&(s - t).abs()) {
                    found.push(s);
                }
            }
        }
    }
    found
}

/// Whether a curve remains close to another one between two parameters.
pub(crate) fn stay_close(a: &Curve, b: &Curve, [from, to]: [f64; 2], tolerance: f64) -> bool {
    let parts = [0.25, 0.5, 0.75].map(|part| from + part * (to - from));
    let mut points = parts.into_iter().map(|t| a.point(t));
    points.all(|point| closest(b, point).1 <= 2.0 * tolerance)
}
