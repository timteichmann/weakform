//! Ports of waveguides: boundaries through which a known pattern of waves enters and leaves.
//!
//! The patterns are exact for the shapes that waveguides usually have.

use std::collections::HashMap;
use std::f64::consts::{PI, TAU};

use weakform_fem::{Problem, Region, State};
use weakform_mesh::{BoundaryId, DomainId, Point, facet_vertices};
use weakform_physics::{Complex, Wave};
use weakform_symbolic::{Expr, sum};

use crate::document::{Entry, Section};
use crate::setup::Setup;
use crate::{ModelError, failed};

/// Zeros of the functions of Bessel, and of the derivative of the first order.
const ZERO_J0: f64 = 2.404_825_557_695_773;
const ZERO_J1: f64 = 3.831_705_970_207_512;
const ZERO_J1_SLOPE: f64 = 1.841_183_781_340_659;

/// Polynomials up to this degree are integrated exactly.
const DEGREE: usize = 8;

/// A port with what is known about its waves.
#[derive(Clone)]
pub(crate) struct Port {
    pub name: String,
    wave: Wave,
    regions: Vec<Region>,
    /// The tangential electric field of the pattern, of any size.
    pattern: Vec<Expr>,
    /// The integral of its square.
    square: f64,
    /// The ratio of the magnetic and the electric field.
    admittance: f64,
    /// The amplitude of the pattern that enters, with its phase in radians.
    incoming: (f64, f64),
    /// The mean power that enters.
    pub power: f64,
}

/// What is asked about the wave that leaves through a port.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum PortValue {
    /// Relative to all that enters, as a root of the power.
    Amplitude,
    Decibel,
    /// In degrees.
    Phase,
    /// In watts.
    Power,
}

impl PortValue {
    pub const NAMES: [(&str, PortValue); 4] = [
        ("amplitude", PortValue::Amplitude),
        ("decibel", PortValue::Decibel),
        ("phase", PortValue::Phase),
        ("power", PortValue::Power),
    ];
}

/// The shape of a cross-section. Axes of the plane come with the length that they have.
enum Shape {
    Point,
    /// From a point along an axis, in the plane.
    Line(Point, Point, f64),
    /// Between two distances from the axis of symmetry.
    Ring(f64, f64),
    Rectangle(Point, [(Point, f64); 2]),
    /// Center, normal vector and radius.
    Circle(Point, Point, f64),
    /// Center, normal vector and radii.
    Coaxial(Point, Point, [f64; 2]),
}

/// How the magnetic and the electric field lie across the waveguide.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Tem,
    /// Without an electric field along the waveguide.
    Te,
    /// Without a magnetic field along the waveguide.
    Tm,
}

struct Mode {
    kind: Kind,
    pattern: Vec<Expr>,
    /// The number of waves across, in radians per length.
    cutoff: f64,
}

fn dot(a: Point, b: Point) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn minus(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}

fn cross(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

/// A vector with a length of one whose largest component is positive.
fn unit(a: Point) -> Point {
    let size = dot(a, a).sqrt();
    let largest = a.into_iter().fold(0.0, |m: f64, x| {
        if x.abs() > m.abs() * (1.0 + 1e-9) {
            x
        } else {
            m
        }
    });
    a.map(|x| x / size * largest.signum())
}

/// Accepted deviation of points from a shape, relative to its size.
const SMALL: f64 = 1e-6;

/// Recognizes the shape of a boundary.
fn find_shape(setup: &Setup<'_>, ids: &[BoundaryId]) -> Option<Shape> {
    let mesh = setup.problem.mesh();
    let dimension = mesh.dimension();
    let facets = mesh.boundary_facets().iter();
    let facets: Vec<Vec<usize>> = facets
        .filter(|facet| ids.contains(&facet.boundary))
        .map(|facet| {
            let own = facet_vertices(dimension, facet.facet).iter();
            let cell = mesh.cell_vertices(facet.cell);
            own.map(|&local| cell[local]).collect()
        })
        .collect();
    let place = |vertex: usize| mesh.vertices()[vertex];
    let first = place(*facets.first()?.first()?);
    if dimension == 1 {
        return Some(Shape::Point);
    }
    let all = facets.iter().flatten().map(|&vertex| place(vertex));
    if dimension == 2 {
        let far = |from: Point| {
            let distance = |p: &Point| dot(minus(*p, from), minus(*p, from));
            let points = all.clone();
            points.max_by(|a, b| distance(a).total_cmp(&distance(b)))
        };
        let start = far(first)?;
        let end = far(start)?;
        let along = unit(minus(end, start));
        let length = dot(minus(end, start), along);
        let origin = if length > 0.0 { start } else { end };
        let length = length.abs();
        let is_straight = all.clone().all(|p| {
            let away = cross(minus(p, origin), along);
            dot(away, away).sqrt() < SMALL * length
        });
        let covered: f64 = facets
            .iter()
            .map(|ends| dot(minus(place(ends[1]), place(ends[0])), along).abs())
            .sum();
        if !is_straight || (covered - length).abs() > SMALL * length {
            return None;
        }
        if setup.is_axisymmetric() {
            return (along[1].abs() < SMALL).then(|| {
                let radius = if origin[0] < SMALL * length {
                    0.0
                } else {
                    origin[0]
                };
                Shape::Ring(radius, radius + length)
            });
        }
        return Some(Shape::Line(origin, along, length));
    }
    let area_of = |facet: &[usize]| {
        let [a, b, c] = [0, 1, 2].map(|i| place(facet[i]));
        cross(minus(b, a), minus(c, a)).map(|x| 0.5 * x)
    };
    let normal = unit(area_of(&facets[0]));
    let mut area = 0.0;
    let mut middle = [0.0; 3];
    // Edges with a single facet are at the rim.
    let mut edges: HashMap<[usize; 2], usize> = HashMap::new();
    for facet in &facets {
        let own = dot(area_of(facet), normal).abs();
        area += own;
        for &vertex in facet {
            let p = place(vertex);
            middle = std::array::from_fn(|i| middle[i] + own * p[i] / 3.0);
        }
        for i in 0..3 {
            let mut edge = [facet[i], facet[(i + 1) % 3]];
            edge.sort_unstable();
            *edges.entry(edge).or_default() += 1;
        }
    }
    let middle = middle.map(|x| x / area);
    let size = area.sqrt();
    if all
        .clone()
        .any(|p| dot(minus(p, middle), normal).abs() > SMALL * size)
    {
        return None;
    }
    let mut next: HashMap<usize, Vec<usize>> = HashMap::new();
    for ([a, b], _) in edges.into_iter().filter(|(_, count)| *count == 1) {
        next.entry(a).or_default().push(b);
        next.entry(b).or_default().push(a);
    }
    if next.values().any(|others| others.len() != 2) {
        return None;
    }
    let mut loops: Vec<Vec<Point>> = Vec::new();
    while let Some(&start) = next.keys().min() {
        let mut points = Vec::new();
        let (mut last, mut current) = (usize::MAX, start);
        while let Some(others) = next.remove(&current) {
            points.push(place(current));
            let way = if others[0] == last {
                others[1]
            } else {
                others[0]
            };
            (last, current) = (current, way);
        }
        loops.push(points);
    }
    // Vertices on curved rims are exact, unlike the area of straight facets.
    let radius_of = |points: &[Point], center: Point| {
        let radii = points.iter().map(|&p| {
            let away = minus(p, center);
            dot(away, away).sqrt()
        });
        let (low, high) = radii.fold((f64::INFINITY, 0.0_f64), |(low, high), r| {
            (low.min(r), high.max(r))
        });
        (points.len() > 4 && high - low < 1e-3 * size).then_some(0.5 * (low + high))
    };
    match &loops[..] {
        [rim] => {
            if let Some(shape) = rectangle(rim, area) {
                return Some(shape);
            }
            let center = center_of(rim);
            let radius = radius_of(rim, center)?;
            Some(Shape::Circle(center, normal, radius))
        }
        [first, second] => {
            let centers = [first, second].map(|rim| center_of(rim));
            let away = minus(centers[0], centers[1]);
            if dot(away, away).sqrt() > 1e-3 * size {
                return None;
            }
            let mut radii = [
                radius_of(first, centers[0])?,
                radius_of(second, centers[0])?,
            ];
            radii.sort_by(f64::total_cmp);
            Some(Shape::Coaxial(centers[0], normal, radii))
        }
        _ => None,
    }
}

/// The center of a closed line of points at equal or different distances, weighted by length.
fn center_of(points: &[Point]) -> Point {
    let mut total = 0.0;
    let mut sum = [0.0; 3];
    for (index, &a) in points.iter().enumerate() {
        let b = points[(index + 1) % points.len()];
        let way = minus(b, a);
        let length = dot(way, way).sqrt();
        total += length;
        sum = std::array::from_fn(|i| sum[i] + 0.5 * length * (a[i] + b[i]));
    }
    sum.map(|x| x / total)
}

fn rectangle(rim: &[Point], area: f64) -> Option<Shape> {
    let count = rim.len();
    let corners: Vec<Point> = (0..count)
        .filter(|&i| {
            let before = minus(rim[i], rim[(i + count - 1) % count]);
            let after = minus(rim[(i + 1) % count], rim[i]);
            let turn = cross(before, after);
            let sizes = dot(before, before) * dot(after, after);
            dot(turn, turn) > SMALL * sizes
        })
        .map(|i| rim[i])
        .collect();
    let [a, b, c, d] = corners[..] else {
        return None;
    };
    let mut sides = [minus(b, a), minus(d, a)].map(|way| {
        let axis = unit(way);
        (axis, dot(way, axis))
    });
    let opposite = minus(minus(c, b), minus(d, a));
    let is_right = dot(sides[0].0, sides[1].0).abs() < SMALL;
    let own_area = (sides[0].1 * sides[1].1).abs();
    if !is_right || dot(opposite, opposite) > SMALL * area || (own_area - area).abs() > SMALL * area
    {
        return None;
    }
    let mut origin = a;
    for (axis, length) in &mut sides {
        if *length < 0.0 {
            origin = std::array::from_fn(|i| origin[i] + *length * axis[i]);
            *length = -*length;
        }
    }
    // The first number of a mode belongs to the longer side.
    if sides[1].1 > sides[0].1 * (1.0 + SMALL) {
        sides.swap(0, 1);
    }
    Some(Shape::Rectangle(origin, sides))
}

/// `J1(x) * 2 / x` as a function of `(x / 2)^2`, exact for all arguments that occur here.
fn bessel(square: &Expr) -> Expr {
    let mut factor = 1.0;
    let mut factors = vec![factor];
    for m in 1..=16 {
        factor /= -f64::from(m * (m + 1));
        factors.push(factor);
    }
    let last = Expr::constant(0.0);
    factors
        .into_iter()
        .rev()
        .fold(last, |sum, factor| factor + square * sum)
}

/// The number behind the letters of a mode.
fn numbers(text: &str) -> Option<Vec<u32>> {
    text.chars().map(|letter| letter.to_digit(10)).collect()
}

fn find_mode(
    shape: &Shape,
    name: &str,
    is_across: bool,
    axis: Option<Point>,
) -> Result<Mode, String> {
    let (kind, order) = match name.get(..2) {
        Some("TE") if name != "TEM" => (Kind::Te, numbers(&name[2..])),
        Some("TM") => (Kind::Tm, numbers(&name[2..])),
        _ => (Kind::Tem, (name == "TEM").then(Vec::new)),
    };
    let order = order.unwrap_or(vec![u32::MAX]);
    let known = |modes: &str| Err(format!("Mode not available for this shape; valid: {modes}"));
    let along = |origin: Point, axis: Point| {
        sum((0..3)
            .filter(|&i| axis[i] != 0.0)
            .map(|i| axis[i] * (Expr::coordinate(i) - origin[i])))
    };
    let vector = |parts: &[(Expr, Point)], count: usize| -> Vec<Expr> {
        let component = |i: usize| sum(parts.iter().map(|(value, axis)| value * axis[i]));
        (0..count).map(component).collect()
    };
    let one = || Expr::constant(1.0);
    match (shape, kind, &order[..]) {
        (Shape::Point, Kind::Tem, []) => Ok(Mode {
            kind,
            pattern: vec![one()],
            cutoff: 0.0,
        }),
        (Shape::Point, ..) => known("TEM"),
        (Shape::Line(origin, axis, length), Kind::Te, [m @ 1..10]) if is_across => {
            let cutoff = f64::from(*m) * PI / length;
            Ok(Mode {
                kind,
                pattern: vec![(cutoff * along(*origin, *axis)).sin()],
                cutoff,
            })
        }
        (Shape::Line(..), ..) if is_across => known("TE1, TE2, ..."),
        (Shape::Line(_, axis, _), Kind::Tem, []) => Ok(Mode {
            kind,
            pattern: vector(&[(one(), *axis)], 2),
            cutoff: 0.0,
        }),
        (Shape::Line(origin, axis, length), Kind::Tm, [m @ 1..10]) => {
            let cutoff = f64::from(*m) * PI / length;
            let wave = (cutoff * along(*origin, *axis)).cos();
            Ok(Mode {
                kind,
                pattern: vector(&[(wave, *axis)], 2),
                cutoff,
            })
        }
        (Shape::Line(..), ..) => known("TEM, TM1, TM2, ..."),
        (Shape::Ring(inner, outer), ..) => {
            let r = || Expr::coordinate(0);
            let round = |cutoff: f64| r() * bessel(&(0.25 * cutoff * cutoff * r().pow(2.0)));
            let is_full = *inner == 0.0;
            match (kind, &order[..]) {
                (Kind::Tem, []) if !is_across && !is_full => Ok(Mode {
                    kind,
                    pattern: vec![1.0 / r(), 0.0.into()],
                    cutoff: 0.0,
                }),
                (Kind::Tm, [0, 1]) if !is_across && is_full => {
                    let cutoff = ZERO_J0 / outer;
                    Ok(Mode {
                        kind,
                        pattern: vec![round(cutoff), 0.0.into()],
                        cutoff,
                    })
                }
                (Kind::Te, [0, 1]) if is_across && is_full => {
                    let cutoff = ZERO_J1 / outer;
                    Ok(Mode {
                        kind,
                        pattern: vec![round(cutoff)],
                        cutoff,
                    })
                }
                _ if is_across && is_full => known("TE01"),
                _ if is_across => known("none, full circle required"),
                _ if is_full => known("TM01"),
                _ => known("TEM"),
            }
        }
        (Shape::Rectangle(origin, [(u, a), (v, b)]), Kind::Te | Kind::Tm, &[m, n])
            if m + n > 0 && (kind == Kind::Te || m * n > 0) =>
        {
            let [p, q] = [(m, a), (n, b)].map(|(m, side)| f64::from(m) * PI / side);
            let (x, y) = (p * along(*origin, *u), q * along(*origin, *v));
            let (first, second) = match kind {
                Kind::Te => (-q, p),
                _ => (p, q),
            };
            let parts = [
                (first * x.cos() * y.sin(), *u),
                (second * x.sin() * y.cos(), *v),
            ];
            let cutoff = p.hypot(q);
            Ok(Mode {
                kind,
                // The size of the numbers does not matter.
                pattern: vector(&parts, 3)
                    .into_iter()
                    .map(|value| value / cutoff)
                    .collect(),
                cutoff,
            })
        }
        (Shape::Rectangle(..), ..) => known("TE10, TE01, TE11, TM11, ..."),
        (Shape::Circle(center, normal, radius), ..) => {
            let others = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            // The part of an axis in the plane that is not tiny.
            let project = |axis: Point| -> Option<Point> {
                let along = dot(axis, *normal);
                let rest: Point = std::array::from_fn(|i| axis[i] - along * normal[i]);
                let size = dot(rest, rest).sqrt();
                (size > 1e-3 * dot(axis, axis).sqrt()).then(|| rest.map(|x| x / size))
            };
            let y = match axis {
                Some(axis) => project(axis).ok_or("\"axis\" in the plane of the port required")?,
                None => others
                    .into_iter()
                    .rev()
                    .filter(|&axis| dot(axis, *normal).abs() < 0.8)
                    .find_map(project)
                    .expect("one of the axes is not perpendicular"),
            };
            let x = cross(y, *normal);
            let (px, py) = (along(*center, x), along(*center, y));
            let scale = |cutoff: f64| 0.25 * cutoff * cutoff;
            let square = |cutoff: f64| scale(cutoff) * (px.pow(2.0) + py.pow(2.0));
            match (kind, &order[..]) {
                (Kind::Tm, [0, 1]) => {
                    let cutoff = ZERO_J0 / radius;
                    let size = bessel(&square(cutoff)) / *radius;
                    Ok(Mode {
                        kind,
                        pattern: vector(&[(&size * &px, x), (&size * &py, y)], 3),
                        cutoff,
                    })
                }
                (Kind::Te, [1, 1]) => {
                    // The curl of a potential `px * bessel`.
                    let cutoff = ZERO_J1_SLOPE / radius;
                    let step = Expr::symbol(weakform_symbolic::Symbol::Time);
                    let slope = bessel(&step).derivative(weakform_symbolic::Symbol::Time);
                    let square = square(cutoff);
                    let slope = slope.substitute(&|_| Some(square.clone()));
                    let growth = 2.0 * scale(cutoff) * &px * slope;
                    let first = -(&growth * &py);
                    let second = bessel(&square) + &growth * &px;
                    Ok(Mode {
                        kind,
                        pattern: vector(&[(first, x), (second, y)], 3),
                        cutoff,
                    })
                }
                _ => known("TE11, TM01"),
            }
        }
        (Shape::Coaxial(center, normal, [inner, _]), Kind::Tem, []) => {
            let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            let axis = axes.into_iter().find(|&a| dot(a, *normal).abs() < 0.8);
            let x = cross(axis.expect("one is far from the normal vector"), *normal);
            let x = unit(x);
            let y = cross(*normal, x);
            let (px, py) = (along(*center, x), along(*center, y));
            let square = (px.pow(2.0) + py.pow(2.0)) / *inner;
            Ok(Mode {
                kind,
                pattern: vector(&[(px / &square, x), (py / &square, y)], 3),
                cutoff: 0.0,
            })
        }
        (Shape::Coaxial(..), ..) => known("TEM"),
    }
}

/// Reads a condition with the entry `port` and lets its waves enter and leave.
pub(crate) fn add_port(
    setup: &mut Setup<'_>,
    wave: &Wave,
    section: &Section,
    entry: &Entry,
    ids: &[BoundaryId],
    materials: &[(DomainId, [Expr; 2])],
) -> Result<(), ModelError> {
    let dimension = setup.problem.dimension();
    let Some(shape) = find_shape(setup, ids) else {
        let message = match setup.is_axisymmetric() {
            true => "Port: straight boundary across the axis required",
            false if dimension == 2 => "Port: straight boundary required",
            false => "Port: plane rectangle, circle or ring required",
        };
        return Err(entry.error(message));
    };
    let axis = match section.get("axis") {
        Some(entry) if !matches!(shape, Shape::Circle(..)) => {
            return Err(entry.error("Only for the mode TE11 of a circle"));
        }
        Some(entry) => {
            let values = entry.numbers(&setup.given, 3)?;
            Some([values[0], values[1], values[2]])
        }
        None => None,
    };
    let is_across = dimension == 2 && wave.field.components() == 1;
    let mode = find_mode(&shape, &entry.value, is_across, axis);
    let mode = mode.map_err(|message| entry.error(message))?;
    let mut regions = Vec::new();
    let mut found: Vec<[f64; 2]> = Vec::new();
    for &id in ids {
        for (domain, [permittivity, permeability]) in materials {
            if !crate::physics::touches(setup, id, *domain) {
                continue;
            }
            regions.push(Region::Side(id, *domain));
            let values = [permittivity, permeability].map(crate::formula::constant);
            let [Some(permittivity), Some(permeability)] = values else {
                return Err(entry.error("Port: constant material required"));
            };
            found.push([permittivity, permeability]);
        }
    }
    let Some(&[permittivity, permeability]) = found.first() else {
        return Err(entry.error("Port not adjacent to a domain with [waves]"));
    };
    if found.iter().any(|other| *other != found[0]) {
        return Err(entry.error("Port: single material required"));
    }
    let omega = wave.angular_frequency;
    let speed = (permittivity * permeability).sqrt().recip();
    let square = (omega / speed).powi(2) - mode.cutoff.powi(2);
    if square <= 0.0 {
        let message = format!(
            "Port: {} only above {:.6e} Hz",
            entry.value,
            mode.cutoff * speed / TAU
        );
        return Err(entry.error(message));
    }
    let along = square.sqrt();
    let admittance = match mode.kind {
        Kind::Tem => (permittivity / permeability).sqrt(),
        Kind::Te => along / (omega * permeability),
        Kind::Tm => omega * permittivity / along,
    };
    let state = setup.problem.zero_state();
    let integrand = sum(mode.pattern.iter().map(|value| value.pow(2.0)));
    let square = regions
        .iter()
        .map(|&region| setup.problem.integrate(&state, region, &integrand, DEGREE))
        .sum::<Result<f64, _>>()
        .map_err(failed)?;
    let power = match section.get("power") {
        Some(entry) => {
            let power = entry.number(&setup.given)?;
            if power < 0.0 {
                return Err(entry.error("Value ≥ 0 required"));
            }
            power
        }
        None => 0.0,
    };
    let phase = match section.get("phase") {
        Some(entry) => entry.number(&setup.given)?.to_radians(),
        None => 0.0,
    };
    let amplitude = (2.0 * power / (square * admittance)).sqrt();
    let field: Vec<Complex> = mode
        .pattern
        .iter()
        .map(|value| {
            let part = |factor: f64| amplitude * factor * value;
            Complex::new(part(phase.cos()), part(phase.sin()))
        })
        .collect();
    let value: Complex = Expr::constant(admittance).into();
    for &region in &regions {
        wave.add_admittance(&mut setup.problem, region, &value);
        if power > 0.0 {
            wave.add_incoming(&mut setup.problem, region, &value, &field, None);
        }
    }
    setup.ports.push(Port {
        name: section.path[1].clone(),
        wave: *wave,
        regions,
        pattern: mode.pattern,
        square,
        admittance,
        incoming: (amplitude, phase),
        power,
    });
    Ok(())
}

impl Port {
    /// The wave that leaves. `entering` is the power that enters through all ports.
    fn value(&self, [real, imaginary]: [f64; 2], kind: PortValue, entering: f64) -> f64 {
        let (amplitude, phase) = self.incoming;
        let real = real - amplitude * phase.cos();
        let imaginary = imaginary - amplitude * phase.sin();
        let square = real * real + imaginary * imaginary;
        let power = 0.5 * square * self.square * self.admittance;
        match kind {
            PortValue::Power => power,
            PortValue::Amplitude => (power / entering).sqrt(),
            PortValue::Decibel => 10.0 * (power / entering).log10(),
            PortValue::Phase => imaginary.atan2(real).to_degrees(),
        }
    }

    /// Without a field for the imaginary part, the state must be that at phase zero.
    pub fn evaluate(
        &self,
        problem: &Problem,
        state: &State,
        (kind, entering): (PortValue, f64),
    ) -> Result<f64, weakform_fem::Error> {
        let parts = self.wave.amplitudes(problem, &1.0.into());
        let mut shares = [0.0; 2];
        for (share, [electric, _]) in shares.iter_mut().zip(&parts) {
            // The share of the pattern in the field.
            let pairs = self.pattern.iter().zip(electric);
            let product = sum(pairs.map(|(value, field)| value * field));
            for &region in &self.regions {
                *share += problem.integrate(state, region, &product, DEGREE)? / self.square;
            }
        }
        Ok(self.value(shares, kind, entering))
    }
}
