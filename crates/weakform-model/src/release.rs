//! Where particles and rays begin, with which velocities.

use weakform_fem::tracks::Start;
use weakform_fem::{Coordinates, Problem, State};
use weakform_mesh::{DomainId, Mesh, Point, facet_vertices};
use weakform_symbolic::Expr;

use crate::document::Section;
use crate::formula::constant;
use crate::setup::{Setup, Target};
use crate::{ModelError, failed};

/// Constant of Boltzmann in J/K (CODATA).
const BOLTZMANN: f64 = 1.380_649e-23;
/// Components of a velocity, which has three even if the model has fewer.
pub(crate) const SPEEDS: usize = 3;

/// Where particles begin.
pub(crate) struct Release {
    place: Place,
    count: usize,
    /// Particles per time and area or volume, or all of them per time.
    flux: Expr,
    is_total: bool,
    velocity: Velocity,
    /// The mean square of each component of the thermal velocity.
    thermal: f64,
    /// Half of the angle of a cone, in radians.
    spread: f64,
    /// Whether directions are distributed like those of light from a dull surface.
    is_diffuse: bool,
}

/// What differs between streams of particles and light.
pub(crate) struct Supply<'a> {
    pub domains: &'a [DomainId],
    /// Entries for all of the stream, with the factor that turns them into its weight.
    pub totals: &'a [(&'static str, f64)],
    /// The entry for the stream per area or volume.
    pub flux: &'static str,
    /// The entry for the direction, and for the size of the normal velocity if there is one.
    pub direction: &'static str,
    pub speed: Option<&'static str>,
    /// The mass of a particle, or nothing for light.
    pub mass: Option<f64>,
}

enum Place {
    /// Facets, given by a cell and the number of the facet there.
    Facets(Vec<(usize, usize)>),
    Cells(Vec<usize>),
    Point(Point),
}

enum Velocity {
    /// Components along the axes of the model.
    Vector(Vec<Expr>),
    /// Away from the boundary.
    Normal(Expr),
}

/// A part of what is released, before the number of particles is known.
struct Candidate {
    cell: usize,
    position: Point,
    normal: Point,
    /// The area or volume that it stands for.
    size: f64,
}

/// Quasi-random numbers between 0 and 1.
fn halton(mut index: usize, base: usize) -> f64 {
    let (mut result, mut part) = (0.0, 1.0);
    while index > 0 {
        part /= base as f64;
        result += part * (index % base) as f64;
        index /= base;
    }
    result
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn scaled(a: Point, factor: f64) -> Point {
    a.map(|x| factor * x)
}

fn added(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] + b[i])
}

/// Two directions at right angles to a unit vector and to each other. In a plane, the first one
/// lies in it.
fn around(normal: Point, dimension: usize) -> [Point; 2] {
    let first = if dimension < 3 {
        cross([0.0, 0.0, 1.0], normal)
    } else {
        let smallest = (0..3).min_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()));
        let mut axis = [0.0; 3];
        axis[smallest.expect("three axes")] = 1.0;
        let first = cross(axis, normal);
        scaled(first, 1.0 / dot(first, first).sqrt())
    };
    [first, cross(normal, first)]
}

pub(crate) fn read_release(
    setup: &Setup<'_>,
    supply: &Supply<'_>,
    section: &Section,
) -> Result<Option<Release>, ModelError> {
    let given = &setup.given;
    let keys = supply.totals.iter().map(|(key, _)| *key);
    let kinds: Vec<_> = keys
        .clone()
        .chain([supply.flux])
        .map(|key| section.get(key))
        .collect();
    let mut found = kinds.iter().flatten();
    let Some(entry) = found.next() else {
        return Ok(None);
    };
    if let Some(other) = found.next() {
        return Err(other.error(format!("Not compatible with \"{}\"", entry.key)));
    }
    let is_total = entry.key != supply.flux;
    let mut flux = entry.formula(match is_total {
        true => given,
        false => &setup.names,
    })?;
    if let Some((_, factor)) = supply.totals.iter().find(|(key, _)| *key == entry.key) {
        if !factor.is_finite() {
            return Err(entry.error("Requires \"charge\""));
        }
        flux = flux * *factor;
    }
    let mesh = setup.problem.mesh();
    let place = match section.get("position") {
        Some(entry) => {
            if !is_total {
                let names: Vec<String> = keys.map(|key| format!("\"{key}\"")).collect();
                return Err(entry.error(format!("Requires {}", names.join(" or "))));
            }
            let mut point = [0.0; 3];
            for (x, value) in point.iter_mut().zip(entry.formulas(given, mesh.axes())?) {
                *x = constant(&value).ok_or_else(|| entry.error("Constant values required"))?;
            }
            Place::Point(point)
        }
        None => match setup.target(section)? {
            Target::Boundaries(boundaries) => {
                let facets = mesh.boundary_facets().iter();
                let facets = facets.filter(|facet| boundaries.contains(&facet.boundary));
                let facets = facets.filter_map(|facet| {
                    let mut sides = mesh.facet_sides(facet);
                    sides.find(|(cell, _)| supply.domains.contains(&mesh.cell_domain(*cell)))
                });
                Place::Facets(facets.collect())
            }
            Target::Domains(domains) => {
                let is_here = |id: &DomainId| domains.contains(id) && supply.domains.contains(id);
                let cells = (0..mesh.cell_count()).filter(|&cell| is_here(&mesh.cell_domain(cell)));
                Place::Cells(cells.collect())
            }
        },
    };
    if matches!(&place, Place::Facets(places) if places.is_empty())
        || matches!(&place, Place::Cells(places) if places.is_empty())
    {
        return Err(ModelError::new(
            section.line,
            "Not adjacent to the domains of the stream",
        ));
    }
    let is_on_facets = matches!(place, Place::Facets(_));
    let speed = supply.speed.and_then(|key| section.get(key));
    let velocity = match (section.get(supply.direction), speed) {
        (Some(_), Some(entry)) => return Err(entry.error("Not compatible with \"velocity\"")),
        (Some(entry), None) => {
            let count = entry.value.split(',').count();
            let count = if count == SPEEDS { SPEEDS } else { mesh.axes() };
            Velocity::Vector(entry.formulas(&setup.names, count)?)
        }
        (None, Some(entry)) if !is_on_facets => {
            return Err(entry.error("Only available on boundaries; \"velocity\" required"));
        }
        (None, Some(entry)) => Velocity::Normal(entry.formula(&setup.names)?),
        (None, None) if is_on_facets => {
            Velocity::Normal(if supply.mass.is_some() { 0.0 } else { 1.0 }.into())
        }
        (None, None) if supply.mass.is_none() => {
            let message = format!("\"{}\" required", supply.direction);
            return Err(ModelError::new(section.line, message));
        }
        (None, None) => Velocity::Vector(vec![0.0.into(); mesh.axes()]),
    };
    let thermal = match supply
        .mass
        .and_then(|mass| Some((mass, section.get("temperature")?)))
    {
        Some((mass, entry)) => BOLTZMANN * entry.positive(given)? / mass,
        None => 0.0,
    };
    let is_diffuse = match section.get("diffuse").filter(|_| supply.mass.is_none()) {
        Some(entry) if !is_on_facets => {
            return Err(entry.error("Only available on boundaries"));
        }
        Some(entry) => {
            entry.switch()?;
            true
        }
        None => false,
    };
    let spread = match section.get("spread") {
        Some(entry) => entry.positive(given)?.to_radians(),
        None => 0.0,
    };
    let count = match section.get("count") {
        Some(entry) => entry.count(given)?,
        None if matches!(place, Place::Point(_)) && thermal + spread == 0.0 => 1,
        None => 200,
    };
    Ok(Some(Release {
        place,
        count,
        flux,
        is_total,
        velocity,
        thermal,
        spread,
        is_diffuse,
    }))
}

/// The size of a simplex without the factor for the way around an axis.
pub(crate) fn size_of(points: &[Point]) -> f64 {
    let from = |i: usize| added(points[i], scaled(points[0], -1.0));
    match points.len() {
        1 => 1.0,
        2 => dot(from(1), from(1)).sqrt(),
        3 => {
            let normal = cross(from(1), from(2));
            dot(normal, normal).sqrt() / 2.0
        }
        _ => dot(from(1), cross(from(2), from(3))).abs() / 6.0,
    }
}

/// Evenly distributed points in a simplex for numbers between 0 and 1.
fn shares(corners: usize, [a, b, c]: [f64; 3]) -> Vec<f64> {
    match corners {
        1 => vec![1.0],
        2 => vec![1.0 - a, a],
        3 => {
            let root = a.sqrt();
            vec![1.0 - root, root * (1.0 - b), root * b]
        }
        _ => {
            let (first, second) = (a.cbrt(), b.sqrt());
            vec![
                1.0 - first,
                first * (1.0 - second),
                first * second * (1.0 - c),
                first * second * c,
            ]
        }
    }
}

impl Release {
    /// Spreads points evenly over the area or volume.
    fn candidates(&self, problem: &Problem) -> Result<Vec<Candidate>, ModelError> {
        let mesh = problem.mesh();
        let is_axisymmetric = problem.coordinates() == Coordinates::Axisymmetric;
        // Corners by their number within the cell
        let parts: Vec<(usize, Vec<usize>, Point)> = match &self.place {
            Place::Point(point) => {
                let cell = problem.cell_with(*point);
                let cell = cell.ok_or_else(|| {
                    ModelError::general("Position of released particles outside the model")
                })?;
                let candidate = |_| Candidate {
                    cell,
                    position: *point,
                    normal: [1.0, 0.0, 0.0],
                    size: 1.0 / self.count as f64,
                };
                return Ok((0..self.count).map(candidate).collect());
            }
            Place::Facets(facets) => {
                let part = |&(cell, facet): &(usize, usize)| {
                    let corners = facet_vertices(mesh.dimension(), facet).to_vec();
                    (
                        cell,
                        corners,
                        scaled(mesh.facet_normal(cell, facet).0, -1.0),
                    )
                };
                facets.iter().map(part).collect()
            }
            Place::Cells(cells) => {
                let corners: Vec<usize> = (0..=mesh.dimension()).collect();
                let part = |&cell: &usize| (cell, corners.clone(), [1.0, 0.0, 0.0]);
                cells.iter().map(part).collect()
            }
        };
        let mut sums = vec![0.0];
        for (cell, corners, _) in &parts {
            let points = corner_points(mesh, *cell, corners);
            let mut size = size_of(&points);
            if is_axisymmetric {
                let radius = points.iter().map(|p| p[0]).sum::<f64>() / points.len() as f64;
                size *= std::f64::consts::TAU * radius;
            }
            sums.push(sums.last().expect("there is a first one") + size);
        }
        let total = *sums.last().expect("there is a first one");
        let candidate = |index: usize| {
            let place = (index as f64 + 0.5) / self.count as f64 * total;
            let part = sums
                .partition_point(|&sum| sum <= place)
                .clamp(1, parts.len())
                - 1;
            let (cell, corners, normal) = &parts[part];
            let within = (place - sums[part]) / (sums[part + 1] - sums[part]);
            let numbers = match corners.len() {
                2 => [within, 0.0, 0.0],
                _ => [2, 3, 5].map(|base| halton(index + 1, base)),
            };
            let shares = shares(corners.len(), numbers);
            let mut reference = [0.0; 3];
            for (&corner, share) in corners.iter().zip(shares) {
                if corner > 0 {
                    reference[corner - 1] = share;
                }
            }
            Candidate {
                cell: *cell,
                position: mesh.position(*cell, reference),
                normal: *normal,
                size: total / self.count as f64,
            }
        };
        Ok((0..self.count).map(candidate).collect())
    }

    /// All formulas on which the stream depends.
    pub fn formulas(&self) -> Vec<Expr> {
        let mut formulas = vec![self.flux.clone()];
        match &self.velocity {
            Velocity::Vector(parts) => formulas.extend(parts.iter().cloned()),
            Velocity::Normal(speed) => formulas.push(speed.clone()),
        }
        formulas
    }

    /// The beginning of each track. Light has a refractive index, which is then the size of its
    /// velocity, and a further unknown for the part of its power that is left.
    pub fn starts(
        &self,
        problem: &Problem,
        state: &State,
        refraction: Option<&Expr>,
    ) -> Result<Vec<Start>, ModelError> {
        let dimension = problem.dimension();
        let is_plane = dimension == 2 && problem.coordinates() != Coordinates::Axisymmetric;
        let candidates = self.candidates(problem)?;
        let total: f64 = candidates.iter().map(|candidate| candidate.size).sum();
        let mut formulas = self.formulas();
        let count = formulas.len();
        formulas.extend(refraction.cloned());
        let places = candidates.iter().map(|c| (c.cell, c.position));
        let places: Vec<(usize, Point)> = places.collect();
        let values = problem
            .evaluate_in_cells(state, &formulas, &places)
            .map_err(failed)?;
        let mut starts = Vec::new();
        for (index, (candidate, values)) in candidates.into_iter().zip(values).enumerate() {
            let weight = candidate.size
                * match self.is_total {
                    true => values[0] / total,
                    false => values[0],
                };
            let mut velocity = match &self.velocity {
                Velocity::Vector(_) => {
                    let part = |i: usize| values[1..count].get(i).copied().unwrap_or(0.0);
                    std::array::from_fn(part)
                }
                Velocity::Normal(_) => scaled(candidate.normal, values[1]),
            };
            let numbers = [7, 11, 13, 17, 19, 23].map(|base| halton(index + 1, base));
            if self.spread > 0.0 {
                let speed = dot(velocity, velocity).sqrt();
                if speed > 0.0 {
                    let along = scaled(velocity, 1.0 / speed);
                    let [first, second] = around(along, dimension);
                    let direction = if is_plane {
                        let angle = self.spread * (2.0 * numbers[0] - 1.0);
                        added(scaled(along, angle.cos()), scaled(first, angle.sin()))
                    } else {
                        let cos = 1.0 - numbers[0] * (1.0 - self.spread.cos());
                        let sin = (1.0 - cos * cos).sqrt();
                        let angle = std::f64::consts::TAU * numbers[1];
                        let side = added(
                            scaled(first, sin * angle.cos()),
                            scaled(second, sin * angle.sin()),
                        );
                        added(scaled(along, cos), side)
                    };
                    velocity = scaled(direction, speed);
                }
            }
            if self.is_diffuse {
                let [first, second] = around(candidate.normal, dimension);
                // The part of the power within an angle is the square of its sine, or its sine
                // in a plane.
                let parts = if is_plane {
                    let sin = 2.0 * numbers[0] - 1.0;
                    [(1.0 - sin * sin).sqrt(), sin, 0.0]
                } else {
                    let sin = numbers[0].sqrt();
                    let angle = std::f64::consts::TAU * numbers[1];
                    [
                        (1.0 - numbers[0]).sqrt(),
                        sin * angle.cos(),
                        sin * angle.sin(),
                    ]
                };
                velocity = scaled(candidate.normal, parts[0]);
                velocity = added(velocity, scaled(first, parts[1]));
                velocity = added(velocity, scaled(second, parts[2]));
            }
            if self.thermal > 0.0 {
                // The distribution of Maxwell, or that of what passes a surface
                let size = self.thermal.sqrt();
                let radius = |number: f64| (-2.0 * (1.0 - number).ln()).sqrt();
                let angle = |number: f64| std::f64::consts::TAU * number;
                let [first, second] = around(candidate.normal, dimension);
                let along = match self.place {
                    Place::Facets(_) => radius(numbers[2]),
                    _ => radius(numbers[2]) * angle(numbers[3]).cos(),
                };
                let sides = [
                    radius(numbers[4]) * angle(numbers[5]).cos(),
                    radius(numbers[4]) * angle(numbers[5]).sin(),
                ];
                let parts = [
                    (candidate.normal, along),
                    (first, sides[0]),
                    (second, sides[1]),
                ];
                for (direction, part) in parts {
                    velocity = added(velocity, scaled(direction, size * part));
                }
            }
            let mut unknowns = velocity.to_vec();
            if refraction.is_some() {
                let size = dot(velocity, velocity).sqrt();
                if size == 0.0 {
                    return Err(ModelError::general("Direction of light without a length"));
                }
                unknowns = scaled(velocity, values[count] / size).to_vec();
                unknowns.push(1.0);
            }
            starts.push(Start {
                time: 0.0,
                cell: candidate.cell,
                position: candidate.position,
                unknowns,
                weight,
            });
        }
        Ok(starts)
    }
}

pub(crate) fn corner_points(mesh: &Mesh, cell: usize, corners: &[usize]) -> Vec<Point> {
    let vertices = mesh.cell_vertices(cell);
    let point = |&corner: &usize| mesh.vertices()[vertices[corner]];
    corners.iter().map(point).collect()
}
