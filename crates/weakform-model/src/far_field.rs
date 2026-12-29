//! Waves far away from their sources, described by the section `[far_field]`.
//!
//! They follow from the fields along the surface around all sources. Integrals over a layer of
//! cells next to it replace those over the surface, which is much more accurate.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use weakform_fem::{Problem, State};
use weakform_kernels::map;
use weakform_mesh::{BoundaryId, DomainId, Point, facet_vertices};
use weakform_physics::Wave;
use weakform_symbolic::Expr;

use crate::document::Entry;
use crate::formula::{constant, parse, split_list};
use crate::setup::{Setup, unknown};
use crate::waves::Material;
use crate::{ModelError, failed};

/// The degree of polynomials whose integrals over the surface are exact.
const DEGREE: usize = 5;
/// Deviation from a closed surface, relative to its area, that a curved one may have.
const LARGEST_GAP: f64 = 0.02;
/// What graphs show at most below the largest value, in decibels.
const DEPTH: f64 = 40.0;

/// A plane through the origin at which waves are reflected.
#[derive(Clone, Copy)]
struct Mirror {
    /// Of the coordinates in space.
    axis: usize,
    /// The sign of the images of electric currents along the plane.
    sign: f64,
    /// The sign of the coordinate on the side of the surface.
    side: f64,
    /// Whether there are waves on the other side as well.
    is_symmetry: bool,
}

/// A surface from which the waves far away follow.
pub(crate) struct FarField {
    surface: Vec<BoundaryId>,
    /// Those on the side of the surface that is considered.
    domains: Vec<DomainId>,
    /// The position and the real and the imaginary part of the electric and the magnetic field.
    values: Vec<Expr>,
    mirrors: Vec<Mirror>,
    /// The number of waves in radians per length.
    wavenumber: f64,
    /// The ratio of the electric and the magnetic field.
    impedance: f64,
    dimension: usize,
    is_axisymmetric: bool,
    /// Twice the largest distance of the surface from the origin.
    size: f64,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum FarValue {
    /// The intensity compared to the mean over all directions.
    Directivity,
    Decibel,
    /// The power per solid angle, or per angle and depth.
    Intensity,
}

impl FarValue {
    pub const NAMES: [(&str, FarValue); 3] = [
        ("directivity", FarValue::Directivity),
        ("decibel", FarValue::Decibel),
        ("intensity", FarValue::Intensity),
    ];
}

/// A point of the surface with its share of both currents, as real and imaginary parts.
struct Source {
    position: Point,
    currents: [[f64; 6]; 2],
}

fn product(a: Point, b: Point) -> Point {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i] * b[j] - a[j] * b[i])
}

/// Reads the section, if there is one. `outside` are the domains without losses.
pub(crate) fn add_far_field<'m>(
    setup: &mut Setup<'_>,
    wave: &Wave,
    outside: impl Iterator<Item = &'m (DomainId, Material)>,
) -> Result<(), ModelError> {
    let Some(section) = setup.document.section("far_field") else {
        return Ok(());
    };
    let outside: Vec<_> = outside.collect();
    let dimension = setup.problem.dimension();
    let entry = section.require("boundaries")?;
    if dimension == 1 {
        return Err(entry.error("Not available for 1D models"));
    }
    let ids = setup.boundary_list(entry)?;
    let is_axisymmetric = setup.is_axisymmetric();
    // Coordinates in space, right-handed: those around an axis are r, phi, z.
    let place = |axis: usize| match (is_axisymmetric, axis) {
        (true, 1) => 2,
        _ => axis,
    };
    let spread = |values: &[Expr]| -> [Expr; 3] {
        let mut result: [Expr; 3] = std::array::from_fn(|_| 0.0.into());
        if let [value] = values {
            result[if is_axisymmetric { 1 } else { 2 }] = value.clone();
        } else {
            for (axis, value) in values.iter().enumerate() {
                result[place(axis)] = value.clone();
            }
        }
        result
    };

    let mut domains = Vec::new();
    let mut material: Option<[f64; 2]> = None;
    for &id in &ids {
        let mut sides = outside.iter();
        let side = sides.find(|(domain, _)| crate::physics::touches(setup, id, *domain));
        let Some((domain, own)) = side else {
            return Err(
                entry.error("Far field: lossless, non-absorbing domain at surface required")
            );
        };
        let values = [&own.permittivity, &own.permeability].map(constant);
        let [Some(permittivity), Some(permeability)] = values else {
            return Err(entry.error("Far field: constant material required"));
        };
        let values = [permittivity, permeability];
        if material.is_some_and(|other| other != values) {
            return Err(entry.error("Far field: single material required"));
        }
        material = Some(values);
        if !domains.contains(domain) {
            domains.push(*domain);
        }
    }
    let Some([permittivity, permeability]) = material else {
        return Err(entry.error("Boundary required"));
    };

    let mesh = setup.problem.mesh();
    let facets = mesh.boundary_facets().iter();
    let points: Vec<Point> = facets
        .filter(|facet| ids.contains(&facet.boundary))
        .flat_map(|facet| {
            let own = facet_vertices(dimension, facet.facet).iter();
            let cell = mesh.cell_vertices(facet.cell);
            own.map(|&local| mesh.vertices()[cell[local]])
        })
        .collect();
    let squares = points.iter().map(|p| p.iter().map(|x| x * x).sum::<f64>());
    let size = 2.0 * squares.fold(0.0, f64::max).sqrt();
    let mut mirrors: Vec<Mirror> = Vec::new();
    let kinds = [
        ("ground", 1.0, false),
        ("electric_symmetry", 1.0, true),
        ("magnetic_symmetry", -1.0, true),
    ];
    for (key, factor, is_symmetry) in kinds {
        let Some(entry) = section.get(key) else {
            continue;
        };
        for name in split_list(&entry.value) {
            let known = setup.axes();
            let axis = known.iter().position(|other| *other == name);
            let axis = axis.filter(|&axis| !is_axisymmetric || axis == 1);
            let Some(axis) = axis else {
                let known: Vec<String> = known.iter().map(|&name| name.to_owned()).collect();
                return Err(entry.error(unknown("axis", name, &known)));
            };
            if mirrors.iter().any(|mirror| mirror.axis == place(axis)) {
                return Err(entry.error(format!("Repeated axis \"{name}\"")));
            }
            let positions = points.iter().map(|point| point[axis]);
            let (low, high) = positions.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                (a.min(x), b.max(x))
            });
            let is_near = |x: f64| x.abs() < 1e-6 * size;
            let side = if high > -low { 1.0 } else { -1.0 };
            if !is_near(if side > 0.0 { low } else { high }) {
                let message =
                    format!("Surface on one side of {name} = 0 required, up to this plane");
                return Err(entry.error(message));
            }
            mirrors.push(Mirror {
                axis: place(axis),
                sign: -factor,
                side,
                is_symmetry,
            });
        }
    }

    // The surface is closed if the sum of its normal vectors vanishes.
    let state = setup.problem.zero_state();
    let mut gap = [0.0; 3];
    let mut area = 0.0;
    for &domain in &domains {
        let samples = setup
            .problem
            .samples_along(&state, domain, &ids, &[], DEGREE);
        for (slope, _) in samples.map_err(failed)? {
            area += slope.iter().map(|x| x * x).sum::<f64>().sqrt();
            for axis in 0..dimension {
                gap[place(axis)] += slope[axis];
            }
        }
    }
    let is_open = gap.iter().enumerate().any(|(axis, sum)| {
        let is_balanced =
            mirrors.iter().any(|mirror| mirror.axis == axis) || is_axisymmetric && axis == 0;
        !is_balanced && sum.abs() > LARGEST_GAP * area
    });
    if is_open {
        return Err(entry.error(
            "Far field: closed surface required, or \"ground\", \"electric_symmetry\", \"magnetic_symmetry\"",
        ));
    }
    let amplitudes = wave
        .amplitudes(&setup.problem, &permeability.into())
        .map_err(failed)?;
    let position: Vec<Expr> = (0..dimension).map(Expr::coordinate).collect();
    let mut values = spread(&position).to_vec();
    for part in amplitudes.iter().flatten() {
        values.extend(spread(part));
    }
    setup.far_field = Some(Arc::new(FarField {
        surface: ids,
        domains,
        values,
        mirrors,
        wavenumber: wave.amplitude.angular_frequency * (permittivity * permeability).sqrt(),
        impedance: (permeability / permittivity).sqrt(),
        dimension,
        is_axisymmetric,
        size,
    }));
    Ok(())
}

pub(crate) fn require(setup: &Setup<'_>, entry: &Entry) -> Result<Arc<FarField>, ModelError> {
    let far = setup.far_field.clone();
    far.ok_or_else(|| entry.error("[far_field] required"))
}

/// Reads a result such as `far_field(0, 0, 1): directivity`.
pub(crate) fn read_result(
    setup: &Setup<'_>,
    entry: &Entry,
    arguments: &[&str],
    value: &str,
) -> Result<(Arc<FarField>, Option<Point>, FarValue), ModelError> {
    let far = require(setup, entry)?;
    let kind = FarValue::NAMES.iter().find(|(name, _)| *name == value);
    let Some((_, kind)) = kind else {
        return Err(entry.error("Valid values: directivity, decibel, intensity"));
    };
    if let ["max"] = arguments {
        return Ok((far, None, *kind));
    }
    let numbers = arguments.iter();
    let numbers = numbers.map(|text| parse(text, &setup.given).ok().as_ref().and_then(constant));
    let numbers = numbers.collect::<Option<Vec<f64>>>();
    let numbers = numbers.filter(|numbers| {
        numbers.len() == far.dimension && numbers.iter().any(|value| *value != 0.0)
    });
    let Some(numbers) = numbers else {
        let message = format!(
            "\"max\" or a direction with {} components required",
            far.dimension
        );
        return Err(entry.error(message));
    };
    let direction = std::array::from_fn(|i| numbers.get(i).copied().unwrap_or(0.0));
    Ok((far, Some(direction), *kind))
}

impl FarField {
    /// The currents along the surface with their images, and the power that leaves.
    fn sources(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<(Vec<Source>, f64), weakform_fem::Error> {
        let mut sources = Vec::new();
        let mut power = 0.0;
        for &domain in &self.domains {
            let samples =
                problem.samples_along(state, domain, &self.surface, &self.values, DEGREE)?;
            for ([x, y, z], values) in samples {
                let normal = match self.is_axisymmetric {
                    true => [x, 0.0, y],
                    false => [x, y, z],
                };
                let vector = |first: usize| -> Point { std::array::from_fn(|i| values[first + i]) };
                let currents = [3, 9].map(|first| {
                    let (electric, magnetic) = (vector(first), vector(first + 3));
                    let flux = product(electric, magnetic);
                    power += 0.5 * (0..3).map(|i| flux[i] * normal[i]).sum::<f64>();
                    let [a, b, c] = product(normal, magnetic);
                    let [d, e, f] = product(electric, normal);
                    [a, b, c, d, e, f]
                });
                sources.push(Source {
                    position: vector(0),
                    currents,
                });
            }
        }
        for mirror in &self.mirrors {
            let images: Vec<Source> = sources
                .iter()
                .map(|source| {
                    let mut position = source.position;
                    position[mirror.axis] *= -1.0;
                    let flip = |values: &[f64; 6]| {
                        std::array::from_fn(|i| {
                            let is_magnetic = i >= 3;
                            let is_across = i % 3 == mirror.axis;
                            let is_flipped = is_magnetic != is_across;
                            values[i]
                                * if is_flipped {
                                    -mirror.sign
                                } else {
                                    mirror.sign
                                }
                        })
                    };
                    Source {
                        position,
                        currents: source.currents.each_ref().map(flip),
                    }
                })
                .collect();
            sources.extend(images);
            if mirror.is_symmetry {
                power *= 2.0;
            }
        }
        if self.is_axisymmetric {
            // The sum over equal angles converges quickly beyond the number of waves.
            let count = (self.wavenumber * self.size).ceil() as usize + 16;
            sources = sources
                .iter()
                .flat_map(|source| {
                    (0..count).map(move |step| {
                        let angle = TAU * step as f64 / count as f64;
                        let (sin, cos) = angle.sin_cos();
                        // From the radial direction and around the axis to x and y.
                        let turn = |values: &[f64], i: usize| match i {
                            0 => cos * values[0] - sin * values[1],
                            1 => sin * values[0] + cos * values[1],
                            _ => values[2],
                        };
                        let part = |values: &[f64; 6]| {
                            std::array::from_fn(|i| {
                                turn(&values[i / 3 * 3..], i % 3) / count as f64
                            })
                        };
                        Source {
                            position: std::array::from_fn(|i| turn(&source.position, i)),
                            currents: source.currents.each_ref().map(part),
                        }
                    })
                })
                .collect();
        }
        Ok((sources, power.abs()))
    }

    /// Whether waves cannot get there.
    fn is_behind(&self, direction: Point) -> bool {
        let mut grounds = self.mirrors.iter().filter(|mirror| !mirror.is_symmetry);
        grounds.any(|mirror| direction[mirror.axis] * mirror.side < -1e-9)
    }

    /// The power per angle in a direction in space with a length of one.
    fn intensity(&self, sources: &[Source], direction: Point) -> f64 {
        if self.is_behind(direction) {
            return 0.0;
        }
        // Real and imaginary parts of the integrals of the currents.
        let mut sums = [[0.0; 6]; 2];
        for source in sources {
            let way: f64 = (0..3).map(|i| direction[i] * source.position[i]).sum();
            let (sin, cos) = (self.wavenumber * way).sin_cos();
            let [real, imaginary] = &source.currents;
            for i in 0..6 {
                sums[0][i] += cos * real[i] - sin * imaginary[i];
                sums[1][i] += sin * real[i] + cos * imaginary[i];
            }
        }
        let squares = sums.iter().map(|sum| {
            let along: f64 = (0..3).map(|i| direction[i] * sum[i]).sum();
            let field = |i: usize| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                let turned = direction[j] * sum[3 + k] - direction[k] * sum[3 + j];
                self.impedance * (sum[i] - along * direction[i]) - turned
            };
            (0..3).map(|i| field(i).powi(2)).sum::<f64>()
        });
        let factor = match self.dimension {
            2 if !self.is_axisymmetric => self.wavenumber / (16.0 * PI),
            _ => self.wavenumber.powi(2) / (32.0 * PI * PI),
        };
        factor / self.impedance * squares.sum::<f64>()
    }

    /// The largest intensity of all directions.
    fn largest(&self, sources: &[Source]) -> f64 {
        // The pattern has no finer details than the waves across the surface allow.
        let count = (2.0 * self.wavenumber * self.size).max(36.0).ceil();
        let step = PI / count;
        let is_flat = self.dimension == 2 && !self.is_axisymmetric;
        let value = |[above, around]: [f64; 2]| {
            let (sin, cos) = above.sin_cos();
            let direction = match is_flat {
                true => [cos, sin, 0.0],
                false => [sin * around.cos(), sin * around.sin(), cos],
            };
            self.intensity(sources, direction)
        };
        let mut starts = Vec::new();
        for i in 0..=(count as usize) * if is_flat { 2 } else { 1 } {
            let above = i as f64 * step;
            let turns = match self.dimension {
                3 => (2.0 * count * above.sin()).ceil().max(1.0),
                _ => 1.0,
            };
            let turn = |j: usize| [above, TAU * j as f64 / turns];
            starts.extend((0..turns as usize).map(turn));
        }
        let values = map(starts.len(), |index| value(starts[index]));
        let pairs = starts.into_iter().zip(values);
        let best = pairs.max_by(|a, b| a.1.total_cmp(&b.1));
        let (mut place, mut largest) = best.expect("there are directions");
        let mut step = 0.5 * step;
        while step > 1e-5 {
            let moves = [[step, 0.0], [-step, 0.0], [0.0, step], [0.0, -step]];
            let moves = &moves[..if self.dimension == 3 { 4 } else { 2 }];
            let tries = moves.iter().map(|[a, b]| {
                let place = [place[0] + a, place[1] + b];
                (place, value(place))
            });
            let best = tries.max_by(|a, b| a.1.total_cmp(&b.1));
            match best.filter(|(_, value)| *value > largest) {
                Some(better) => (place, largest) = better,
                None => step *= 0.5,
            }
        }
        largest
    }

    /// The intensity that the power would have if it were the same in all directions.
    fn mean(&self, power: f64) -> f64 {
        match self.dimension {
            2 if !self.is_axisymmetric => power / TAU,
            _ => power / (2.0 * TAU),
        }
    }

    /// Converts the components for the axes of the model to a direction in space.
    fn direction(&self, components: Point) -> Point {
        let size = components.iter().map(|x| x * x).sum::<f64>().sqrt();
        let [x, y, z] = components.map(|value| value / size);
        match self.is_axisymmetric {
            true => [x, 0.0, y],
            false => [x, y, z],
        }
    }

    /// The value in a direction, or the largest one of all.
    ///
    /// For waves without a field for the imaginary part, the state must be that at phase zero.
    pub fn evaluate(
        &self,
        problem: &Problem,
        state: &State,
        direction: Option<Point>,
        kind: FarValue,
    ) -> Result<f64, weakform_fem::Error> {
        let (sources, power) = self.sources(problem, state)?;
        let intensity = match direction {
            Some(direction) => self.intensity(&sources, self.direction(direction)),
            None => self.largest(&sources),
        };
        let directivity = intensity / self.mean(power);
        Ok(match kind {
            FarValue::Directivity => directivity,
            FarValue::Decibel => 10.0 * directivity.log10(),
            FarValue::Intensity => intensity,
        })
    }

    /// The directivities in several directions, without those that waves cannot reach.
    ///
    /// Zeros would be infinitely far below the other values and are therefore limited.
    pub fn decibels(
        &self,
        problem: &Problem,
        state: &State,
        directions: &[Point],
    ) -> Result<Vec<Option<f64>>, weakform_fem::Error> {
        let (sources, power) = self.sources(problem, state)?;
        let directions: Vec<Point> = directions.iter().map(|&d| self.direction(d)).collect();
        let values = map(directions.len(), |index| {
            self.intensity(&sources, directions[index])
        });
        let values: Vec<f64> = values
            .iter()
            .map(|value| 10.0 * (value / self.mean(power)).log10())
            .collect();
        let limit = values.iter().copied().fold(f64::NEG_INFINITY, f64::max) - DEPTH;
        let pairs = directions.iter().zip(values);
        Ok(pairs
            .map(|(&direction, value)| (!self.is_behind(direction)).then(|| value.max(limit)))
            .collect())
    }
}
