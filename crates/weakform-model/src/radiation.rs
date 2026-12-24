//! Heat radiation between surfaces.

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

use weakform_fem::{BoundaryId, DistantSource, Exchange, Movement, Region};
use weakform_geometry::vector::{Point, cross, dot, norm, scale, sub};
use weakform_mesh::{BoundaryFacet, facet_vertices};
use weakform_physics::{
    Image, Patch, STEFAN_BOLTZMANN, absorption, balance_views, filled_views, view_areas,
};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::physics::{Active, StudyKind, boundaries};
use crate::setup::{Setup, Target};

/// Largest number of facets that exchange heat, since all of them are coupled.
const LARGEST_COUNT: usize = 5000;
/// Number of flat pieces that stand for a full circumference.
const SECTORS: usize = 48;
/// A closed space may miss this much of the view due to errors of the integration.
const LARGEST_GAP: f64 = 0.1;

/// Adds the exchange of heat described by sections like `[radiation.oven]`.
pub(crate) fn add_surface_radiation(
    setup: &mut Setup<'_>,
    heat: Option<&Active<'_>>,
    study: StudyKind,
) -> Result<(), ModelError> {
    if let Some(section) = setup.document.section("radiation") {
        let message = "expected a section with a name, like [radiation.oven]";
        return Err(ModelError::new(section.line, message));
    }
    for section in setup.document.subsections("radiation") {
        let failed = |message: &str| Err(ModelError::new(section.line, message));
        let Some(heat) = heat else {
            return failed("radiation needs the section [heat]");
        };
        if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
            return failed("radiation is not linear and needs a stationary study or one in time");
        }
        add_exchange(setup, heat, section)?;
    }
    Ok(())
}

fn emissivity(setup: &Setup<'_>, entry: &Entry) -> Result<f64, ModelError> {
    let value = entry.number(&setup.given)?;
    if (0.0..=1.0).contains(&value) {
        Ok(value)
    } else {
        Err(entry.error("must be between 0 and 1"))
    }
}

/// The corners of a facet.
fn corners(setup: &Setup<'_>, (cell, facet): (usize, usize)) -> Vec<Point> {
    let mesh = setup.problem.mesh();
    let vertices = mesh.cell_vertices(cell);
    let corners = facet_vertices(mesh.dimension(), facet).iter();
    corners.map(|&i| mesh.vertices()[vertices[i]]).collect()
}

/// A direction perpendicular to a facet, which side depends on the order of its corners.
fn perpendicular(corners: &[Point]) -> Point {
    let normal = match corners {
        [a, b] => cross(sub(*b, *a), [0.0, 0.0, 1.0]),
        [a, b, c] => cross(sub(*b, *a), sub(*c, *a)),
        _ => [1.0, 0.0, 0.0],
    };
    scale(normal, 1.0 / norm(normal))
}

/// What radiation in a space depends on besides the positions of its surfaces.
struct Space {
    dimension: usize,
    is_axisymmetric: bool,
    /// For each patch 1 or -1, depending on which side radiates.
    sides: Vec<f64>,
    emissivities: Vec<f64>,
    images: Vec<Image>,
    /// What black surroundings radiate per area. Without them, the space is closed.
    outside: Option<f64>,
    /// Names of the boundaries that the patches belong to.
    names: Vec<String>,
}

impl Space {
    /// The outline of a facet, as a piece of the circumference with axial symmetry.
    fn outline(&self, corners: &[Point]) -> Vec<Point> {
        if !self.is_axisymmetric {
            return corners.to_vec();
        }
        let (sin, cos) = (PI / SECTORS as f64).sin_cos();
        let at = |[r, z, _]: Point, side: f64| [r * cos, side * r * sin, z];
        let mut points = vec![at(corners[0], -1.0), at(corners[0], 1.0)];
        points.extend([at(corners[1], 1.0), at(corners[1], -1.0)]);
        points.dedup();
        points
    }

    /// What each patch absorbs of the radiation of the others. After their corners, those
    /// of facets follow that only block the view.
    fn exchange(&self, corners: &[Vec<Point>], areas: &[f64]) -> Result<Exchange, String> {
        let count = self.sides.len();
        let patches = corners.iter().zip(&self.sides).map(|(corners, side)| {
            let normal = scale(perpendicular(corners), *side);
            Patch {
                corners: self.outline(corners),
                normal: if self.is_axisymmetric {
                    // The one of the flat piece in the direction of the first axis.
                    [normal[0], 0.0, normal[1]]
                } else {
                    normal
                },
            }
        });
        let patches: Vec<Patch> = patches.collect();
        let obstacles = corners[count..].iter().map(|corners| self.outline(corners));
        let obstacles: Vec<Vec<Point>> = obstacles
            .filter(|corners| self.dimension == 2 || corners.len() > 2)
            .collect();
        let flat: Vec<f64> = patches.iter().map(Patch::area).collect();
        let mut views = view_areas(self.dimension, &patches, &obstacles, &self.images);
        if self.outside.is_none() {
            let filled = filled_views(&views, &flat);
            let gap = |i: usize| (filled[i] - 1.0).abs();
            let worst = (0..count).max_by(|&a, &b| gap(a).total_cmp(&gap(b)));
            if let Some(worst) = worst.filter(|&i| gap(i) > LARGEST_GAP) {
                let [x, y, z] = patches[worst].corners[0];
                return Err(format!(
                    "\"{}\" sees others in only {:.0} % of the directions near ({x:.3e}, \
                     {y:.3e}, {z:.3e}); list all surfaces around it or give the temperature of \
                     the \"surroundings\"",
                    self.names[worst],
                    100.0 * filled[worst],
                ));
            }
        }
        // Views are those of flat pieces. The exact areas make sure that all heat arrives.
        let mut areas = areas.to_vec();
        if self.is_axisymmetric {
            areas.iter_mut().for_each(|area| *area /= SECTORS as f64);
        }
        balance_views(&mut views, &areas, self.outside.is_none());
        let absorbed = absorption(&views, &areas, &self.emissivities);
        let outside = self.outside.unwrap_or(0.0);
        let constant = absorbed.environment.iter().map(|part| part * outside);
        Ok(Exchange {
            factors: absorbed.factors,
            constant: constant.collect(),
        })
    }
}

fn add_exchange(
    setup: &mut Setup<'_>,
    heat: &Active<'_>,
    section: &Section,
) -> Result<(), ModelError> {
    let surfaces = section.require("boundaries")?;
    let transparent = match section.get("domains") {
        Some(entry) => setup.domain_list(entry)?,
        None => Vec::new(),
    };
    let target = Target::Boundaries(setup.boundary_list(surfaces)?);
    let ids = boundaries(surfaces, &target)?.to_vec();
    let general = section.get("emissivity");
    let general = general.map(|entry| emissivity(setup, entry)).transpose()?;
    let mut special: HashMap<BoundaryId, f64> = HashMap::new();
    for part in setup.document.sections_below(&section.path) {
        let Target::Boundaries(targets) = setup.target(part)? else {
            let message = "is only possible for boundaries";
            return Err(ModelError::new(part.line, message));
        };
        let value = emissivity(setup, part.require("emissivity")?)?;
        for id in targets {
            if !ids.contains(&id) {
                let message = format!(
                    "the boundary is not listed in \"boundaries\" of [{}]",
                    section.name()
                );
                return Err(ModelError::new(part.line, message));
            }
            special.insert(id, value);
        }
    }
    let surroundings = section.get("surroundings");
    let surroundings = surroundings.map(|e| e.positive(&setup.given)).transpose()?;

    // The facets, seen from the side that is not transparent if possible.
    let mesh = setup.problem.mesh();
    let dimension = mesh.dimension();
    let is_solid = |cell: usize| {
        let domain = mesh.cell_domain(cell);
        heat.domains.contains(&domain) && !transparent.contains(&domain)
    };
    let name = |facet: &BoundaryFacet| &mesh.boundary_names()[facet.boundary.0];
    let mut facets = Vec::new();
    let mut names = Vec::new();
    let mut outlines = Vec::new();
    let mut directions = Vec::new();
    let mut moving = Vec::new();
    let mut growth = Vec::new();
    let mut emissivities = Vec::new();
    let mut listed = HashSet::new();
    for facet in mesh.boundary_facets() {
        if !ids.contains(&facet.boundary) || !listed.insert((facet.cell, facet.facet)) {
            continue;
        }
        let failed = |message: String| Err(ModelError::new(surfaces.line, message));
        let sides: Vec<(usize, usize)> = mesh.facet_sides(facet).collect();
        let solid: Vec<_> = sides.iter().filter(|(cell, _)| is_solid(*cell)).collect();
        let clear = sides
            .iter()
            .find(|(cell, _)| transparent.contains(&mesh.cell_domain(*cell)));
        if solid.len() == 2 {
            return failed(format!(
                "\"{}\" has heat conduction on both sides; radiation needs an empty side or \
                 one in \"domains\"",
                name(facet)
            ));
        }
        if clear.is_none() && !transparent.is_empty() {
            let message = format!("\"{}\" does not touch the \"domains\"", name(facet));
            return failed(message);
        }
        let Some(&(cell, side)) = solid.first().copied().or(clear) else {
            return failed(format!("there is no [heat] at \"{}\"", name(facet)));
        };
        if !heat.domains.contains(&mesh.cell_domain(cell)) {
            return failed(format!("there is no [heat] at \"{}\"", name(facet)));
        }
        // Towards the empty or transparent side.
        let normal = match clear {
            Some(&(cell, side)) => mesh.facet_normal(cell, side).0.map(|x| -x),
            None => mesh.facet_normal(cell, side).0,
        };
        let corners = corners(setup, (cell, side));
        // It stays on its side of the facet in any movement.
        directions.push(dot(perpendicular(&corners), normal).signum());
        let domain = mesh.cell_domain(cell);
        let displacement = setup.shapes.displacement(domain);
        growth.push(displacement.map(|_| {
            let region = Region::Boundary(facet.boundary);
            setup.shapes.growth(&setup.problem, region, domain)
        }));
        moving.push((cell, side, displacement));
        outlines.push(corners);
        names.push(name(facet).clone());
        let value = special.get(&facet.boundary).copied().or(general);
        let Some(value) = value else {
            return Err(ModelError::new(
                section.line,
                format!("needs an \"emissivity\" for \"{}\"", name(facet)),
            ));
        };
        facets.push((cell, side));
        emissivities.push(value);
    }
    let count = facets.len();
    let largest = if setup.is_axisymmetric() {
        LARGEST_COUNT / 4
    } else {
        LARGEST_COUNT
    };
    if count > largest {
        let message = format!(
            "there are {count} facets, but at most {largest} can exchange heat; use a coarser \
             mesh there"
        );
        return Err(ModelError::new(surfaces.line, message));
    }
    if dimension == 1 && count != 2 {
        let message = "radiation in one dimension needs two boundaries";
        return Err(ModelError::new(surfaces.line, message));
    }

    // Other surfaces only block the view.
    let blocking = mesh.boundary_facets().iter().filter(|facet| {
        let sides = mesh.facet_sides(facet);
        let is_clear: Vec<bool> = sides
            .map(|(cell, _)| transparent.contains(&mesh.cell_domain(cell)))
            .collect();
        let is_outside = if transparent.is_empty() {
            is_clear.len() == 1
        } else {
            is_clear.len() == 2 && is_clear[0] != is_clear[1]
        };
        is_outside && !listed.contains(&(facet.cell, facet.facet))
    });
    for facet in blocking {
        // Both sides move together, but only one of them may tell how.
        let sides = mesh.facet_sides(facet).map(|(cell, side)| {
            let displacement = setup.shapes.displacement(mesh.cell_domain(cell));
            (cell, side, displacement)
        });
        let movement = sides.into_iter().find(|(_, _, field)| field.is_some());
        let place = movement.unwrap_or((facet.cell, facet.facet, None));
        moving.push(place);
        outlines.push(corners(setup, (place.0, place.1)));
    }

    let mut images = vec![Image::SAME];
    let reflect = |images: &mut Vec<Image>, mirror: Image| {
        let copies: Vec<Image> = images.iter().map(|image| mirror.after(image)).collect();
        images.extend(copies);
    };
    for (index, axis) in setup.axes().iter().enumerate() {
        let Some(entry) = section.get(&format!("mirror_{axis}")) else {
            continue;
        };
        let position = entry.number(&setup.given)?;
        let axis = match (setup.is_axisymmetric(), index) {
            (true, 0) => return Err(entry.error("there is no mirror at a distance from the axis")),
            (true, _) => 2,
            _ => index,
        };
        reflect(&mut images, Image::mirror(axis, position));
    }
    let mut space = dimension;
    if setup.is_axisymmetric() {
        space = 3;
        let turns = (0..SECTORS).map(|i| Image::turn(2.0 * PI * i as f64 / SECTORS as f64));
        images = turns
            .flat_map(|turn| images.iter().map(move |image| turn.after(image)))
            .collect();
    }
    let areas = setup.problem.facet_areas(heat.field, &facets);
    let space = Space {
        dimension: space,
        is_axisymmetric: setup.is_axisymmetric(),
        sides: directions,
        emissivities: emissivities.clone(),
        images,
        outside: surroundings.map(|t| STEFAN_BOLTZMANN * t.powi(4)),
        names,
    };
    let exchange = space.exchange(&outlines, &areas);
    let exchange = exchange.map_err(|message| ModelError::new(section.line, message))?;
    let is_moving = moving.iter().any(|(_, _, field)| field.is_some());
    setup.problem.add_distant_source(DistantSource {
        field: heat.field,
        facets,
        exchange,
        movement: is_moving.then(|| Movement {
            facets: moving,
            growth,
            views: Box::new(move |corners, areas| space.exchange(corners, areas)),
        }),
        emission: |temperature| {
            let cube = STEFAN_BOLTZMANN * temperature.powi(3);
            [cube * temperature, 4.0 * cube]
        },
        strengths: emissivities,
    });
    Ok(())
}
