//! Heat radiation between surfaces.

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

use weakform_fem::{BoundaryId, DistantSource};
use weakform_mesh::{BoundaryFacet, Point, facet_vertices};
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
        if !setup.shapes.is_empty() {
            return failed("radiation between surfaces is not possible in moving regions so far");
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

/// The corners of a facet, as a piece of the circumference with axial symmetry.
fn outline(setup: &Setup<'_>, cell: usize, facet: usize) -> Vec<Point> {
    let mesh = setup.problem.mesh();
    let vertices = mesh.cell_vertices(cell);
    let corners = facet_vertices(mesh.dimension(), facet);
    let corners: Vec<Point> = corners
        .iter()
        .map(|&i| mesh.vertices()[vertices[i]])
        .collect();
    if !setup.is_axisymmetric() {
        return corners;
    }
    let (sin, cos) = (PI / SECTORS as f64).sin_cos();
    let at = |[r, z, _]: Point, side: f64| [r * cos, side * r * sin, z];
    let mut points = vec![at(corners[0], -1.0), at(corners[0], 1.0)];
    points.extend([at(corners[1], 1.0), at(corners[1], -1.0)]);
    points.dedup();
    points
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
    let mut patches = Vec::new();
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
        let corners = outline(setup, cell, side);
        let normal = if setup.is_axisymmetric() {
            // The one of the flat piece in the direction of the first axis.
            [normal[0], 0.0, normal[1]]
        } else {
            normal
        };
        let value = special.get(&facet.boundary).copied().or(general);
        let Some(value) = value else {
            return Err(ModelError::new(
                section.line,
                format!("needs an \"emissivity\" for \"{}\"", name(facet)),
            ));
        };
        facets.push((cell, side));
        patches.push(Patch { corners, normal });
        emissivities.push(value);
    }
    let count = patches.len();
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
    let obstacles: Vec<Vec<Point>> = blocking
        .map(|facet| outline(setup, facet.cell, facet.facet))
        .filter(|corners| dimension == 2 && !setup.is_axisymmetric() || corners.len() > 2)
        .collect();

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
    let flat: Vec<f64> = patches.iter().map(Patch::area).collect();
    let mut views = view_areas(space, &patches, &obstacles, &images);
    if surroundings.is_none() {
        let filled = filled_views(&views, &flat);
        let gap = |i: usize| (filled[i] - 1.0).abs();
        let worst = (0..count).max_by(|&a, &b| gap(a).total_cmp(&gap(b)));
        if let Some(worst) = worst.filter(|&i| gap(i) > LARGEST_GAP) {
            let facet = facets[worst];
            let mut all = mesh.boundary_facets().iter();
            let boundary = all.find(|f| mesh.facet_sides(f).any(|side| side == facet));
            let corners = &patches[worst].corners;
            let message = format!(
                "\"{}\" sees others in only {:.0} % of the directions near ({:.3e}, {:.3e}, \
                 {:.3e}); list all surfaces around it or give the temperature of the \
                 \"surroundings\"",
                boundary.map_or("", |facet| name(facet)),
                100.0 * filled[worst],
                corners[0][0],
                corners[0][1],
                corners[0][2],
            );
            return Err(ModelError::new(section.line, message));
        }
    }
    // Views are those of flat pieces. The exact areas make sure that all heat arrives.
    let mut areas = setup.problem.facet_areas(heat.field, &facets);
    if setup.is_axisymmetric() {
        areas.iter_mut().for_each(|area| *area /= SECTORS as f64);
    }
    balance_views(&mut views, &areas, surroundings.is_none());
    let absorbed = absorption(&views, &areas, &emissivities);
    let outside = surroundings.map_or(0.0, |t| STEFAN_BOLTZMANN * t.powi(4));

    setup.problem.add_distant_source(DistantSource {
        field: heat.field,
        facets,
        factors: absorbed.factors,
        constant: absorbed
            .environment
            .iter()
            .map(|part| part * outside)
            .collect(),
        emission: |temperature| {
            let cube = STEFAN_BOLTZMANN * temperature.powi(3);
            [cube * temperature, 4.0 * cube]
        },
        strengths: emissivities,
    });
    Ok(())
}
