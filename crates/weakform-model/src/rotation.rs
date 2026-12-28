//! Sections `[rotation]` and `[sector.NAME]`: parts that turn, and models of one pole.

use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

use weakform_fem::{Coordinates, Field, Region, Track};
use weakform_mesh::{BoundaryId, DomainId, Point};
use weakform_physics::Joint;

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::Names;
use crate::periodic::names_of;
use crate::setup::Setup;

/// Differences of angles in radians that come from rounding.
const SMALL: f64 = 1e-6;

/// The part of a circle that a model describes.
struct Sector {
    angle: f64,
    is_opposite: bool,
}

/// Finds where a field continues after a rotation, and separates it at circles between
/// parts that turn.
pub(crate) fn create_joints(
    setup: &mut Setup<'_>,
    domains: &[DomainId],
    fields: &[Field],
) -> Result<Vec<Joint>, ModelError> {
    let mut joints = Vec::new();
    let rotation = setup.document.section("rotation");
    let sectors: Vec<&Section> = setup.document.subsections("sector").collect();
    let Some(first) = rotation.or(sectors.first().copied()) else {
        return Ok(joints);
    };
    let failed = |message: &str| Err(ModelError::new(first.line, message.to_owned()));
    if fields.is_empty() {
        return failed("[magnetic] required");
    }
    if setup.problem.dimension() != 2 || setup.problem.coordinates() != Coordinates::Cartesian {
        return failed("Planar 2D model required");
    }
    let mut sector: Option<Sector> = None;
    for section in sectors {
        let found = add_cuts(setup, section, domains, &mut joints)?;
        if let Some(sector) = &sector
            && ((sector.angle - found.angle).abs() > SMALL
                || sector.is_opposite != found.is_opposite)
        {
            let message = "All [sector] sections: same angle and sign required";
            return Err(ModelError::new(section.line, message));
        }
        sector = Some(found);
    }
    if let Some(section) = rotation {
        add_circle(setup, section, (domains, fields), sector, &mut joints)?;
    }
    Ok(joints)
}

/// Pairs of names that may be those of curves in a sketch, with the center of the rotation
/// between them. Their meshes only have to match for the torque to be exact, as it weighs
/// both cuts by the cells there.
pub(crate) fn sector_curves<'a>(
    document: &'a Document,
    names: &Names,
) -> Vec<([&'a str; 2], Point)> {
    let sections = document.subsections("sector");
    let curves = sections.filter_map(|section| {
        // Mistakes are reported later.
        let [x, y] = center_of(section, names).ok()?;
        Some((names_of(section)?, [x, y, 0.0]))
    });
    curves.collect()
}

fn center_of(section: &Section, names: &Names) -> Result<[f64; 2], ModelError> {
    let Some(entry) = section.get("center") else {
        return Ok([0.0; 2]);
    };
    let values = entry.numbers(names, 2)?;
    Ok([values[0], values[1]])
}

/// The domains next to a boundary in which the field exists, with the mean distance of
/// their cells there from a point.
fn sides_of(
    setup: &Setup<'_>,
    boundary: BoundaryId,
    active: &[DomainId],
    center: [f64; 2],
) -> Vec<(DomainId, f64)> {
    let mesh = setup.problem.mesh();
    let mut sums = vec![(0.0, 0); mesh.domain_names().len()];
    for facet in mesh.boundary_facets() {
        if facet.boundary != boundary {
            continue;
        }
        for (cell, _) in mesh.facet_sides(facet) {
            let vertices = mesh.cell_vertices(cell);
            let distances = vertices.iter().map(|&vertex| {
                let [x, y, _] = mesh.vertices()[vertex];
                (x - center[0]).hypot(y - center[1])
            });
            let sum = &mut sums[mesh.cell_domain(cell).0];
            sum.0 += distances.sum::<f64>() / vertices.len() as f64;
            sum.1 += 1;
        }
    }
    let sums = sums.into_iter().enumerate().filter(|(_, sum)| sum.1 > 0);
    let sides = sums.map(|(domain, (sum, count))| (DomainId(domain), sum / f64::from(count)));
    sides
        .filter(|(domain, _)| active.contains(domain))
        .collect()
}

/// The corners of the facets of a boundary, relative to a point.
fn corners_of(setup: &Setup<'_>, boundary: BoundaryId, center: [f64; 2]) -> Vec<[f64; 2]> {
    let mesh = setup.problem.mesh();
    let facets = mesh.boundary_facets().iter();
    let facets = facets.filter(|facet| facet.boundary == boundary);
    let vertices: BTreeSet<usize> = facets
        .flat_map(|facet| {
            let corners = weakform_mesh::facet_vertices(2, facet.facet);
            corners.iter().map(|&i| mesh.cell_vertices(facet.cell)[i])
        })
        .collect();
    let places = vertices.into_iter().map(|vertex| mesh.vertices()[vertex]);
    places
        .map(|[x, y, _]| [x - center[0], y - center[1]])
        .collect()
}

/// Continues the field from one cut of a sector to the other one.
fn add_cuts(
    setup: &mut Setup<'_>,
    section: &Section,
    active: &[DomainId],
    joints: &mut Vec<Joint>,
) -> Result<Sector, ModelError> {
    let entry = section.require("boundaries")?;
    let ids = setup.boundary_list(entry)?;
    let [first, second] =
        <[BoundaryId; 2]>::try_from(ids).map_err(|_| entry.error("Two boundaries required"))?;
    let is_opposite = match section.get("antiperiodic") {
        Some(entry) => {
            entry.switch()?;
            true
        }
        None => false,
    };
    let center = center_of(section, &setup.given)?;
    let [a, b] = [first, second].map(|id| ends_of(&corners_of(setup, id, center)));
    let size = a[1][0];
    let is_same = |i: usize| (a[i][0] - b[i][0]).abs() < SMALL * size;
    let turn = |i: usize| (b[i][1] - a[i][1]).rem_euclid(TAU);
    // The angle of the center itself has no meaning.
    let is_turned = a[0][0] < SMALL * size || (turn(0) - turn(1)).abs() < SMALL;
    let angle = turn(1).min(TAU - turn(1));
    let count = (TAU / angle).round();
    if !(is_same(0) && is_same(1) && is_turned) || (count * angle - TAU).abs() > SMALL * count {
        return Err(entry.error(
            "Not a sector: boundaries must match after a rotation by 360 degrees over a whole number",
        ));
    }
    if is_opposite && count % 2.0 != 0.0 {
        return Err(entry.error("\"antiperiodic\": even number of sectors required"));
    }
    let sides = [first, second].map(|id| (id, sides_of(setup, id, active, center)));
    for &(one, _) in &sides[0].1 {
        for &(other, _) in &sides[1].1 {
            let regions = [Region::Side(first, one), Region::Side(second, other)];
            let index = add(setup, entry, center, &Track::Cut, regions)?;
            if setup.problem.is_meeting(index) {
                joints.push(Joint {
                    index,
                    domains: [one, other],
                    is_opposite,
                });
            }
        }
    }
    Ok(Sector { angle, is_opposite })
}

/// The distance and the angle of the points closest to and farthest from the center.
fn ends_of(places: &[[f64; 2]]) -> [[f64; 2]; 2] {
    let distance = |place: &&[f64; 2]| place[0].hypot(place[1]);
    let by_distance = |a: &&[f64; 2], b: &&[f64; 2]| distance(a).total_cmp(&distance(b));
    let polar = |place: Option<&[f64; 2]>| {
        let [x, y] = place.copied().unwrap_or_default();
        [x.hypot(y), y.atan2(x)]
    };
    [
        polar(places.iter().min_by(by_distance)),
        polar(places.iter().max_by(by_distance)),
    ]
}

fn add(
    setup: &mut Setup<'_>,
    entry: &Entry,
    center: [f64; 2],
    track: &Track,
    [first, second]: [Region; 2],
) -> Result<usize, ModelError> {
    let sides: [&[Region]; 2] = [&[first], &[second]];
    let index = setup.problem.add_turning(center, track, sides);
    index.map_err(|error| entry.error(error.to_string()))
}

/// Separates both sides of a circle and continues the field according to the angle.
fn add_circle(
    setup: &mut Setup<'_>,
    section: &Section,
    (active, fields): (&[DomainId], &[Field]),
    sector: Option<Sector>,
    joints: &mut Vec<Joint>,
) -> Result<(), ModelError> {
    let entry = section.require("boundaries")?;
    let ids = setup.boundary_list(entry)?;
    let center = center_of(section, &setup.given)?;
    let mut names = setup.given.clone();
    names.extend(setup.global_names.clone());
    let angle_entry = section.require("angle")?;
    let angle = angle_entry.formula(&names)? * (PI / 180.0);
    let is_outside = match section.get("outer") {
        Some(entry) => {
            entry.switch()?;
            true
        }
        None => false,
    };
    let first = joints.len();
    for &id in &ids {
        let name = setup.problem.mesh().boundary_names()[id.0].clone();
        let distances = corners_of(setup, id, center);
        let distances = distances.iter().map(|[x, y]| x.hypot(*y));
        let radius = distances.clone().sum::<f64>() / distances.len() as f64;
        if distances
            .clone()
            .any(|r| (r - radius).abs() > SMALL * radius)
        {
            return Err(entry.error(format!(
                "Boundary \"{name}\": circle around the center required"
            )));
        }
        let sides = sides_of(setup, id, active, center);
        let (inside, outside): (Vec<_>, Vec<_>) = sides
            .into_iter()
            .partition(|(_, distance)| *distance < radius);
        if inside.is_empty() || outside.is_empty() {
            let message = format!("Boundary \"{name}\": [magnetic] on both sides required");
            return Err(entry.error(message));
        }
        let (still, turning) = if is_outside {
            (&inside, &outside)
        } else {
            (&outside, &inside)
        };
        let is_opposite = sector.as_ref().is_some_and(|sector| sector.is_opposite);
        let parities: &[Option<bool>] = match is_opposite {
            true => &[Some(false), Some(true)],
            false => &[None],
        };
        for &(one, _) in still {
            for &(other, _) in turning {
                for &is_odd in parities {
                    let track = Track::Circle {
                        angle: angle.clone(),
                        sector: sector.as_ref().map(|sector| sector.angle),
                        is_odd,
                    };
                    let regions = [Region::Side(id, one), Region::Side(id, other)];
                    joints.push(Joint {
                        index: add(setup, angle_entry, center, &track, regions)?,
                        domains: [one, other],
                        is_opposite: is_odd == Some(true),
                    });
                }
            }
        }
    }
    let domains = turning_domains(setup, entry, &ids, (center, is_outside))?;
    for joint in &joints[first..] {
        setup.problem.set_turned_domains(joint.index, &domains);
    }
    for &field in fields {
        setup.problem.separate(field, &ids);
    }
    Ok(())
}

/// All domains on the side of the circles that turns.
fn turning_domains(
    setup: &Setup<'_>,
    entry: &Entry,
    circles: &[BoundaryId],
    (center, is_outside): ([f64; 2], bool),
) -> Result<Vec<DomainId>, ModelError> {
    let mesh = setup.problem.mesh();
    let corners = circles.iter().flat_map(|&id| corners_of(setup, id, center));
    let radius = corners.map(|[x, y]| x.hypot(y)).fold(0.0, f64::max);
    let mut is_turning: Vec<Option<bool>> = vec![None; mesh.domain_names().len()];
    for cell in 0..mesh.cell_count() {
        let vertices = mesh.cell_vertices(cell);
        let middle = vertices.iter().fold([0.0; 2], |[x, y], &vertex| {
            let [a, b, _] = mesh.vertices()[vertex];
            [x + a, y + b]
        });
        let [x, y] = middle.map(|x| x / vertices.len() as f64);
        let is_inside = (x - center[0]).hypot(y - center[1]) < radius;
        let domain = mesh.cell_domain(cell);
        let turns = is_inside != is_outside;
        if is_turning[domain.0].is_some_and(|other| other != turns) {
            let name = &mesh.domain_names()[domain.0];
            let message = format!("Domain \"{name}\": on both sides of the circle");
            return Err(entry.error(message));
        }
        is_turning[domain.0] = Some(turns);
    }
    let domains = is_turning.into_iter().enumerate();
    let domains = domains.filter(|(_, turns)| *turns == Some(true));
    Ok(domains.map(|(domain, _)| DomainId(domain)).collect())
}
