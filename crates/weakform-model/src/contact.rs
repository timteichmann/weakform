//! Conditions that let two sides of an interface differ.

use std::collections::BTreeSet;

use weakform_fem::{Field, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::physics::{Active, Body, StudyKind, boundaries, conditions};
use crate::setup::{ContactCheck, Setup, Target};

/// A contact of solids that slide on each other by any distance.
pub(crate) struct SlidingContact {
    /// The line of the section that describes it.
    line: usize,
    /// The boundaries of that section.
    boundaries: Vec<BoundaryId>,
    interface: Interface,
}

/// The interfaces that an entry applies to, with a physics on both sides.
pub(crate) fn interfaces(
    setup: &Setup<'_>,
    entry: &Entry,
    target: &Target,
    domains: &[DomainId],
) -> Result<Vec<(BoundaryId, [DomainId; 2])>, ModelError> {
    let mut interfaces = Vec::new();
    let mesh = setup.problem.mesh();
    for &id in boundaries(entry, target)? {
        let name = &mesh.boundary_names()[id.0];
        let mut pair: Option<[DomainId; 2]> = None;
        for facet in mesh.boundary_facets().iter().filter(|f| f.boundary == id) {
            let mut sides: Vec<DomainId> = mesh
                .facet_sides(facet)
                .map(|(cell, _)| mesh.cell_domain(cell))
                .collect();
            sides.sort_unstable_by_key(|domain| domain.0);
            let sides: [DomainId; 2] = match <[DomainId; 2]>::try_from(sides) {
                Ok([a, b]) if a != b && domains.contains(&a) && domains.contains(&b) => [a, b],
                _ => {
                    let message = format!(
                        "Boundary \"{name}\": domains with this physics required on both sides"
                    );
                    return Err(entry.error(message));
                }
            };
            if pair.is_some_and(|pair| pair != sides) {
                let message =
                    format!("Boundary \"{name}\": several domain pairs, separate names required");
                return Err(entry.error(message));
            }
            pair = Some(sides);
        }
        interfaces.extend(pair.map(|pair| (id, pair)));
    }
    Ok(interfaces)
}

/// Lets a quantity jump at interfaces, with an exchange in proportion to the jump.
///
/// Returns the interfaces with the coefficients.
pub(crate) fn add_barrier(
    setup: &mut Setup<'_>,
    entry: &Entry,
    target: &Target,
    (field, domains): (Field, &[DomainId]),
    coefficient: &Expr,
) -> Result<Vec<Interface>, ModelError> {
    let interfaces = find_interfaces(setup, entry, target, domains, None)?;
    setup.problem.separate(field, boundaries(entry, target)?);
    for interface in &interfaces {
        add_exchange(&mut setup.problem, interface, coefficient, field);
    }
    Ok(interfaces)
}

/// Like [`interfaces`], including those between solids that slide on each other.
///
/// The latter are only those of the section at `line`, if it is given.
fn find_interfaces(
    setup: &Setup<'_>,
    entry: &Entry,
    target: &Target,
    domains: &[DomainId],
    line: Option<usize>,
) -> Result<Vec<Interface>, ModelError> {
    let ids = boundaries(entry, target)?;
    let sliding = setup.sliding.iter();
    let sliding = sliding.filter(|contact| line.is_none_or(|line| line == contact.line));
    let sliding = sliding.filter(|contact| contact.boundaries.iter().any(|id| ids.contains(id)));
    let mut found = Vec::new();
    let mut rest = ids.to_vec();
    for contact in sliding {
        if !contact.boundaries.iter().all(|id| ids.contains(id)) {
            let message = "All or no boundaries of the solid contact must be selected";
            return Err(entry.error(message));
        }
        if contact
            .interface
            .sides
            .iter()
            .any(|(_, side)| !domains.contains(side))
        {
            return Err(entry.error("This physics required in both solids"));
        }
        rest.retain(|id| !contact.boundaries.contains(id));
        found.push(contact.interface.clone());
    }
    let rest = interfaces(setup, entry, &Target::Boundaries(rest), domains)?;
    let rest = rest
        .into_iter()
        .map(|(id, sides)| Interface::new(id, sides));
    found.extend(rest);
    Ok(found)
}

/// The boundaries sorted by the domain with the solid that they belong to.
fn by_domain(
    setup: &Setup<'_>,
    entry: &Entry,
    ids: &[BoundaryId],
    solid: &Active<'_>,
) -> Result<Vec<(DomainId, Vec<Region>)>, ModelError> {
    let mut found: Vec<(DomainId, Vec<Region>)> = Vec::new();
    for &id in ids {
        let mesh = setup.problem.mesh();
        let facets = mesh.boundary_facets().iter().filter(|f| f.boundary == id);
        let sides = facets.flat_map(|facet| mesh.facet_sides(facet));
        let sides = sides.map(|(cell, _)| mesh.cell_domain(cell));
        let sides: BTreeSet<usize> = sides
            .filter(|side| solid.domains.contains(side))
            .map(|side| side.0)
            .collect();
        let mut sides = sides.into_iter().map(DomainId);
        let (Some(domain), None) = (sides.next(), sides.next()) else {
            let name = &mesh.boundary_names()[id.0];
            let message = format!("Boundary \"{name}\": outer surface of a single solid required");
            return Err(entry.error(message));
        };
        let region = Region::Side(id, domain);
        match found.iter_mut().find(|(other, _)| *other == domain) {
            Some((_, regions)) => regions.push(region),
            None => found.push((domain, vec![region])),
        }
    }
    Ok(found)
}

/// Finds the solids that may slide on each other by any distance.
///
/// Has to happen before conditions of other physics refer to these contacts.
pub(crate) fn find_sliding(setup: &mut Setup<'_>, solid: &Active<'_>) -> Result<(), ModelError> {
    let dimension = setup.problem.dimension();
    let is_large = solid.section.get("large_deformation").is_some();
    for (section, target) in conditions(setup, "solid")? {
        let mut pairs = Vec::new();
        let own;
        if let Some(entry) = section.get("contact_with") {
            if section.get("contact").is_some() {
                return Err(entry.error("Not compatible with \"contact\""));
            }
            if dimension == 1 {
                return Err(entry.error("2D or 3D model required"));
            }
            let others = setup.boundary_list(entry)?;
            let ids = boundaries(entry, &target)?;
            for a in by_domain(setup, entry, ids, solid)? {
                for b in by_domain(setup, entry, &others, solid)? {
                    if a.0 == b.0 {
                        return Err(entry.error("Surfaces of different solids required"));
                    }
                    pairs.push([a.1.clone(), b.1]);
                }
            }
            own = ids.to_vec();
        } else if let Some(entry) = section.get("contact").filter(|_| is_large && dimension > 1) {
            for (id, domains) in interfaces(setup, entry, &target, &solid.domains)? {
                pairs.push(domains.map(|domain| vec![Region::Side(id, domain)]));
            }
            own = boundaries(entry, &target)?.to_vec();
        } else {
            continue;
        }
        let gap = read_gap(setup, section)?;
        // Written as if nothing moved, since it is converted if deformations are large.
        let (mut distance, displacement) = (gap.clone(), solid.field);
        for axis in 0..dimension {
            let mut way = Expr::symbol(Symbol::Offset(axis));
            if !is_large {
                way = way + displacement.neighbor(axis) - displacement.value(axis);
            }
            distance = distance + way * Expr::normal(axis);
        }
        if is_large {
            distance = distance.substitute(&|symbol| match symbol {
                Symbol::Coordinate(axis) if axis < dimension => {
                    Some(Expr::coordinate(axis) - displacement.value(axis))
                }
                _ => None,
            });
        }
        for [a, b] in pairs {
            let index = setup.problem.add_meeting(displacement, [&a, &b]);
            let interface = Interface::of_meeting(&setup.problem, index, &distance);
            setup.sliding.push(SlidingContact {
                line: section.line,
                boundaries: own.clone(),
                interface,
            });
        }
    }
    Ok(())
}

fn read_gap(setup: &Setup<'_>, section: &Section) -> Result<Expr, ModelError> {
    match section.get("gap") {
        Some(entry) => entry.formula(&setup.given),
        None => Ok(0.0.into()),
    }
}

/// The stress and Young's modulus of a solid in a domain.
pub(crate) type Stiff = (DomainId, Tensor, Expr);

/// Adds contact if a section below `[solid]` asks for it.
pub(crate) fn read_contact(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    section: &Section,
    target: &Target,
    body: &Body,
    study: StudyKind,
) -> Result<bool, ModelError> {
    let entry = if let Some(entry) = section.get("contact") {
        entry.switch()?;
        entry
    } else if let Some(entry) = section.get("contact_with") {
        entry
    } else {
        return Ok(false);
    };
    let is_harmonic = matches!(study, StudyKind::Harmonic(_));
    if is_harmonic && !setup.has_operating_point {
        return Err(entry.error("Frequency-domain study: \"operating_point\" in [study] required"));
    }
    if matches!(study, StudyKind::Buckling) {
        // The turning of pressed surfaces would matter as well.
        return Err(entry.error("Not available for buckling"));
    }
    let gap = read_gap(setup, section)?;
    let friction = match section.get("friction") {
        Some(entry) => Some(entry.formula(&setup.given)?),
        None => None,
    };
    let has_energy = is_harmonic || matches!(study, StudyKind::Modes);
    if let Some(entry) = section.get("friction").filter(|_| has_energy) {
        return Err(entry.error("Not available for modes or \"frequency\""));
    }
    setup
        .problem
        .separate(solid.field, boundaries(entry, target)?);
    let deformation = body.deformation.as_ref();
    let interfaces = find_interfaces(setup, entry, target, &solid.domains, Some(section.line))?;
    if let Some(pressure) = setup.contact_pressure.clone() {
        let mesh = setup.problem.mesh();
        let mut regions = Vec::new();
        for &id in boundaries(entry, target)? {
            // Both sides of an interface have the same pressure.
            let facet = mesh.boundary_facets().iter().find(|f| f.boundary == id);
            let side = facet.and_then(|facet| mesh.facet_sides(facet).next());
            regions.extend(side.map(|(cell, _)| {
                let region = Region::Side(id, mesh.cell_domain(cell));
                let shapes = &setup.shapes;
                let pressure = shapes.with_normals(&setup.problem, region, &pressure);
                (region, pressure)
            }));
        }
        setup.contacts.push(ContactCheck {
            name: section.name(),
            pressure: regions,
        });
    }
    for interface in interfaces {
        let materials = interface.sides.map(|(_, domain)| {
            let mut found = body.materials.iter().filter(|(other, ..)| *other == domain);
            let (_, stress, stiffness) = found.next().expect("the solid is active on both sides");
            let stress = match deformation {
                Some(deformation) => deformation.true_stress(stress),
                None => stress.clone(),
            };
            (stress, stiffness)
        });
        let contact = Contact {
            interface: &interface,
            displacement: solid.field,
            materials: materials
                .each_ref()
                .map(|(stress, stiffness)| (stress, *stiffness)),
            deformation,
            gap: &gap,
            friction: friction.as_ref(),
            is_incremental: matches!(study, StudyKind::Transient),
            has_energy,
        };
        contact.add(&mut setup.problem);
    }
    Ok(true)
}
