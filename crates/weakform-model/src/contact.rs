//! Conditions that let two sides of an interface differ.

use weakform_fem::Field;
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::*;
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::physics::{Active, StudyKind, boundaries};
use crate::setup::{Setup, Target};

/// An interface with the domains on both sides.
pub(crate) type Interface = (BoundaryId, [DomainId; 2]);

/// The interfaces that an entry applies to, with a physics on both sides.
pub(crate) fn interfaces(
    setup: &Setup<'_>,
    entry: &Entry,
    target: &Target,
    domains: &[DomainId],
) -> Result<Vec<Interface>, ModelError> {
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
                        "\"{name}\" is not everywhere between two domains with this physics"
                    );
                    return Err(entry.error(message));
                }
            };
            if pair.is_some_and(|pair| pair != sides) {
                let message =
                    format!("\"{name}\" separates several pairs of domains; use different names");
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
    let interfaces = interfaces(setup, entry, target, domains)?;
    for &(id, sides) in &interfaces {
        setup.problem.separate(field, &[id]);
        add_exchange(&mut setup.problem, id, sides, coefficient, field);
    }
    Ok(interfaces)
}

/// The stress and Young's modulus of a solid in a domain.
pub(crate) type Stiff = (DomainId, Tensor, Expr);

/// Adds contact if a section below `[solid]` asks for it.
pub(crate) fn read_contact(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    section: &Section,
    target: &Target,
    materials: &[Stiff],
    study: StudyKind,
) -> Result<bool, ModelError> {
    let Some(entry) = section.get("contact") else {
        return Ok(false);
    };
    entry.switch()?;
    if matches!(study, StudyKind::Harmonic(_)) {
        return Err(entry.error("is not possible with a single frequency"));
    }
    if let Some(entry) = solid.section.get("large_deformation") {
        return Err(entry.error("cannot be combined with \"contact\" so far"));
    }
    let gap = match section.get("gap") {
        Some(entry) => entry.formula(&setup.given)?,
        None => 0.0.into(),
    };
    let friction = match section.get("friction") {
        Some(entry) => Some(entry.formula(&setup.given)?),
        None => None,
    };
    for (id, domains) in interfaces(setup, entry, target, &solid.domains)? {
        setup.problem.separate(solid.field, &[id]);
        let sides = domains.map(|domain| {
            let mut found = materials.iter().filter(|(other, ..)| *other == domain);
            let (_, stress, stiffness) = found.next().expect("the solid is active on both sides");
            (domain, stress, stiffness)
        });
        let contact = Contact {
            boundary: id,
            displacement: solid.field,
            sides,
            gap: &gap,
            friction: friction.as_ref(),
            is_incremental: matches!(study, StudyKind::Transient),
        };
        contact.add(&mut setup.problem);
    }
    Ok(true)
}
