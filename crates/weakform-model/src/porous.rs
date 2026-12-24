//! The section `[porous]`: flow through the pores of a material.

use weakform_fem::{Element, Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::*;
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::physics::{
    Active, Initial, Stream, boundaries, conditions, create, no_condition, prescribe, read_initial,
    shared, touching_domains,
};
use crate::setup::{Setup, Target};

/// Biot's coefficient of a material that is much softer than its grains.
const DEFAULT_BIOT_COEFFICIENT: f64 = 1.0;

pub(crate) fn create_porous<'a>(
    setup: &mut Setup<'a>,
    is_deformable: bool,
) -> Result<Option<Active<'a>>, ModelError> {
    // While a solid does not yield to the fluid yet, only an element of lower
    // order than that of the displacement gives smooth pressures.
    let element = if is_deformable {
        Element::Linear
    } else {
        Element::Quadratic
    };
    let porous = create(setup, "porous", "pore_pressure", element, |_| 1)?;
    if let Some(porous) = &porous {
        setup.define_unknown("pp", porous.field, 0)?;
    }
    Ok(porous)
}

pub(crate) fn biot_coefficient(setup: &Setup<'_>, domain: DomainId) -> Result<Expr, ModelError> {
    let given = setup.optional_property(domain, "biot_coefficient")?;
    Ok(given.unwrap_or(DEFAULT_BIOT_COEFFICIENT.into()))
}

/// Whether the mass of the fluid is in balance instead of its volume.
pub(crate) fn is_compressible(porous: &Active<'_>) -> Result<bool, ModelError> {
    match porous.section.get("compressible") {
        Some(entry) => entry.switch().map(|()| true),
        None => Ok(false),
    }
}

/// The density in the balance of the fluid, which is that of the volume if this is 1.
fn balanced_density(
    setup: &Setup<'_>,
    porous: &Active<'_>,
    domain: DomainId,
) -> Result<Expr, ModelError> {
    if is_compressible(porous)? {
        setup.property(domain, "fluid_density")
    } else {
        Ok(1.0.into())
    }
}

/// Adds the flow through pores and returns its velocity in each domain.
pub(crate) fn add_porous(
    setup: &mut Setup<'_>,
    porous: &Active<'_>,
    (solid, heat): (Option<&Active<'_>>, Option<&Active<'_>>),
    free_flow: Option<&Active<'_>>,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<Vec<Stream>, ModelError> {
    let pressure = porous.field;
    let dimension = setup.problem.dimension();
    let gravity = match porous.section.get("gravity") {
        Some(entry) => Some(entry.formulas(&setup.names, dimension)?),
        None => None,
    };
    let is_compressible = is_compressible(porous)?;
    if let Some(domain) = solid.and_then(|solid| shared(setup, porous, &solid.domains))
        && is_compressible
    {
        let message =
            format!("\"compressible\" is not possible with [solid] in \"{domain}\" so far");
        return Err(ModelError::new(porous.section.line, message));
    }
    let mut velocities = Vec::new();
    for &domain in &porous.domains {
        let region = Region::Domain(domain);
        let permeability = setup.property(domain, "permeability")?;
        let mobility = permeability / setup.property(domain, "viscosity")?;
        let weight = match &gravity {
            Some(gravity) => {
                let density = setup.property(domain, "fluid_density")?;
                gravity.iter().map(|g| &density * g).collect()
            }
            None => Vec::new(),
        };
        let velocity = seepage_velocity(&setup.problem, pressure, &mobility, &weight);
        let density = balanced_density(setup, porous, domain)?;
        let flux: Vec<Expr> = velocity.iter().map(|v| v * &density).collect();
        add_porous_flow(&mut setup.problem, region, pressure, &flux);
        velocities.push((domain, velocity));
        if !has_rates {
            continue;
        }
        if let Some(storage) = setup.optional_property(domain, "storage")? {
            let storage = storage * &density;
            add_storage(&mut setup.problem, region, pressure, &storage);
        }
        if is_compressible {
            // The mass in the pores also changes with their pressure and temperature.
            let porosity = setup.property(domain, "porosity")?;
            let fields = heat.map(|heat| heat.field);
            let fields = fields.into_iter().chain([pressure]);
            let growth = sum(fields.map(|field| rate_of(&density, field, dimension)));
            let slot = pressure.value_slot(0);
            setup.problem.add_term(region, slot, porosity * growth);
        }
        // The equations of the solid take care of this for large deformations.
        if let Some(solid) = solid.filter(|solid| solid.domains.contains(&domain))
            && solid.section.get("large_deformation").is_none()
        {
            let coefficient = biot_coefficient(setup, domain)?;
            add_consolidation(
                &mut setup.problem,
                region,
                pressure,
                solid.field,
                &coefficient,
            );
        }
    }
    let velocity = setup.piecewise_vector(&velocities);
    setup.define_vector("w", &velocity)?;
    setup.output("seepage_velocity", velocity);
    read_initial(setup, porous, initial)?;
    if let Some(flow) = free_flow {
        add_contacts(setup, flow, porous, pressure)?;
    }
    for (section, target) in conditions(setup, "porous")? {
        let mut any = false;
        if let Some(entry) = section.get("pressure") {
            any = true;
            let value = Some(entry.formula(&setup.given)?);
            prescribe(
                setup,
                porous,
                section,
                boundaries(entry, &target)?,
                &[value],
            )?;
        }
        for (key, is_boundary) in [("inflow", true), ("source", false)] {
            let Some(entry) = section.get(key) else {
                continue;
            };
            any = true;
            if is_boundary != matches!(target, Target::Boundaries(_)) {
                let place = if is_boundary { "boundary" } else { "domain" };
                return Err(entry.error(format!("is only possible in a {place}")));
            }
            let (regions, names) = setup.load_regions(section, &target, &porous.domains)?;
            let supply = entry.formula(&names)?;
            for region in regions {
                add_source(&mut setup.problem, region, pressure, &supply);
            }
        }
        if !any {
            return Err(no_condition(section, "pressure, inflow and source"));
        }
    }
    let streams = velocities.into_iter();
    Ok(streams
        .map(|(domain, velocity)| Stream {
            domain,
            velocity,
            is_seeping: true,
        })
        .collect())
}

/// Connects a free flow with the flow through pores where they touch.
fn add_contacts(
    setup: &mut Setup<'_>,
    flow: &Active<'_>,
    porous: &Active<'_>,
    pressure: Field,
) -> Result<(), ModelError> {
    let contacts = touching_domains(setup, &flow.domains, &porous.domains);
    for (index, &(boundary, fluid, material)) in contacts.iter().enumerate() {
        let is_repeated = |other: &(_, DomainId, _)| other.0 == boundary && other.1 == fluid;
        if contacts[..index].iter().any(is_repeated) {
            let name = &setup.problem.mesh().boundary_names()[boundary.0];
            let message = format!(
                "the flow touches several porous domains at \"{name}\"; \
                 use different names for these parts"
            );
            return Err(ModelError::new(porous.section.line, message));
        }
        let permeability = setup.property(material, "permeability")?;
        let resistance = setup.property(fluid, "viscosity")? / permeability.sqrt();
        let density = balanced_density(setup, porous, material)?;
        add_seepage_contact(
            &mut setup.problem,
            Region::Side(boundary, fluid),
            flow.field,
            pressure,
            &resistance,
            &density,
        );
    }
    Ok(())
}
