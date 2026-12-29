//! The section `[species]` together with `[gas]`: substances that a gas carries along.

use weakform_fem::{Element, Region};
use weakform_mesh::BoundaryId;
use weakform_physics::{Substance, add_enthalpy_of_diffusion};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::gas::{GasFlow, GasPlace};
use crate::physics::{Initial, boundaries, conditions, no_condition};
use crate::setup::{Setup, components};
use crate::species::{Species, TURBULENT_SCHMIDT_NUMBER};

/// The shares of substances with properties of their own in a gas with some density at the start.
pub(crate) fn initial_shares(
    setup: &Setup<'_>,
    flow: &GasFlow<'_>,
    density: &Expr,
) -> Result<Vec<Expr>, ModelError> {
    let count = flow.gas.parts.len();
    let section = setup.document.section("species").filter(|_| count > 0);
    Ok(match section.and_then(|section| section.get("initial")) {
        Some(entry) => {
            let values = entry.formulas(&setup.given, count)?;
            values.iter().map(|value| value / density).collect()
        }
        None => vec![0.0.into(); count],
    })
}

/// The shares of the same substances in the gas that enters through a boundary, with a density
/// if that is known.
pub(crate) fn entering_shares(
    setup: &Setup<'_>,
    flow: &GasFlow<'_>,
    boundary: BoundaryId,
    density: Option<&Expr>,
) -> Result<Vec<Expr>, ModelError> {
    let mut shares = flow.gas.shares(flow.active.field);
    if shares.is_empty() {
        return Ok(shares);
    }
    let mut names = setup.names.clone();
    setup.define_normal(&mut names);
    if let Some((entry, is_fraction)) = amounts_at(setup, boundary)? {
        let values = components(entry, &names, shares.len())?;
        for (share, value) in shares.iter_mut().zip(values) {
            match (value, density) {
                (None, _) => {}
                (Some(value), _) if is_fraction => *share = value,
                (Some(value), Some(density)) => *share = value / density,
                (Some(_), None) => {
                    let message = "Density not known here, \"fraction\" required";
                    return Err(entry.error(message));
                }
            }
        }
    }
    Ok(shares)
}

/// What the model tells about the amounts that enter through a boundary, and whether these are
/// per mass.
pub(crate) fn amounts_at<'a>(
    setup: &Setup<'a>,
    boundary: BoundaryId,
) -> Result<Option<(&'a Entry, bool)>, ModelError> {
    for (section, target) in conditions(setup, "species")? {
        if let Some((entry, is_fraction)) = read_amounts(section)?
            && boundaries(entry, &target)?.contains(&boundary)
        {
            return Ok(Some((entry, is_fraction)));
        }
    }
    Ok(None)
}

/// What a section tells about the amounts that enter, and whether these are per mass.
fn read_amounts(section: &Section) -> Result<Option<(&Entry, bool)>, ModelError> {
    match (section.get("concentration"), section.get("fraction")) {
        (Some(_), Some(entry)) => Err(entry.error("Only one condition allowed")),
        (Some(entry), None) => Ok(Some((entry, false))),
        (None, Some(entry)) => Ok(Some((entry, true))),
        (None, None) => Ok(None),
    }
}

pub(crate) fn add_mixture(
    setup: &mut Setup<'_>,
    species: &Species<'_>,
    flow: &GasFlow<'_>,
    place: &GasPlace,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let section = species.section;
    let domains = &flow.active.domains;
    if species.domains.len() != domains.len()
        || !domains.iter().all(|id| species.domains.contains(id))
    {
        let message = "[species] and [gas] must have the same domains";
        return Err(ModelError::new(section.line, message));
    }
    if let Some(entry) = section.get("charges") {
        return Err(entry.error("Not compatible with [gas]"));
    }
    let count = species.parts.len();
    let substances: Vec<Substance<'_>> = species
        .parts
        .iter()
        .map(|part| Substance {
            flow: flow.active.field,
            gas: &flow.gas,
            concentration: part.field,
            negligible: None,
        })
        .collect();
    let mut has_diffusion = false;
    for &domain in domains {
        has_diffusion |= setup.has_property(domain, "diffusivity")?;
    }
    let is_laminar = !has_diffusion;
    has_diffusion |= flow.turbulence.is_some();
    if has_diffusion && setup.problem.element(flow.active.field) == Element::Constant {
        let message =
            "\"diffusivity\" in gas requires \"order = 1\" or \"method = volumes\" in [gas]";
        return Err(ModelError::new(section.line, message));
    }
    let mut diffusivities = Vec::new();
    if has_diffusion {
        let mut parts = vec![Vec::new(); count];
        for &domain in domains {
            let values = match is_laminar {
                true => vec![0.0.into(); count],
                false => setup.list_property(domain, "diffusivity", count)?,
            };
            let mixing: Expr = match &flow.turbulence {
                Some(turbulence) => {
                    let eddy = turbulence.eddy_viscosity(&setup.property(domain, "viscosity")?);
                    eddy / flow.gas.value(flow.active.field, 0) / TURBULENT_SCHMIDT_NUMBER
                }
                None => 0.0.into(),
            };
            for (part, value) in parts.iter_mut().zip(values) {
                part.push((domain, value + &mixing));
            }
        }
        diffusivities = parts.iter().map(|part| setup.piecewise(part)).collect();
    }
    let has_parts = !flow.gas.parts.is_empty();
    let mut fluxes = Vec::new();
    for (index, (substance, name)) in substances.iter().zip(&species.names).enumerate() {
        substance.add_transport(&mut setup.problem, &place.regions);
        substance.add_storage(&mut setup.problem, &place.regions);
        if let Some(diffusivity) = diffusivities.get(index) {
            substance.add_diffusion(&mut setup.problem, &place.regions, diffusivity);
            let flux = substance.diffusion();
            let flux: Vec<_> = flux.iter().map(|flux| diffusivity * flux).collect();
            setup.define_vector(&format!("j_{name}_"), &flux)?;
            setup.output(&format!("flux_{name}"), flux.clone());
            fluxes.push(flux);
        }
    }
    if has_parts {
        let place = &place.regions;
        let gas = (flow.active.field, &flow.gas);
        add_enthalpy_of_diffusion(&mut setup.problem, place, gas, &fluxes);
    }
    species.start(setup, initial)?;

    // Concentrations of what enters, for each opening and substance.
    let mut entering = vec![vec![None; count]; place.openings.len()];
    let mut names = setup.names.clone();
    setup.define_normal(&mut names);
    for (section, target) in conditions(setup, "species")? {
        let mut any = species.supply(setup, section, &target)?;
        if let Some(entry) = section.get("membrane") {
            return Err(entry.error("Not compatible with [gas]"));
        }
        if let Some((entry, is_fraction)) = read_amounts(section)? {
            any = true;
            let values = components(entry, &names, count)?;
            for &boundary in boundaries(entry, &target)? {
                let mut is_found = false;
                for (opening, entering) in place.openings.iter().zip(&mut entering) {
                    if opening.boundary == boundary {
                        is_found = true;
                        for (entering, value) in entering.iter_mut().zip(&values) {
                            *entering = value.as_ref().map(|value| match is_fraction {
                                true => value.clone(),
                                false => value / &opening.density,
                            });
                        }
                    }
                }
                for &(_, domain) in place.walls.iter().filter(|(id, _)| *id == boundary) {
                    is_found = true;
                    if has_parts || is_fraction {
                        let message = match has_parts {
                            true => "Not available at walls for species with \"gas_constant\"",
                            false => "Only available at openings of [gas]",
                        };
                        return Err(entry.error(message));
                    }
                    if !has_diffusion {
                        let message = "Wall requires \"diffusivity\"";
                        return Err(entry.error(message));
                    }
                    let meshes = &setup.gas_mesh;
                    let region = Region::Side(meshes.own_boundary(boundary), meshes.copy(domain));
                    for (index, value) in values.iter().enumerate() {
                        if let Some(value) = value {
                            let diffusivity = &diffusivities[index];
                            let problem = &mut setup.problem;
                            substances[index].add_wall(problem, region, diffusivity, value);
                        }
                    }
                }
                if !is_found {
                    return Err(entry.error("Only available on outer gas boundaries"));
                }
            }
        }
        if !any {
            return Err(no_condition(
                section,
                "concentration, fraction, inflow and source",
            ));
        }
    }
    for (opening, entering) in place.openings.iter().zip(&entering) {
        let meshes = &setup.gas_mesh;
        let boundary = meshes.own_boundary(opening.boundary);
        let region = (place.regions).side(boundary, meshes.copy(opening.domain));
        for (substance, fraction) in substances.iter().zip(entering) {
            let problem = &mut setup.problem;
            substance.add_opening(problem, region, &opening.mass, fraction.as_ref());
        }
    }
    Ok(())
}
