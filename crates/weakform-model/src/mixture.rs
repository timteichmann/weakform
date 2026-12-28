//! The section `[species]` together with `[gas]`: substances that a gas carries along.

use weakform_fem::{Element, Region};
use weakform_physics::Substance;
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::gas::{GasFlow, GasPlace};
use crate::physics::{Initial, boundaries, conditions, no_condition};
use crate::setup::{Setup, components};
use crate::species::{Species, TURBULENT_SCHMIDT_NUMBER};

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
    if setup.gas_mesh.exists() {
        let message = "[species] in [gas]: not compatible with [mesh.gas]";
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
            is_sharp: true,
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
    for (index, (substance, name)) in substances.iter().zip(&species.names).enumerate() {
        substance.add_transport(&mut setup.problem, &place.regions);
        substance.add_storage(&mut setup.problem, &place.regions);
        if let Some(diffusivity) = diffusivities.get(index) {
            substance.add_diffusion(&mut setup.problem, &place.regions, diffusivity);
            let flux = substance.diffusion();
            let flux: Vec<_> = flux.iter().map(|flux| diffusivity * flux).collect();
            setup.define_vector(&format!("j_{name}_"), &flux)?;
            setup.output(&format!("flux_{name}"), flux);
        }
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
        if let Some(entry) = section.get("concentration") {
            any = true;
            let values = components(entry, &names, count)?;
            for &boundary in boundaries(entry, &target)? {
                let mut is_found = false;
                for (opening, entering) in place.openings.iter().zip(&mut entering) {
                    if opening.boundary == boundary {
                        is_found = true;
                        for (entering, value) in entering.iter_mut().zip(&values) {
                            *entering = value.as_ref().map(|value| value / &opening.density);
                        }
                    }
                }
                for &(_, domain) in place.walls.iter().filter(|(id, _)| *id == boundary) {
                    is_found = true;
                    if !has_diffusion {
                        let message = "Wall requires \"diffusivity\"";
                        return Err(entry.error(message));
                    }
                    let region = Region::Side(boundary, domain);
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
            return Err(no_condition(section, "concentration, inflow and source"));
        }
    }
    for (opening, entering) in place.openings.iter().zip(&entering) {
        let region = place.regions.side(opening.boundary, opening.domain);
        for (substance, fraction) in substances.iter().zip(entering) {
            let problem = &mut setup.problem;
            substance.add_opening(problem, region, &opening.mass, fraction.as_ref());
        }
    }
    Ok(())
}
