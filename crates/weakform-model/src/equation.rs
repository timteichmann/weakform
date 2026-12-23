//! Sections such as `[equation.u]`: equations written by the user.
//!
//! Each one describes an unknown `u` with
//! `storage * ∂u/∂t + div(flux) = source`.

use weakform_fem::{Element, Region};
use weakform_physics::{add_flux, add_source, add_storage};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::Section;
use crate::physics::{
    Active, Initial, boundaries, create_field, no_condition, prescribe, read_element, read_initial,
};
use crate::setup::{Setup, Target, is_name};

pub(crate) fn create_equations<'a>(setup: &mut Setup<'a>) -> Result<Vec<Active<'a>>, ModelError> {
    let mut equations = Vec::new();
    for section in setup.document.subsections("equation") {
        let name = &section.path[1];
        if !is_name(name) {
            let message = format!("\"{name}\" cannot be the name of an unknown");
            return Err(ModelError::new(section.line, message));
        }
        let element = read_element(section, Element::Quadratic)?;
        let unknown = create_field(setup, section, name, 1, element)?;
        setup.define_unknown(name, unknown.field, 0)?;
        equations.push(unknown);
    }
    Ok(equations)
}

pub(crate) fn add_equations(
    setup: &mut Setup<'_>,
    equations: &[Active<'_>],
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    for unknown in equations {
        add_equation(setup, unknown, has_rates, initial)?;
    }
    Ok(())
}

fn add_equation(
    setup: &mut Setup<'_>,
    unknown: &Active<'_>,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let dimension = setup.problem.dimension();
    let field = unknown.field;
    let mut parts: Vec<(&Section, Target)> = Vec::new();
    for section in setup.document.sections_below(&unknown.section.path) {
        parts.push((section, setup.target(section)?));
    }
    // Entries for a domain replace those for all domains.
    let mut storage_used = false;
    for &domain in &unknown.domains {
        let own = parts.iter().find_map(|(section, target)| match target {
            Target::Domains(ids) if ids.contains(&domain) => Some(*section),
            _ => None,
        });
        let entry = |key: &str| {
            // Both are looked up, so that neither counts as misspelled.
            let general = unknown.section.get(key);
            own.and_then(|section| section.get(key)).or(general)
        };
        let region = Region::Domain(domain);
        if let Some(entry) = entry("flux") {
            let flux = entry.formulas(&setup.names, dimension)?;
            let inward: Vec<Expr> = flux.iter().map(|f| -f).collect();
            add_flux(&mut setup.problem, region, field, 0, &inward);
        }
        if let Some(entry) = entry("source") {
            let source = entry.formula(&setup.names)?;
            add_source(&mut setup.problem, region, field, &source);
        }
        if let Some(entry) = entry("storage") {
            let storage = entry.formula(&setup.names)?;
            storage_used = true;
            if has_rates {
                add_storage(&mut setup.problem, region, field, &storage);
            }
        }
    }
    if unknown.section.get("initial").is_some() && has_rates && !storage_used {
        let message = "\"initial\" has no effect without an entry \"storage\"";
        return Err(ModelError::new(unknown.section.line, message));
    }
    read_initial(setup, unknown, initial)?;
    for (section, target) in parts {
        let mut any = false;
        if let Target::Domains(targets) = &target {
            if let Some(other) = targets.iter().find(|id| !unknown.domains.contains(id)) {
                let name = &setup.problem.mesh().domain_names()[other.0];
                let message = format!("this equation does not apply in \"{name}\"");
                return Err(ModelError::new(section.line, message));
            }
            any = ["flux", "source", "storage"]
                .iter()
                .any(|key| section.get(key).is_some());
        }
        if let Some(entry) = section.get("value") {
            any = true;
            let value = Some(entry.formula(&setup.given)?);
            let targets = boundaries(entry, &target)?;
            prescribe(setup, unknown, section, targets, &[value])?;
        }
        if let Some(entry) = section.get("inflow") {
            any = true;
            boundaries(entry, &target)?;
            let (regions, names) = setup.load_regions(section, &target, &unknown.domains)?;
            let inflow = entry.formula(&names)?;
            for region in regions {
                add_source(&mut setup.problem, region, field, &inflow);
            }
        }
        if !any {
            let known = match target {
                Target::Boundaries(_) => "value and inflow",
                Target::Domains(_) => "flux, source and storage",
            };
            return Err(no_condition(section, known));
        }
    }
    Ok(())
}
