//! Sections such as `[equation.u]`: equations written by the user.
//!
//! Each one describes an unknown `u` with
//! `storage * ∂u/∂t + div(flux) = source`.

use weakform_fem::{Element, Region};
use weakform_physics::{add_flux, add_source, add_storage};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::Section;
use crate::inner_equation::{add_inner_equation, create_inner_equation};
use crate::physics::{
    Active, Initial, boundaries, create_field, no_condition, prescribe, read_element, read_initial,
};
use crate::setup::{Setup, Target, is_name};

pub(crate) fn create_equations<'a>(setup: &mut Setup<'a>) -> Result<Vec<Active<'a>>, ModelError> {
    let mut equations = Vec::new();
    for section in setup.document.subsections("equation") {
        let name = &section.path[1];
        if !is_name(name) {
            let message = format!("Invalid name of unknown: \"{name}\"");
            return Err(ModelError::new(section.line, message));
        }
        if let Some(entry) = section.get("inner") {
            equations.push(create_inner_equation(setup, section, (name, entry))?);
            continue;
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
        match unknown.section.get("inner") {
            Some(entry) => add_inner_equation(setup, unknown, entry, has_rates, initial)?,
            None => add_equation(setup, unknown, has_rates, initial)?,
        }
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
    // Those for all domains and for one of them add up.
    let mut storage_used = false;
    for &domain in &unknown.domains {
        let own = parts.iter().filter_map(|(section, target)| match target {
            Target::Domains(ids) if ids.contains(&domain) => Some(*section),
            _ => None,
        });
        let sections: Vec<&Section> = [unknown.section].into_iter().chain(own).collect();
        let entries = |key| sections.iter().filter_map(move |section| section.get(key));
        let region = Region::Domain(domain);
        for entry in entries("flux") {
            let flux = entry.formulas(&setup.names, dimension)?;
            let inward: Vec<Expr> = flux.iter().map(|f| -f).collect();
            add_flux(&mut setup.problem, region, field, 0, &inward);
        }
        for entry in entries("source") {
            let source = entry.formula(&setup.names)?;
            add_source(&mut setup.problem, region, field, &source);
        }
        for entry in entries("storage") {
            let storage = entry.formula(&setup.names)?;
            storage_used = true;
            if has_rates {
                add_storage(&mut setup.problem, region, field, &storage);
            }
        }
    }
    if unknown.section.get("initial").is_some() && has_rates && !storage_used {
        let message = "\"initial\" requires \"storage\"";
        return Err(ModelError::new(unknown.section.line, message));
    }
    read_initial(setup, unknown, initial)?;
    for (section, target) in parts {
        let mut any = false;
        if let Target::Domains(targets) = &target {
            if let Some(other) = targets.iter().find(|id| !unknown.domains.contains(id)) {
                let name = &setup.problem.mesh().domain_names()[other.0];
                let message = format!("Equation not active in \"{name}\"");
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
        any |= section.peek("exterior").is_some();
        if !any {
            let known = match target {
                Target::Boundaries(_) => "value, inflow and exterior",
                Target::Domains(_) => "flux, source and storage",
            };
            return Err(no_condition(section, known));
        }
    }
    Ok(())
}
