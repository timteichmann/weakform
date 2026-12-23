//! Sections such as `[global.P]`: single numbers that change in time.
//!
//! Each one follows `storage * dP/dt = source`, to which integrals over parts of the
//! model can be added.

use weakform_fem::{Element, Region};
use weakform_physics::{add_source, add_storage};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::periodic::total_area;
use crate::physics::{Active, Initial, create_field, read_initial};
use crate::results::regions;
use crate::setup::{Setup, Target, is_name};

pub(crate) fn create_globals<'a>(setup: &mut Setup<'a>) -> Result<Vec<Active<'a>>, ModelError> {
    let mut globals = Vec::new();
    for section in setup.document.subsections("global") {
        let name = &section.path[1];
        let failed = |message: String| Err(ModelError::new(section.line, message));
        if !is_name(name) {
            return failed(format!("\"{name}\" cannot be the name of an unknown"));
        }
        if let Some(entry) = section.get("domains") {
            return Err(entry.error("a global unknown is the same everywhere"));
        }
        let unknown = create_field(setup, section, name, 1, Element::Uniform)?;
        setup.define(name, unknown.field.value(0))?;
        setup
            .global_names
            .insert(name.clone(), unknown.field.value(0));
        globals.push(unknown);
    }
    Ok(globals)
}

/// Adds the equations of all global unknowns.
pub(crate) fn add_globals(
    setup: &mut Setup<'_>,
    globals: &[Active<'_>],
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    if globals.is_empty() {
        return Ok(());
    }
    let volume = total_area(setup, &[Region::Volume])?;
    for unknown in globals {
        let (section, field) = (unknown.section, unknown.field);
        // The equation is an integral over the volume, like all others.
        let mut source = Expr::constant(0.0);
        let mut any = false;
        if let Some(entry) = section.get("source") {
            any = true;
            source = entry.formula(&setup.names)?;
        }
        add_source(
            &mut setup.problem,
            Region::Volume,
            field,
            &(source / volume),
        );
        let storage = match section.get("storage") {
            Some(entry) => entry.formula(&setup.names)?,
            None => 1.0.into(),
        };
        if has_rates {
            add_storage(
                &mut setup.problem,
                Region::Volume,
                field,
                &(storage / volume),
            );
        }
        read_initial(setup, unknown, initial)?;
        for part in setup.document.sections_below(&section.path) {
            let target = setup.target(part)?;
            let mut names = setup.names.clone();
            let (boundaries, domains) = match target {
                Target::Boundaries(ids) => {
                    setup.define_normal(&mut names);
                    (ids, Vec::new())
                }
                Target::Domains(ids) => (Vec::new(), ids),
            };
            let entries = ["integral", "average"].map(|key| part.get(key));
            if entries.iter().all(Option::is_none) {
                let message = format!(
                    "[{}] has no effect; it needs one of integral and average",
                    part.name()
                );
                return Err(ModelError::new(part.line, message));
            }
            for entry in entries.into_iter().flatten() {
                any = true;
                let value = entry.formula(&names)?;
                let regions = regions(setup, entry, &value, &boundaries, &domains)?;
                let size = match entry.key.as_str() {
                    "average" => total_area(setup, &regions)?,
                    _ => 1.0,
                };
                for region in regions {
                    // Integrals extend over the current shape.
                    let value = setup.shapes.integrand(&setup.problem, region, &value);
                    add_source(&mut setup.problem, region, field, &(value / size));
                }
            }
        }
        if !any {
            let message = format!(
                "[{}] needs an entry \"source\" or sections below it with integrals",
                section.name()
            );
            return Err(ModelError::new(section.line, message));
        }
    }
    Ok(())
}
