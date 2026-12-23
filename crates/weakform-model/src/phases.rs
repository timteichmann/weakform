//! The section `[phases]`: two fluids that do not mix.

use weakform_fem::{Element, Field, Region, cell_size};
use weakform_physics::PhaseField;
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::physics::{
    Active, Initial, StudyKind, boundaries, conditions, create_field, no_condition, prescribe,
    read_element,
};
use crate::setup::{Check, Setup};

/// Cells per thickness of the interface that are necessary for a smooth motion.
const CELLS_PER_INTERFACE: f64 = 1.5;

pub(crate) struct Phases<'a> {
    pub active: Active<'a>,
    potential: Field,
}

pub(crate) fn create_phases<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<Phases<'a>>, ModelError> {
    let Some(section) = setup.document.section("phases") else {
        return Ok(None);
    };
    if !matches!(study, StudyKind::Transient) {
        let message = "[phases] needs a [study] with an \"end\"";
        return Err(ModelError::new(section.line, message));
    }
    let element = read_element(section, Element::Quadratic)?;
    let active = create_field(setup, section, "phase", 1, element)?;
    let potential = create_field(setup, section, "phase_potential", 1, element)?.field;
    setup.define_unknown("phase", active.field, 0)?;
    setup.phase = Some(active.field);
    Ok(Some(Phases { active, potential }))
}

pub(crate) fn add_phases(
    setup: &mut Setup<'_>,
    phases: &Phases<'_>,
    flow: Option<&Active<'_>>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let active = &phases.active;
    let section = active.section;
    let tension = section.require("surface_tension")?;
    let thickness = section.require("thickness")?.formula(&setup.given)?;
    let speed = section.require("speed")?.formula(&setup.given)?;
    let surface_tension = tension.formula(&setup.names)?;
    let phase = PhaseField {
        fraction: active.field,
        potential: phases.potential,
        // A potential as large as that of the interface moves it at the given speed.
        mobility: speed * thickness.pow(2.0) / (10.0 * &surface_tension),
        surface_tension,
        thickness: thickness.clone(),
    };
    for &domain in &active.domains {
        let region = Region::Domain(domain);
        phase.add_separation(&mut setup.problem, region);
        if let Some(flow) = flow.filter(|flow| flow.domains.contains(&domain))
            && !phase.add_flow(&mut setup.problem, region, flow.field)
        {
            return Err(tension.error("must not depend on derivatives"));
        }
        let slopes = (0..setup.problem.dimension()).map(|axis| active.field.derivative(0, axis));
        let steepness = sum(slopes.map(|slope| slope.pow(2.0))).sqrt();
        let name = &setup.problem.mesh().domain_names()[domain.0];
        setup.checks.push(Check {
            message: format!(
                "the mesh in \"{name}\" is coarse for the interface between the phases; use a \
                 smaller size or a larger \"thickness\" in [phases]"
            ),
            domain,
            value: steepness * cell_size(),
            limit: 1.1 / CELLS_PER_INTERFACE,
        });
    }
    let start = match (section.get("distance"), section.get("initial")) {
        (Some(entry), Some(_)) => {
            return Err(entry.error("cannot be combined with \"initial\""));
        }
        (Some(entry), None) => PhaseField::profile(&entry.formula(&setup.given)?, &thickness),
        (None, Some(entry)) => entry.formula(&setup.given)?,
        (None, None) => {
            let message = "[phases] needs an entry \"distance\" or \"initial\"";
            return Err(ModelError::new(section.line, message));
        }
    };
    initial.push((active.field, 0, start));

    for (section, target) in conditions(setup, "phases")? {
        let mut any = false;
        if let Some(entry) = section.get("contact_angle") {
            any = true;
            let targets = boundaries(entry, &target)?;
            let angle: Expr = entry.formula(&setup.given)? * (std::f64::consts::PI / 180.0);
            for &boundary in targets {
                for region in setup.sides(section.line, boundary, &active.domains)? {
                    phase.add_wall(&mut setup.problem, region, &angle);
                }
            }
        }
        if let Some(entry) = section.get("phase") {
            any = true;
            let targets = boundaries(entry, &target)?;
            let value = entry.formula(&setup.given)?;
            prescribe(setup, active, section, targets, &[Some(value)])?;
        }
        if !any {
            return Err(no_condition(section, "contact_angle and phase"));
        }
    }
    Ok(())
}
