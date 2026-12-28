//! The section `[phases]`: two fluids that do not mix.

use weakform_fem::{Element, Field, Region, cell_size};
use weakform_physics::{FlowMethod, PhaseField, add_source};
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::physics::{
    Active, Initial, StudyKind, boundaries, conditions, create_field, no_condition, prescribe,
    read_element, read_flow_method,
};
use crate::setup::{Check, Setup};

/// Cells per thickness of the interface that are necessary for a smooth motion, by own
/// experiments.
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
        let message = "[phases] requires [study] with \"end\"";
        return Err(ModelError::new(section.line, message));
    }
    // What a flow with linear elements carries along would not be more accurate, and at
    // rest, the pressure can only balance the tension if both are linear.
    let default = match setup.document.section("flow") {
        Some(flow) => read_flow_method(setup, flow)?.0,
        None => Element::Quadratic,
    };
    let element = read_element(section, default)?;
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
    // Slow currents due to the size of the cells must not determine the time steps.
    if let Some(flow) = flow
        && let Ok(speed) = section.require("speed")?.positive(&setup.given)
    {
        setup.problem.set_typical_size(flow.field, 0.01 * speed);
    }
    let surface_tension = tension.formula(&setup.names)?;
    let phase = PhaseField {
        fraction: active.field,
        potential: phases.potential,
        // A potential as large as that of the interface moves it at the given speed. This
        // is an own estimate.
        mobility: speed * thickness.pow(2.0) / (10.0 * &surface_tension),
        surface_tension,
        thickness: thickness.clone(),
    };
    let source = section.get("source");
    let source = source
        .map(|entry| entry.formula(&setup.names))
        .transpose()?;
    for &domain in &active.domains {
        let region = Region::Domain(domain);
        let velocity = flow.map(|flow| flow.field);
        let mut linear = setup.linear_flows.iter();
        let linear =
            linear.find(|(place, flow)| *place == domain && Some(flow.velocity()) == velocity);
        let volumes = setup
            .volume_flows
            .iter()
            .find(|(place, _)| *place == domain);
        let (method, stores) = match (volumes, linear) {
            (Some((_, flow)), _) => (FlowMethod::Volumes(flow), flow.stores()),
            (None, Some((_, flow))) => (FlowMethod::Linear(flow), region),
            (None, None) => (FlowMethod::Quadratic, region),
        };
        phase.add_separation(&mut setup.problem, region, stores);
        if let Some(source) = &source {
            add_source(&mut setup.problem, stores, active.field, source);
        }
        if let Some(flow) = flow.filter(|flow| flow.domains.contains(&domain))
            && !phase.add_flow(&mut setup.problem, region, flow.field, method)
        {
            return Err(tension.error("Derivatives not allowed"));
        }
        let slopes = (0..setup.problem.dimension()).map(|axis| active.field.derivative(0, axis));
        let steepness = sum(slopes.map(|slope| slope.pow(2.0))).sqrt();
        let name = &setup.problem.mesh().domain_names()[domain.0];
        setup.checks.push(Check {
            message: format!(
                "Mesh in \"{name}\" too coarse for the phase interface; reduce \"size\" or increase \"thickness\" in [phases]"
            ),
            region: Region::Domain(domain),
            value: steepness * cell_size(),
            limit: 1.1 / CELLS_PER_INTERFACE,
            is_for_volumes: false,
        });
    }
    let start = match (section.get("distance"), section.get("initial")) {
        (Some(entry), Some(_)) => {
            return Err(entry.error("Not compatible with \"initial\""));
        }
        (Some(entry), None) => PhaseField::profile(&entry.formula(&setup.given)?, &thickness),
        (None, Some(entry)) => entry.formula(&setup.given)?,
        (None, None) => {
            let message = "[phases]: \"distance\" or \"initial\" required";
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
