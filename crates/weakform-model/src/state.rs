//! Sections such as `[state.damage]`: values that a material remembers at each place, with
//! laws written by the user.
//!
//! Nothing passes from one cell to the next, so that their equations are solved in each cell.

use weakform_fem::{Element, Field, Region, time_step};
use weakform_mesh::DomainId;
use weakform_physics::small_strain;
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::physics::{Active, Initial, StudyKind, read_initial};
use crate::setup::{Setup, Target, is_name};

/// Lets formulas use the strain of solids.
pub(crate) fn define_strains(setup: &mut Setup<'_>, displacement: Field) {
    let strain = small_strain(&setup.problem, displacement);
    let axes = setup.axes();
    for (i, first) in axes.iter().enumerate() {
        for (j, second) in axes.iter().enumerate().skip(i) {
            define_if_free(setup, &format!("e{first}{second}"), strain[i][j].clone());
        }
    }
    if setup.is_axisymmetric() {
        define_if_free(setup, "ett", strain[2][2].clone());
    }
}

/// Names of the user in models from before there were such strains keep their meaning.
fn define_if_free(setup: &mut Setup<'_>, name: &str, value: Expr) {
    setup.names.entry(name.to_owned()).or_insert(value);
}

pub(crate) fn create_states<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Vec<Active<'a>>, ModelError> {
    let mut states = Vec::new();
    for section in setup.document.subsections("state") {
        let name = &section.path[1];
        if !is_name(name) {
            let message = format!("Invalid name of state variable: \"{name}\"");
            return Err(ModelError::new(section.line, message));
        }
        if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
            let message = "Stationary or time-dependent study required";
            return Err(ModelError::new(section.line, message));
        }
        let element = match section
            .get("order")
            .map(|entry| (entry, entry.value.as_str()))
        {
            None | Some((_, "1")) => Element::DiscontinuousLinear,
            Some((_, "0")) => Element::Constant,
            Some((entry, _)) => return Err(entry.error("Valid values: 0, 1")),
        };
        let domains = setup.active_domains(section)?;
        let field = setup.problem.add_field(name, 1, element);
        setup.owners.add(field, &section.name());
        if !setup.is_everywhere(&domains) {
            setup.problem.restrict(field, &domains);
        }
        if let Some(entry) = section.get("typical_size") {
            let size = entry.positive(&setup.given)?;
            setup.problem.set_typical_size(field, size);
            setup.problem.set_reference(field, size);
        }
        setup.define(name, field.value(0))?;
        setup.unknowns.push((name.clone(), field, 0));
        setup.output(name, vec![field.value(0)]);
        if matches!(study, StudyKind::Transient) && !has_rate(setup, section) {
            // The rate is then the change in the last step alone, so that this is exact.
            setup.problem.expect_sudden_changes(field);
            let before = field.value(0) - time_step() * field.rate(0);
            setup.define(&format!("{name}_old"), before)?;
        }
        states.push(Active {
            section,
            domains,
            boundaries: Vec::new(),
            field,
        });
    }
    Ok(states)
}

/// Whether a law gives the rate, in any domain.
fn has_rate(setup: &Setup<'_>, section: &Section) -> bool {
    let mut parts = setup.document.sections_below(&section.path);
    section.peek("rate").is_some() || parts.any(|part| part.peek("rate").is_some())
}

pub(crate) fn add_states(
    setup: &mut Setup<'_>,
    states: &[Active<'_>],
    study: StudyKind,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    for state in states {
        let mut parts: Vec<(&Section, Vec<DomainId>)> = Vec::new();
        for section in setup.document.sections_below(&state.section.path) {
            let Target::Domains(domains) = setup.target(section)? else {
                return Err(ModelError::new(section.line, "Only available in domains"));
            };
            if let Some(other) = domains.iter().find(|id| !state.domains.contains(id)) {
                let name = &setup.problem.mesh().domain_names()[other.0];
                let message = format!("State variable not active in \"{name}\"");
                return Err(ModelError::new(section.line, message));
            }
            parts.push((section, domains));
        }
        let mut is_rate = None;
        for &domain in &state.domains {
            let own = parts
                .iter()
                .filter(|(_, domains)| domains.contains(&domain));
            // What is given for a domain takes the place of what holds for all of them.
            let sections = own.map(|(section, _)| *section).chain([state.section]);
            let mut laws = sections.filter_map(|section| law(section).transpose());
            let Some(found) = laws.next() else {
                let name = &setup.problem.mesh().domain_names()[domain.0];
                let message = format!("\"value\" or \"rate\" required in \"{name}\"");
                return Err(ModelError::new(state.section.line, message));
            };
            let (entry, gives_rate) = found?;
            if *is_rate.get_or_insert(gives_rate) != gives_rate {
                return Err(entry.error("\"value\" and \"rate\" cannot be combined"));
            }
            if gives_rate && !matches!(study, StudyKind::Transient) {
                let message = "Load history dependent; study with \"end\" required";
                return Err(entry.error(message));
            }
            let formula = entry.formula(&setup.names)?;
            let field = state.field;
            let own = match gives_rate {
                true => field.rate(0),
                false => field.value(0),
            };
            let region = Region::Domain(domain);
            let test = field.value_slot(0);
            setup.problem.add_term(region, test, own - formula);
        }
        read_initial(setup, state, initial)?;
    }
    Ok(())
}

/// The law in a section, with whether it gives the rate.
fn law(section: &Section) -> Result<Option<(&Entry, bool)>, ModelError> {
    match [section.get("value"), section.get("rate")] {
        [Some(_), Some(rate)] => Err(rate.error("\"value\" and \"rate\" cannot be combined")),
        [Some(value), None] => Ok(Some((value, false))),
        [None, rate] => Ok(rate.map(|rate| (rate, true))),
    }
}
