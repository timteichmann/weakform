//! Models that repeat periodically.

use weakform_fem::Region;

use crate::ModelError;
use crate::physics::conditions;
use crate::setup::{Setup, Target};

/// Continues all fields across the pairs of boundaries in sections like `[periodic.x]`.
///
/// Fields must have all their nodes when this is called.
pub(crate) fn add_periodic_boundaries(setup: &mut Setup<'_>) -> Result<(), ModelError> {
    if let Some(section) = setup.document.section("periodic") {
        return Err(ModelError::new(
            section.line,
            "expected a section with a name, like [periodic.x]",
        ));
    }
    for (section, target) in conditions(setup, "periodic")? {
        let failed = |message: String| Err(ModelError::new(section.line, message));
        let Target::Boundaries(pair) = &target else {
            return failed("is only possible for boundaries".to_owned());
        };
        let &[first, second] = pair.as_slice() else {
            return failed("needs \"boundaries\" with two names".to_owned());
        };
        if let Some(other) = setup.document.section("refinement") {
            let message = "[refinement] is not possible with [periodic.NAME] so far";
            return Err(ModelError::new(other.line, message));
        }
        for field in setup.problem.fields() {
            if !setup.problem.is_continuous(field) {
                let name = setup.problem.field_name(field);
                return failed(format!("is not possible for the field \"{name}\""));
            }
            if !setup.problem.repeat(field, first, second) {
                let names = [first, second].map(|id| &setup.problem.mesh().boundary_names()[id.0]);
                let [a, b] = names;
                return failed(format!(
                    "the meshes of \"{a}\" and \"{b}\" do not match; they need the same shape \
                     and the same size of the mesh"
                ));
            }
        }
    }
    Ok(())
}

/// The size of boundaries in the initial shape.
pub(crate) fn total_area(setup: &Setup<'_>, regions: &[Region]) -> Result<f64, ModelError> {
    let state = setup.problem.zero_state();
    let sizes = regions
        .iter()
        .map(|&region| setup.problem.integrate(&state, region, &1.0.into(), 2));
    let total: Result<f64, _> = sizes.sum();
    total.map_err(|error| ModelError::general(error.to_string()))
}
