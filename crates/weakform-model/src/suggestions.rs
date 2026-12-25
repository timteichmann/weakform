//! Settings that would suit a model better.

use weakform_fem::{Field, Region, State};
use weakform_mesh::DomainId;

use crate::document::Document;
use crate::{ModelError, Simulation, failed};

/// A setting that would suit a model better than the present one.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Suggestion {
    pub section: &'static str,
    pub key: &'static str,
    pub value: &'static str,
    pub reason: String,
}

/// What speaks for control volumes in a flow for which no method is given.
pub(crate) struct FlowChoice {
    is_turbulent: bool,
    /// Whether the flow carries heat.
    has_heat: bool,
    /// Substances that the flow carries along.
    substances: Vec<(Field, DomainId)>,
}

impl FlowChoice {
    pub fn read(document: &Document, substances: Vec<(Field, DomainId)>) -> Option<Self> {
        let mut sections = document.sections.iter();
        let flow = sections.find(|section| section.path == ["flow"])?;
        let has = |key: &str| flow.entries.iter().any(|entry| entry.key == key);
        // Whoever has chosen elements has reasons.
        (!has("method") && !has("order")).then(|| FlowChoice {
            is_turbulent: has("turbulent"),
            has_heat: document.sections.iter().any(|s| s.path == ["heat"]),
            substances,
        })
    }
}

impl Simulation {
    /// Settings that would suit the model better. Some reasons only show in a solution.
    pub fn suggestions(&self, state: Option<&State>) -> Result<Vec<Suggestion>, ModelError> {
        let Some(choice) = &self.flow_choice else {
            return Ok(Vec::new());
        };
        // Linear elements are the default there, which lose more of what the flow carries. The
        // flow itself is about as accurate.
        let is_linear = choice.is_turbulent && self.problem().dimension() == 3;
        let reason = if is_linear && choice.has_heat {
            Some("closed heat balance".to_owned())
        } else if let Some(state) = state {
            self.volumes_reason(choice, state)?
        } else {
            None
        };
        let suggestion = reason.map(|reason| Suggestion {
            section: "flow",
            key: "method",
            value: "volumes",
            reason,
        });
        Ok(suggestion.into_iter().collect())
    }

    /// Why control volumes would describe a solution better.
    fn volumes_reason(
        &self,
        choice: &FlowChoice,
        state: &State,
    ) -> Result<Option<String>, ModelError> {
        /// Amounts below zero compared to the largest one that matter.
        const NEGATIVE: f64 = 0.01;
        for &(field, domain) in &choice.substances {
            let region = Region::Domain(domain);
            let values = self
                .problem
                .nodal_average(state, region, &field.value(0))
                .map_err(failed)?;
            let finite = values.into_iter().filter(|value| value.is_finite());
            let [low, high] = finite.fold([0.0_f64; 2], |[low, high], value| {
                [low.min(value), high.max(value)]
            });
            if -low > NEGATIVE * high {
                let name = self.problem.field_name(field);
                return Ok(Some(format!("\"{name}\" negative at sharp changes")));
            }
        }
        for check in self.checks.iter().filter(|check| check.is_for_volumes) {
            if self.exceeds(check, state)? {
                return Ok(Some("coarse mesh".to_owned()));
            }
        }
        Ok(None)
    }
}
