//! The entry `stop` of a study in time: its end once a result passes a limit.

use weakform_fem::{Decision, State};

use crate::document::Section;
use crate::formula::Names;
use crate::results::Quantity;
use crate::{ModelError, Simulation};

/// A limit for a result.
#[derive(Clone)]
pub(crate) struct Stop {
    result: String,
    limit: f64,
    /// Whether the study ends above the limit, instead of below it.
    is_above: bool,
    /// Whether the last step can be shortened until it ends at the limit.
    can_shorten: bool,
}

/// Reads an entry such as `stop = voltage < 3`.
pub(crate) fn read_stop(
    study: Option<&Section>,
    names: &Names,
    results: &[Quantity],
) -> Result<Option<Stop>, ModelError> {
    let Some((section, entry)) = study.and_then(|study| Some((study, study.get("stop")?))) else {
        return Ok(None);
    };
    if section.get("end").is_none() {
        return Err(entry.error("\"end\" required"));
    }
    let Some(place) = entry.value.find(['<', '>']) else {
        return Err(entry.error("Result and limit required, such as \"voltage < 3\""));
    };
    let (result, limit) = entry.value.split_at(place);
    let result = result.trim();
    let is_above = limit.starts_with('>');
    let limit = crate::formula::parse(&limit[1..], names)
        .ok()
        .and_then(|limit| crate::formula::constant(&limit))
        .ok_or_else(|| entry.error("Limit: number or parameters required"))?;
    let Some(quantity) = results.iter().find(|quantity| quantity.name == result) else {
        return Err(entry.error(format!("Unknown result \"{result}\"")));
    };
    if quantity.has_memory() {
        return Err(entry.error("Not available for means over time"));
    }
    Ok(Some(Stop {
        result: result.to_owned(),
        limit,
        is_above,
        can_shorten: section.get("step").is_none(),
    }))
}

/// Watches a result during a study in time.
pub(crate) struct Watch {
    /// The last accepted time, and how far the result was from the limit.
    last: Option<(f64, f64)>,
    repetitions: usize,
    pub has_stopped: bool,
}

impl Watch {
    pub fn new(simulation: &Simulation, state: &State) -> Result<Self, ModelError> {
        Ok(Watch {
            last: simulation.margin(state)?.map(|margin| (state.time, margin)),
            repetitions: 0,
            has_stopped: false,
        })
    }

    /// Decides after a step that is otherwise fine. It is over when the result has reached the
    /// limit from the other side.
    pub fn decide(
        &mut self,
        simulation: &Simulation,
        state: &State,
    ) -> Result<Decision, ModelError> {
        /// Accepted distance beyond the limit, relative to it or to the change in the step.
        const ACCURACY: f64 = 1e-4;
        const LARGEST_REPETITIONS: usize = 20;
        let (Some(stop), Some(margin)) = (&simulation.stop, simulation.margin(state)?) else {
            return Ok(Decision::Continue);
        };
        let (time, before) = self
            .last
            .replace((state.time, margin))
            .expect("it is watched");
        if margin > 0.0 || before <= 0.0 {
            return Ok(Decision::Continue);
        }
        let accepted = ACCURACY * stop.limit.abs().max(before);
        if stop.can_shorten && -margin > accepted && self.repetitions < LARGEST_REPETITIONS {
            self.repetitions += 1;
            self.last = Some((time, before));
            // Slightly beyond the limit, as if the result changed steadily.
            let share = (before + 0.5 * accepted) / (before - margin);
            return Ok(Decision::Shorten(share * (state.time - time)));
        }
        self.has_stopped = true;
        Ok(Decision::Pause)
    }
}

impl Simulation {
    /// How far a watched result is from its limit; negative beyond it.
    fn margin(&self, state: &State) -> Result<Option<f64>, ModelError> {
        let Some(stop) = &self.stop else {
            return Ok(None);
        };
        let mut results = self.results.iter();
        let quantity = results.find(|quantity| quantity.name == stop.result);
        let value = quantity
            .expect("the result was found before")
            .evaluate(&self.problem, state)?;
        Ok(Some(match stop.is_above {
            true => stop.limit - value,
            false => value - stop.limit,
        }))
    }
}
