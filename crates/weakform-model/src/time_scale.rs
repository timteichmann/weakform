//! Flows that change more slowly than they do in reality.
//!
//! What a flow does repeats itself many times until a solid next to it has warmed up. If all
//! rates in the flow are larger by a factor, it still passes through the same states, but in
//! fewer periods, and the solid receives the same mean values.
//!
//! Every equation contains rates and lengths of time steps as symbols of their own. So it is
//! enough to replace them once in the finished equations, whatever the physics.

use weakform_fem::{DomainId, Field, Region, time_step};
use weakform_symbolic::{Expr, Slot, Symbol};

use crate::ModelError;
use crate::document::Entry;
use crate::formula::constant;
use crate::setup::Setup;

const KEY: &str = "time_scale";

/// At how many times until the end a factor is checked.
const SAMPLES: usize = 100;

struct TimeScale {
    factor: Expr,
    /// Where the flow is, including the cells of its own mesh.
    domains: Vec<DomainId>,
    /// Fields that do not exist anywhere else.
    own: Vec<Field>,
}

impl TimeScale {
    fn factor_of(&self, slot: Slot, here: &Expr) -> Expr {
        match self.own.iter().any(|field| field.id() == slot.field) {
            true => self.factor.clone(),
            false => here.clone(),
        }
    }

    /// The factor in the cells of a domain, or a formula for all of them.
    fn factor_in(&self, domain: Option<DomainId>, symbol: fn(usize) -> Symbol) -> Expr {
        match domain {
            Some(domain) if self.domains.contains(&domain) => self.factor.clone(),
            Some(_) => 1.0.into(),
            None => {
                let shares = self.domains.iter();
                let share: Expr = shares
                    .map(|domain| Expr::symbol(symbol(domain.0)))
                    .fold(0.0.into(), |sum, share| sum + share);
                1.0 + (&self.factor - 1.0) * share
            }
        }
    }

    fn apply(&self, uniform: &[Field], domain: Option<DomainId>, value: &Expr) -> Expr {
        let here = self.factor_in(domain, Symbol::Domain);
        let beyond = self.factor_in(None, Symbol::NeighborDomain);
        let is_uniform = |slot: Slot| uniform.iter().any(|field| field.id() == slot.field);
        value.substitute(&|symbol| match symbol {
            Symbol::Field(slot) if slot.part.is_rate() && !is_uniform(slot) => {
                Some(self.factor_of(slot, &here) * Expr::symbol(symbol))
            }
            Symbol::Neighbor(slot) if slot.part.is_rate() && !is_uniform(slot) => {
                Some(self.factor_of(slot, &beyond) * Expr::symbol(symbol))
            }
            Symbol::TimeStep => Some(time_step() / &here),
            _ => None,
        })
    }
}

/// Reads the factor, which can only depend on the time.
fn read_factor(setup: &Setup<'_>, entry: &Entry) -> Result<Expr, ModelError> {
    let factor = entry.formula(&setup.given)?;
    let study = setup.document.section("study");
    let end = study.and_then(|study| study.peek("end"));
    let end = end.map_or(Ok(0.0), |end| end.positive(&setup.given))?;
    for sample in 0..=SAMPLES {
        let time = end * sample as f64 / SAMPLES as f64;
        let value = factor.substitute(&|symbol| match symbol {
            Symbol::Time => Some(time.into()),
            _ => None,
        });
        match constant(&value) {
            Some(value) if value > 0.0 && value.is_finite() => {}
            Some(_) => return Err(entry.error("Value > 0 required")),
            None => return Err(entry.error("Function of t only")),
        }
    }
    Ok(factor)
}

/// Changes the rates in all equations and derived quantities.
pub(crate) fn apply_time_scales(setup: &mut Setup<'_>) -> Result<(), ModelError> {
    for name in ["flow", "gas"] {
        let Some(section) = setup.document.section(name) else {
            continue;
        };
        let Some(entry) = section.get(KEY) else {
            continue;
        };
        if !setup.is_transient {
            continue;
        }
        let factor = read_factor(setup, entry)?;
        let mut domains = setup.active_domains(section)?;
        if let Some((moving, _)) = &setup.mesh_volume
            && domains.iter().any(|domain| moving.contains(domain))
        {
            return Err(entry.error("Not supported with moving mesh"));
        }
        for copy in setup.gas_mesh.copies(&domains) {
            if name == "gas" && !domains.contains(&copy) {
                domains.push(copy);
            }
        }
        let problem = &setup.problem;
        let all = problem.mesh().domain_names().len();
        let others: Vec<DomainId> = (0..all)
            .map(DomainId)
            .filter(|domain| !domains.contains(domain))
            .collect();
        let (uniform, fields): (Vec<Field>, Vec<Field>) =
            (problem.fields().into_iter()).partition(|field| problem.is_uniform(field.id()));
        let is_own = |field: &Field| {
            let is_in = |domain: &DomainId| problem.is_active(field.id(), *domain);
            domains.iter().any(is_in) && !others.iter().any(is_in)
        };
        let own = fields.into_iter().filter(is_own).collect();
        let scale = TimeScale {
            factor,
            domains,
            own,
        };
        setup.problem.change_terms(|region, _, value| {
            let domain = match region {
                Region::Domain(domain)
                | Region::InnerFacetsOf(domain)
                | Region::Volumes(domain)
                | Region::VolumeFaces(domain)
                | Region::Side(_, domain)
                | Region::VolumeSides(_, domain) => Some(domain),
                _ => None,
            };
            (region, scale.apply(&uniform, domain, value))
        });
        let names = setup.names.values_mut();
        let outputs = setup.outputs.iter_mut();
        let supplies = setup.supplies.iter_mut();
        let checks = setup.checks.iter_mut();
        let values = names
            .chain(setup.boundary_names.values_mut())
            .chain(outputs.flat_map(|output| &mut output.components))
            .chain(supplies.map(|(_, _, _, value)| value))
            .chain(checks.map(|check| &mut check.value));
        for value in values {
            *value = scale.apply(&uniform, None, value);
        }
    }
    Ok(())
}
