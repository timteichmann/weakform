//! Materials with a `dissipation`, from which currents, heat fluxes and viscous stresses follow.
//!
//! It is half of the power that turns into heat, as a function of the electric field, the
//! gradient of the temperature and the rates of strains. Its derivatives by them are the
//! current, the flux of entropy and the viscous stress. Effects between them come in pairs,
//! as those of Seebeck and Peltier.

use weakform_fem::{Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::{add_source, linear_rate, small_strain, symbols};
use weakform_symbolic::{Expr, Part, Slot, Symbol, sum};

use crate::ModelError;
use crate::document::Entry;
use crate::energy::{Partners, depends, is_curved};
use crate::formula::independent_value;
use crate::physics::{Active, StudyKind};
use crate::setup::Setup;

/// What drives losses in a domain.
#[derive(Clone)]
pub(crate) struct Dissipation {
    pub domain: DomainId,
    value: Expr,
    /// The slopes and rates that drive the fluxes.
    forces: Vec<Symbol>,
}

/// Reads the dissipation of all materials.
pub(crate) fn create_dissipations(
    setup: &mut Setup<'_>,
    partners: &Partners<'_, '_>,
    study: StudyKind,
) -> Result<(), ModelError> {
    let mut outputs = Vec::new();
    for domain in setup.all_domains() {
        let Some(entry) = setup.property_entry(domain, "dissipation")? else {
            continue;
        };
        if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
            return Err(entry.error("Stationary or time-dependent study required"));
        }
        let partners = partners.inside(domain, entry)?;
        let (value, forces) = read_dissipation(setup, &partners, entry)?;
        let dissipation = Dissipation {
            domain,
            value,
            forces,
        };
        outputs.push((domain, dissipation.power(|_| true)));
        setup.dissipations.push(dissipation);
    }
    if !outputs.is_empty() {
        let power = setup.piecewise(&outputs);
        setup.define("dissipated_power", power.clone())?;
        setup.output("dissipated_power", vec![power]);
    }
    Ok(())
}

fn read_dissipation(
    setup: &Setup<'_>,
    partners: &Partners<'_, '_>,
    entry: &Entry,
) -> Result<(Expr, Vec<Symbol>), ModelError> {
    let mut names = setup.names.clone();
    if let Some(solid) = partners.solid {
        let strain = small_strain(&setup.problem, solid.field);
        let mut labels = setup.axes().to_vec();
        if setup.is_axisymmetric() {
            labels.push("t");
        }
        for (i, first) in labels.iter().enumerate() {
            for (j, second) in labels.iter().enumerate().skip(i) {
                let name = format!("e{first}{second}_t");
                names
                    .entry(name)
                    .or_insert_with(|| linear_rate(&strain[i][j]));
            }
        }
    }
    let value = entry.formula(&names)?;
    let all = symbols(&value);
    let of = |active: Option<&Active<'_>>, symbol: &Symbol| {
        active.is_some_and(|active| depends(symbol, active.field))
    };
    let is_axisymmetric = setup.is_axisymmetric();
    for symbol in &all {
        let part = match symbol {
            Symbol::Field(slot) => slot.part,
            Symbol::Coordinate(_) | Symbol::Time => continue,
            _ => Part::Ahead,
        };
        let is_state = partners.states.iter().any(|s| depends(symbol, s.field));
        let is_known = match part {
            Part::Derivative(_) => {
                let known = [
                    partners.currents,
                    partners.heat,
                    partners.solid,
                    partners.magnetic,
                ];
                known.into_iter().any(|active| of(active, symbol))
            }
            Part::DerivativeRate(_) => of(partners.solid, symbol),
            Part::Rate => is_axisymmetric && of(partners.solid, symbol),
            Part::Value => {
                let has_hoop = of(partners.solid, symbol) || of(partners.magnetic, symbol);
                of(partners.heat, symbol) || is_state || is_axisymmetric && has_hoop
            }
            _ => false,
        };
        if !is_known {
            let message = "Only electric field of currents, temperature and its gradient, strains, their rates, flux density, states, position and t allowed";
            return Err(entry.error(message));
        }
    }
    let forces: Vec<Symbol> = all
        .into_iter()
        .filter(|symbol| match symbol {
            Symbol::Field(slot) => {
                slot.part.is_rate()
                    || matches!(slot.part, Part::Derivative(_))
                        && (of(partners.currents, symbol) || of(partners.heat, symbol))
            }
            _ => false,
        })
        .collect();
    if forces.iter().any(is_rate) {
        let solid = partners.solid.expect("a solid has rates");
        let thin = solid.section.peek("out_of_plane");
        let large = solid.section.peek("large_deformation");
        if let Some(other) = thin.filter(|entry| entry.value == "stress").or(large) {
            return Err(other.error("Not compatible with rates of strains in \"dissipation\""));
        }
    }
    // Something would otherwise flow without a cause, and could even cool.
    for force in &forces {
        let at_rest = value.derivative(*force).substitute(&|symbol| {
            let value = if forces.contains(&symbol) { 0.0 } else { 1.0 };
            Some(value.into())
        });
        if independent_value(&at_rest).is_some_and(|value| value != 0.0) {
            let message = "Only squares or higher powers of field, temperature gradient and rates of strains allowed";
            return Err(entry.error(message));
        }
    }
    Ok((value, forces))
}

fn is_rate(symbol: &Symbol) -> bool {
    matches!(symbol, Symbol::Field(slot) if slot.part.is_rate())
}

impl Setup<'_> {
    /// The dissipation of the material in a domain, if it has one.
    pub fn dissipation(&self, domain: DomainId) -> Option<Dissipation> {
        let mut all = self.dissipations.iter();
        all.find(|material| material.domain == domain).cloned()
    }

    /// Whether the dissipation takes the place of a missing property that describes the flux
    /// caused by the gradient of a field.
    pub fn is_replaced(
        &self,
        domain: DomainId,
        property: &str,
        field: Field,
    ) -> Result<bool, ModelError> {
        let dissipation = self.dissipation(domain);
        let is_complete = dissipation.is_some_and(|own| {
            is_curved(&own.value, |symbol| {
                depends(symbol, field)
                    && matches!(symbol, Symbol::Field(slot) if matches!(slot.part, Part::Derivative(_)))
            })
        });
        Ok(is_complete && !self.has_property(domain, property)?)
    }
}

impl Dissipation {
    /// The derivatives by the slopes of a field.
    pub fn by_slopes(&self, field: Field, dimension: usize) -> Vec<Expr> {
        let axes = 0..dimension;
        axes.map(|axis| {
            let slot = field.derivative_slot(0, axis);
            self.value.derivative(Symbol::Field(slot))
        })
        .collect()
    }

    /// The heat that some of the fluxes generate: each times what drives it.
    fn power(&self, is_part: impl Fn(&Symbol) -> bool) -> Expr {
        let forces = self.forces.iter().filter(|symbol| is_part(symbol));
        sum(forces.map(|&symbol| self.value.derivative(symbol) * Expr::symbol(symbol)))
    }

    /// Adds viscous stresses.
    pub fn add_viscosity(&self, setup: &mut Setup<'_>) {
        for &symbol in self.forces.iter().filter(|symbol| is_rate(symbol)) {
            let Symbol::Field(slot) = symbol else {
                continue;
            };
            let part = match slot.part {
                Part::DerivativeRate(axis) => Part::Derivative(axis),
                _ => Part::Value,
            };
            let stress = self.value.derivative(symbol);
            let region = Region::Domain(self.domain);
            setup
                .problem
                .add_term(region, Slot { part, ..slot }, stress);
        }
    }

    /// Adds the heat of viscous stresses.
    pub fn add_viscous_heat(&self, setup: &mut Setup<'_>, temperature: Field) {
        let power = self.power(is_rate);
        let region = Region::Domain(self.domain);
        add_source(&mut setup.problem, region, temperature, &power);
    }
}
