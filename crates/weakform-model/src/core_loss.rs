//! Losses in sheets of steel and other cores of machines and transformers.
//!
//! They are the sum of three parts: hysteresis, currents around the cross-section of each sheet,
//! and the excess due to moving walls of magnetic domains. The field is that without losses.

use std::f64::consts::TAU;

use weakform_mesh::DomainId;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::Entry;
use crate::formula::split_list;
use crate::setup::{Setup, magnitude};

/// `(2π)^1.5` times the mean of `|cos|^1.5`, between the excess loss for an oscillation and
/// that for a rate of the flux density.
const EXCESS_OF_OSCILLATION: f64 = 8.763364804397916;

/// What the loss follows from: the flux density and its rate, or the real and the imaginary
/// part of its amplitude and the angular frequency.
pub(crate) enum Change {
    Rate(Vec<Expr>, Vec<Expr>),
    Oscillation(Vec<Expr>, f64),
}

/// Whether a domain consists of sheets, which currents perpendicular to them cannot cross.
pub(crate) fn is_laminated(setup: &Setup<'_>, domain: DomainId) -> Result<bool, ModelError> {
    let thickness = setup.property_entry(domain, "lamination_thickness")?;
    Ok(thickness.is_some())
}

/// The loss per volume in a domain, if its material has any.
pub(crate) fn core_loss(
    setup: &Setup<'_>,
    domain: DomainId,
    change: &Change,
) -> Result<Option<Expr>, ModelError> {
    let mut parts = Vec::new();
    if let Some(entry) = setup.property_entry(domain, "hysteresis_loss")? {
        let (factor, exponent) = read_hysteresis(setup, domain, entry)?;
        parts.push(match change {
            Change::Oscillation(amplitude, frequency) => {
                frequency / TAU * factor * power(&magnitude(amplitude), &exponent)
            }
            // The same for an oscillation, and it does not need its period.
            Change::Rate(flux, rate) => {
                let products = flux.iter().zip(rate).map(|(b, change)| (b * change).abs());
                let strength = power(&magnitude(flux), &(&exponent - 2.0));
                0.25 * factor * exponent * strength * sum(products)
            }
        });
    }
    if is_laminated(setup, domain)? {
        let thickness = setup.property(domain, "lamination_thickness")?;
        let conductivity = setup.property(domain, "electrical_conductivity")?;
        let square = match change {
            // The mean of the square of an oscillation is half of that of its amplitude.
            Change::Oscillation(amplitude, frequency) => {
                0.5 * frequency * frequency * sum(amplitude.iter().map(|b| b.pow(2.0)))
            }
            Change::Rate(_, rate) => sum(rate.iter().map(|change| change.pow(2.0))),
        };
        parts.push(conductivity * thickness.pow(2.0) / 12.0 * square);
    }
    if let Some(factor) = setup.optional_property(domain, "excess_loss")? {
        parts.push(match change {
            Change::Oscillation(amplitude, frequency) => {
                factor * (frequency / TAU * magnitude(amplitude)).pow(1.5)
            }
            Change::Rate(_, rate) => factor / EXCESS_OF_OSCILLATION * magnitude(rate).pow(1.5),
        });
    }
    Ok((!parts.is_empty()).then(|| sum(parts)))
}

/// The factor and the exponent of the flux density, 2 by default.
fn read_hysteresis(
    setup: &Setup<'_>,
    domain: DomainId,
    entry: &Entry,
) -> Result<(Expr, Expr), ModelError> {
    let count = split_list(&entry.value).len();
    if count > 2 {
        return Err(entry.error("Factor and exponent required"));
    }
    let values = setup.vector_property(domain, "hysteresis_loss", count)?;
    let values = values.expect("the entry exists");
    let exponent = values.get(1).cloned().unwrap_or_else(|| 2.0.into());
    Ok((values[0].clone(), exponent))
}

fn power(base: &Expr, exponent: &Expr) -> Expr {
    match crate::formula::constant(exponent) {
        Some(exponent) => base.pow(exponent),
        None => (exponent * base.ln()).exp(),
    }
}

/// The time derivative of a combination of the derivatives of fields.
pub(crate) fn rate_of(value: &Expr) -> Expr {
    value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => {
            let part = slot.part.to_rate()?;
            Some(Expr::symbol(Symbol::Field(weakform_symbolic::Slot {
                part,
                ..slot
            })))
        }
        _ => None,
    })
}
