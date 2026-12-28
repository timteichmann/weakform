//! The section `[fatigue]`: how many cycles of a load a solid endures.
//!
//! The solution is that for the load at one end of each cycle. All stresses change in
//! proportion to it. The life follows from a power law for the amplitude of the equivalent
//! stress, corrected for its mean value.

use crate::ModelError;
use crate::document::Section;
use crate::physics::Active;
use crate::setup::Setup;

/// Lives for amplitudes below this fraction of the strength have no meaning.
const LEAST: f64 = 1e-3;

/// Cycles and safety of parts without a fatigue strength.
const UNLIMITED: f64 = 1e30;

/// How the mean stress counts.
enum Mean {
    /// A straight line down to the ultimate strength (Goodman).
    Goodman,
    /// The product of the amplitude and the largest stress (Smith, Watson and Topper).
    Product,
    Ignored,
}

/// Defines `fatigue_life` and `fatigue_safety`.
pub(crate) fn add_fatigue(
    setup: &mut Setup<'_>,
    solid: Option<&Active<'_>>,
) -> Result<(), ModelError> {
    let Some(section) = setup.document.section("fatigue") else {
        return Ok(());
    };
    let Some(solid) = solid else {
        return Err(ModelError::new(section.line, "[fatigue] requires [solid]"));
    };
    let ratio = match section.get("stress_ratio") {
        Some(entry) => {
            let ratio = entry.number(&setup.given)?;
            if !(-1.0..1.0).contains(&ratio) {
                return Err(entry.error("Valid range: -1 ≤ value < 1"));
            }
            ratio
        }
        None => -1.0,
    };
    let mean = read_mean(section)?;
    let cycles = match section.get("cycles") {
        Some(entry) => Some(entry.positive(&setup.given)?),
        None => None,
    };
    let axes = match setup.is_axisymmetric() {
        true => ["r", "z", "t"],
        false => ["x", "y", "z"],
    };
    let name = |axis: &str| setup.names[&format!("s{axis}{axis}")].clone();
    let trace = weakform_symbolic::sum(axes.map(name));
    let size = setup.names["von_mises"].clone();
    // Compression lowers the mean stress. Shear without either counts as tension.
    let sign = 1.0 + 200.0 * trace.min(&0.0.into()) / (&size + 1e-30);
    let stress = &size * sign.max(&(-1.0).into());
    let amplitude = 0.5 * (1.0 - ratio) * &size;
    let average = 0.5 * (1.0 + ratio) * &stress;

    let (mut lives, mut factors) = (Vec::new(), Vec::new());
    for &domain in &solid.domains {
        let Some(values) = setup.vector_property(domain, "fatigue_strength", 2)? else {
            continue;
        };
        let [strength, exponent] = [0, 1].map(|i| values[i].clone());
        if crate::formula::constant(&exponent).is_some_and(|exponent| exponent >= 0.0) {
            let entry = setup.property_entry(domain, "fatigue_strength")?;
            let entry = entry.expect("it was read before");
            return Err(entry.error("Exponent < 0 required"));
        }
        let ultimate = match mean {
            Mean::Goodman if ratio > -1.0 => Some(setup.property(domain, "ultimate_strength")?),
            _ => None,
        };
        // The amplitude around zero with the same life.
        let pull = average.max(&0.0.into());
        let equal = match (&mean, &ultimate) {
            (Mean::Product, _) => {
                let highest = stress.max(&(ratio * &stress)).max(&0.0.into());
                (highest * &amplitude).sqrt()
            }
            (_, Some(ultimate)) => &amplitude / (1.0 - &pull / ultimate).max(&1e-6.into()),
            _ => amplitude.clone(),
        };
        let relative = (equal.clone() / &strength).max(&LEAST.into());
        lives.push((domain, 0.5 * (relative.ln() / &exponent).exp()));
        if let Some(cycles) = cycles {
            let allowed = &strength * (&exponent * (2.0 * cycles).ln()).exp();
            // The factor for the load, which changes amplitude and mean value alike.
            let use_of_strength = match &ultimate {
                Some(ultimate) => &amplitude / &allowed + pull / ultimate,
                None => equal / &allowed,
            };
            factors.push((domain, 1.0 / use_of_strength.max(&LEAST.into())));
        }
    }
    if lives.is_empty() {
        let message = "[fatigue]: material property \"fatigue_strength\" missing";
        return Err(ModelError::new(section.line, message));
    }
    for (name, values) in [("fatigue_life", lives), ("fatigue_safety", factors)] {
        if values.is_empty() {
            continue;
        }
        let domains: Vec<_> = values.iter().map(|(domain, _)| *domain).collect();
        // Other parts have no limit.
        let value = setup.either(&domains, &setup.piecewise(&values), &UNLIMITED.into());
        setup.define(name, value.clone())?;
        setup.output(name, vec![value]);
    }
    Ok(())
}

fn read_mean(section: &Section) -> Result<Mean, ModelError> {
    match section.get("mean_stress") {
        None => Ok(Mean::Goodman),
        Some(entry) => match entry.value.as_str() {
            "goodman" => Ok(Mean::Goodman),
            "smith_watson_topper" => Ok(Mean::Product),
            "ignored" => Ok(Mean::Ignored),
            _ => Err(entry.error("Valid values: goodman, smith_watson_topper, ignored")),
        },
    }
}
