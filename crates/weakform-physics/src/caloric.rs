//! How ideal gases store heat.

use std::sync::Arc;

use weakform_symbolic::{Expr, Outside, Table};

/// An ideal gas made of one substance, or of several ones in constant proportions.
#[derive(Clone, Debug)]
pub struct PureGas {
    /// Gas constant per mass.
    pub gas_constant: f64,
    pub heat: StoredHeat,
}

/// The internal energy of an ideal gas.
#[derive(Clone, Debug)]
pub enum StoredHeat {
    /// It is proportional to the temperature, with this ratio of the heat capacities at
    /// constant pressure and volume.
    Constant { ratio: f64 },
    /// The energy per mass for each temperature.
    Varying {
        energy: Arc<Table>,
        /// The energy per mass and temperature at a typical temperature.
        typical: f64,
    },
}

impl PureGas {
    /// Changes of the temperature by this factor are resolved.
    const STEP: f64 = 1.02;
    /// Number of steps to both sides of the typical temperature, which cover a factor of 1000.
    const STEPS: i32 = 350;

    /// A gas whose heat capacity at constant pressure depends on the temperature.
    ///
    /// Beyond temperatures at which the function gives no value that is possible, the capacity
    /// stays the same. Returns nothing if this is so at the typical temperature.
    pub fn with_heat_capacity(
        gas_constant: f64,
        typical_temperature: f64,
        heat_capacity: &dyn Fn(f64) -> Option<f64>,
    ) -> Option<Self> {
        // That at a constant volume.
        let capacity = |temperature: f64| {
            let value = heat_capacity(temperature)? - gas_constant;
            (value.is_finite() && value > 0.0).then_some(value)
        };
        let place = |step: f64| typical_temperature * Self::STEP.powf(step);
        // The heat for each step, by the rule of Gauss with three points.
        let heat = |step: i32| {
            let (low, high) = (place(step.into()), place(f64::from(step) + 1.0));
            let (middle, half) = ((low + high) / 2.0, (high - low) / 2.0);
            let offset = 0.6_f64.sqrt() * half;
            let ends = capacity(middle - offset)? + capacity(middle + offset)?;
            Some(half * (5.0 * ends + 8.0 * capacity(middle)?) / 9.0)
        };
        capacity(typical_temperature)?;
        let above: Vec<f64> = (0..Self::STEPS).map_while(heat).collect();
        let below: Vec<f64> = (-Self::STEPS..0).rev().map_while(heat).collect();
        let first = -i32::try_from(below.len()).ok()?;
        let lowest = place(first.into());
        let mut energy = capacity(lowest).or_else(|| capacity(typical_temperature))? * lowest;
        let (mut temperatures, mut energies) = (vec![lowest], vec![energy]);
        for (index, heat) in below.iter().rev().chain(&above).enumerate() {
            energy += heat;
            temperatures.push(place(f64::from(first) + index as f64 + 1.0));
            energies.push(energy);
        }
        let table = Table::smooth(temperatures, energies, Outside::Linear).ok()?;
        Some(PureGas {
            gas_constant,
            heat: StoredHeat::Varying {
                typical: table.evaluate(typical_temperature, 0) / typical_temperature,
                energy: Arc::new(table),
            },
        })
    }

    pub fn is_constant(&self) -> bool {
        matches!(self.heat, StoredHeat::Constant { .. })
    }

    /// The internal energy per mass and temperature, on average below a typical temperature.
    pub(crate) fn typical_capacity(&self) -> f64 {
        match self.heat {
            StoredHeat::Constant { ratio } => self.gas_constant / (ratio - 1.0),
            StoredHeat::Varying { typical, .. } => typical,
        }
    }

    /// The internal energy per mass, which is zero at the absolute zero of the temperature.
    pub(crate) fn energy(&self, temperature: &Expr) -> Expr {
        match &self.heat {
            StoredHeat::Constant { .. } => self.typical_capacity() * temperature,
            StoredHeat::Varying { energy, .. } => temperature.look_up(energy),
        }
    }

    /// The heat capacity per mass at constant volume.
    pub(crate) fn heat_capacity(&self, temperature: &Expr) -> Expr {
        match &self.heat {
            StoredHeat::Constant { .. } => self.typical_capacity().into(),
            StoredHeat::Varying { energy, .. } => temperature.look_up_slope(energy),
        }
    }

    /// The ratio of the heat capacities at constant pressure and volume at a temperature.
    pub fn ratio(&self, temperature: f64) -> f64 {
        match &self.heat {
            StoredHeat::Constant { ratio } => *ratio,
            StoredHeat::Varying { energy, .. } => {
                1.0 + self.gas_constant / energy.evaluate(temperature, 1)
            }
        }
    }
}

/// Raises a positive value to a power that may vary.
pub(crate) fn power(base: &Expr, exponent: &Expr, constant: Option<f64>) -> Expr {
    match constant {
        Some(exponent) => base.pow(exponent),
        None => (base.ln() * exponent).exp(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn energy_follows_from_a_varying_heat_capacity() {
        // Nothing above 3000 is known.
        let capacity = |t: f64| (t < 3000.0).then_some(1000.0 + 0.2 * t);
        let gas = PureGas::with_heat_capacity(300.0, 400.0, &capacity).unwrap();
        let StoredHeat::Varying { energy, .. } = &gas.heat else {
            panic!("it varies");
        };
        let change = energy.evaluate(1500.0, 0) - energy.evaluate(500.0, 0);
        assert!(
            (change / (700.0e3 + 0.1 * 2.0e6) - 1.0).abs() < 1e-6,
            "{change}"
        );
        assert!((gas.ratio(1000.0) / (1200.0 / 900.0) - 1.0).abs() < 1e-3);
        assert!((gas.ratio(1e4) / (1600.0 / 1300.0) - 1.0).abs() < 2e-2);
        assert!(PureGas::with_heat_capacity(300.0, 4000.0, &capacity).is_none());
    }
}
