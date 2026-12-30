//! How the radiation of a black body is spread over wavelengths.

use std::f64::consts::PI;
use std::sync::{Arc, OnceLock};

use weakform_symbolic::{Expr, Outside, Table};

/// Second radiation constant in m K (CODATA).
const SECOND: f64 = 1.438_776_877e-2;

/// The part of the radiation of a black body below a wavelength times its temperature.
fn part_below(product: f64) -> f64 {
    let x = SECOND / product;
    let factor = 15.0 / PI.powi(4);
    if x < 1.0 {
        // The integral of x³/(exp(x) - 1) from zero as a power series.
        let squares = [
            1.0 / 60.0,
            -1.0 / 5040.0,
            1.0 / 272_160.0,
            -1.0 / 13_305_600.0,
            1.0 / 622_702_080.0,
        ];
        let sum = squares.iter().rev().fold(0.0, |sum, a| sum * x * x + a);
        return 1.0 - factor * x.powi(3) * (1.0 / 3.0 - x / 8.0 + x * x * sum);
    }
    let terms = (1..60).map(|n| {
        let n = f64::from(n);
        let powers = x.powi(3) + 3.0 * x * x / n + 6.0 * x / (n * n) + 6.0 / n.powi(3);
        (-n * x).exp() / n * powers
    });
    factor * terms.sum::<f64>()
}

/// The part of the radiation of a black body with a temperature below a wavelength.
pub fn black_part(wavelength: f64, temperature: &Expr) -> Expr {
    static TABLE: OnceLock<Arc<Table>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        // Almost everything lies between these products in m K.
        const RANGE: [f64; 2] = [2e-4, 1.0];
        const COUNT: u32 = 4000;
        let [start, end] = RANGE.map(f64::ln);
        let places = (0..=COUNT).map(|i| start + (end - start) * f64::from(i) / f64::from(COUNT));
        let places: Vec<f64> = places.collect();
        let values = places.iter().map(|place| part_below(place.exp())).collect();
        let table = Table::smooth(places, values, Outside::Constant);
        Arc::new(table.expect("the places ascend"))
    });
    // An iteration may pass through impossible temperatures.
    let product = wavelength * temperature.max(&1.0.into());
    product.ln().look_up(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parts_of_black_radiation() {
        // Both series meet, and the maximum of the spectrum has a quarter below it.
        let near = [0.999_999, 1.000_001].map(|x| part_below(SECOND / x));
        assert!((near[0] - near[1]).abs() < 1e-6 && near[0] > near[1]);
        assert!((part_below(2.897_772e-3) - 0.2501).abs() < 1e-4);
        assert!(part_below(1e-4) < 1e-12);
        // Compared with an integral over Planck's law.
        let x = SECOND / 5e-3;
        let step = 1e-4;
        let places = (0..500_000).map(|i| x + (f64::from(i) + 0.5) * step);
        let sum: f64 = places.map(|x| x.powi(3) / x.exp_m1()).sum();
        let expected = 15.0 / PI.powi(4) * sum * step;
        assert!((part_below(5e-3) - expected).abs() < 1e-8);
    }
}
