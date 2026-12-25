//! Rubber of which part of the deformation is not elastic.

use weakform_symbolic::{Expr, sum};

use crate::operators::{Tensor, trace};

/// The energy per initial volume, as a sum of coefficients times powers of `I1 - 3` and
/// `I2 - 3`. `I1` and `I2` are the invariants of the stretch without the change of volume.
pub type RubberEnergy = [(Expr, [i32; 2])];

/// Derivatives of the energy by both invariants.
pub(crate) fn slopes(energy: &RubberEnergy, invariants: &[Expr; 2]) -> [Expr; 2] {
    std::array::from_fn(|k| {
        let terms = energy.iter().filter(|(_, powers)| powers[k] > 0);
        sum(terms.map(|(coefficient, powers)| {
            let mut term = coefficient * f64::from(powers[k]);
            for (i, invariant) in invariants.iter().enumerate() {
                let power = powers[i] - i32::from(i == k);
                if power > 0 {
                    term = term * invariant.pow(f64::from(power));
                }
            }
            term
        }))
    })
}

/// The stress without its mean part for a logarithmic strain that is elastic, and which
/// does work with it.
///
/// Only the part of the strain that keeps the volume matters. The mean stress is that
/// which keeps the volume of rubber.
pub fn rubber_deviator(energy: &RubberEnergy, strain: &Tensor) -> Tensor {
    let mean = trace(strain) / 3.0;
    let twice: Tensor = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                2.0 * (&strain[i][i] - &mean)
            } else {
                2.0 * &strain[i][j]
            }
        })
    });
    let square: Tensor = std::array::from_fn(|i| {
        std::array::from_fn(|j| sum((0..3).map(|k| &twice[i.min(j)][k] * &twice[k][i.max(j)])))
    });
    // Each power of a tensor without trace is a sum of the lower ones:
    // its third power is `half` times itself plus `determinant` times the unit tensor.
    let half = 0.5 * trace(&square);
    let determinant = sum((0..3).map(|j| {
        let (a, b) = ((j + 1) % 3, (j + 2) % 3);
        &twice[0][j] * (&twice[1][a] * &twice[2][b] - &twice[1][b] * &twice[2][a])
    }));
    let [first, inverse] = [determinant.clone(), -determinant].map(|d| exponential(&half, &d));
    let invariant = |[a, _, c]: &[Expr; 3]| 3.0 * a + 2.0 * c * &half - 3.0;
    let slopes = slopes(energy, &[invariant(&first), invariant(&inverse)]);
    let along = 2.0 * (&slopes[0] * &first[1] + &slopes[1] * &inverse[1]);
    let across = 2.0 * (&slopes[0] * &first[2] - &slopes[1] * &inverse[2]);
    let mean = 2.0 / 3.0 * &half;
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let deviator = if i == j {
                &square[i][i] - &mean
            } else {
                square[i][j].clone()
            };
            &along * &twice[i][j] + &across * deviator
        })
    })
}

/// Factors of the unit tensor, a tensor without trace and its square in the exponential
/// of the tensor, by scaling and squaring. Its third power is `half` times itself plus
/// `determinant`.
fn exponential(half: &Expr, determinant: &Expr) -> [Expr; 3] {
    /// The series is that of a part of the tensor, whose exponential is then squared
    /// so many times. With these, results are exact to 1e-7 for sevenfold lengths.
    const HALVINGS: i32 = 2;
    const TERMS: i32 = 12;
    let scale = 0.5_f64.powi(HALVINGS);
    // The same for the part.
    let (half, determinant) = (half * scale.powi(2), determinant * scale.powi(3));
    let zero = || Expr::constant(0.0);
    // 1 + x (1 + x/2 (1 + x/3 (...)))
    let mut result = [Expr::constant(1.0), zero(), zero()];
    for n in (1..=TERMS).rev() {
        let [a, b, c] = result.map(|value| value / f64::from(n));
        result = [&determinant * &c + 1.0, a + &half * c, b];
    }
    for _ in 0..HALVINGS {
        let [a, b, c] = result;
        let (third, fourth) = (2.0 * &b * &c, c.pow(2.0));
        result = [
            a.pow(2.0) + &third * &determinant,
            2.0 * &a * &b + &third * &half + &fourth * &determinant,
            2.0 * &a * &c + b.pow(2.0) + &fourth * &half,
        ];
    }
    let [a, b, c] = result;
    [a, b * scale, c * scale.powi(2)]
}
