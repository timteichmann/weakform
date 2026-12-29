//! Functions of Bessel for waves in a plane.

use std::f64::consts::{FRAC_PI_4, PI};

/// Euler's constant.
const EULER: f64 = std::f64::consts::EULER_GAMMA;
/// Above this, series for large arguments are accurate.
const LARGE: f64 = 14.0;

/// The functions of both kinds of the orders zero and one: `[J0, Y0, J1, Y1]`.
pub(super) fn bessel(x: f64) -> [f64; 4] {
    if x < LARGE { series(x) } else { asymptotic(x) }
}

fn series(x: f64) -> [f64; 4] {
    let square = x * x / 4.0;
    let logarithm = (x / 2.0).ln() + EULER;
    let half = x / 2.0;
    // Terms of both orders, and sums of inverse numbers.
    let (mut zero, mut one, mut sum) = (1.0, half, 0.0);
    let [mut j0, mut y0, mut j1, mut y1] = [1.0, 0.0, half, half];
    for k in 1..=60 {
        let n = f64::from(k);
        zero *= -square / (n * n);
        one *= -square / (n * (n + 1.0));
        sum += 1.0 / n;
        j0 += zero;
        y0 -= zero * sum;
        j1 += one;
        y1 += one * (2.0 * sum + 1.0 / (n + 1.0));
        if one.abs() < 1e-18 && zero.abs() < 1e-18 {
            break;
        }
    }
    [
        j0,
        2.0 / PI * (logarithm * j0 + y0),
        j1,
        2.0 / PI * (logarithm * j1 - 1.0 / x) - y1 / PI,
    ]
}

fn asymptotic(x: f64) -> [f64; 4] {
    let part = |order: f64| {
        // Sums of even and of odd terms, up to the smallest one.
        let (mut term, mut sums) = (1.0_f64, [1.0, 0.0]);
        for k in 1..60 {
            let n = f64::from(k);
            let next = term * (4.0 * order * order - (2.0 * n - 1.0).powi(2)) / (8.0 * n * x);
            if next.abs() > term.abs() && k > 2 || next.abs() < 1e-18 {
                break;
            }
            term = next;
            let sign = if k / 2 % 2 == 0 { 1.0 } else { -1.0 };
            sums[k as usize % 2] += sign * term;
        }
        let (sin, cos) = (x - order * PI / 2.0 - FRAC_PI_4).sin_cos();
        let size = (2.0 / (PI * x)).sqrt();
        [
            size * (sums[0] * cos - sums[1] * sin),
            size * (sums[0] * sin + sums[1] * cos),
        ]
    };
    let [[j0, y0], [j1, y1]] = [0.0, 1.0].map(part);
    [j0, y0, j1, y1]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tabulated values, and the exact relation between both kinds.
    #[test]
    fn functions_agree_with_tables() {
        let [j0, y0, j1, y1] = bessel(1.0);
        for (found, expected) in [
            (j0, 0.765_197_686_557_967),
            (y0, 0.088_256_964_215_677),
            (j1, 0.440_050_585_744_934),
            (y1, -0.781_212_821_300_289),
        ] {
            assert!((found - expected).abs() < 1e-14, "{found} {expected}");
        }
        for x in [1e-3, 0.3, 5.0, 13.9, 14.1, 40.0, 300.0] {
            let [j0, y0, j1, y1] = bessel(x);
            let determinant = (j1 * y0 - j0 * y1) * PI * x / 2.0;
            assert!((determinant - 1.0).abs() < 1e-10, "{x}: {determinant}");
        }
        let [near, far] = [series(LARGE), asymptotic(LARGE)];
        for (a, b) in near.iter().zip(far) {
            assert!((a - b).abs() < 1e-10, "{a} {b}");
        }
    }
}
