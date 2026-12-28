//! Reactions at electrodes, ions in concentrated electrolytes, and particles that take up
//! what reacts.

use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::species::{FARADAY, GAS_CONSTANT};

/// `exp(x)`, continued by its tangent where it would exceed all practical values.
///
/// Newton's method may pass through such values on its way.
fn bounded_exp(x: &Expr) -> Expr {
    const LIMIT: f64 = 60.0;
    let inner = x.min(&LIMIT.into());
    inner.exp() * (1.0 + (x - &inner))
}

/// How a reaction at an electrode follows from the overpotential.
pub struct Kinetics {
    /// Current per area in both directions without overpotential.
    pub exchange_current: Expr,
    /// Coefficients of the anodic and the cathodic direction.
    pub transfer: [Expr; 2],
    pub temperature: Expr,
    /// Whether the current is proportional to the overpotential.
    pub is_linear: bool,
}

impl Kinetics {
    /// The current per area from the electrode into the electrolyte by Butler and Volmer.
    pub fn current(&self, overpotential: &Expr) -> Expr {
        let relative = FARADAY * overpotential / (GAS_CONSTANT * &self.temperature);
        let [anodic, cathodic] = &self.transfer;
        if self.is_linear {
            return &self.exchange_current * (anodic + cathodic) * relative;
        }
        let forward = bounded_exp(&(anodic * &relative));
        let backward = bounded_exp(&-(cathodic * &relative));
        &self.exchange_current * (forward - backward)
    }
}

/// An electrolyte with a single salt of equally charged ions.
pub struct Electrolyte {
    pub potential: Field,
    /// Conductivity as it acts in the pores, if there are any.
    pub conductivity: Expr,
    pub temperature: Expr,
    pub salt: Option<Salt>,
}

pub struct Salt {
    pub concentration: Field,
    /// Diffusivity as it acts in the pores.
    pub diffusivity: Expr,
    /// The share of the current that cations carry without differences in concentration.
    pub transference: Expr,
    /// `1 + d(ln f)/d(ln c)` with the activity coefficient `f`.
    pub thermodynamic_factor: Expr,
    /// Elementary charges per ion.
    pub charge: Expr,
}

impl Electrolyte {
    /// The current that ions carry. The potential is that of an electrode at which the
    /// cations react.
    pub fn current(&self, problem: &Problem) -> Vec<Expr> {
        /// In mol/m³, far below everything that matters.
        const SMALL: f64 = 1e-6;
        let axes = 0..problem.dimension();
        axes.map(|axis| {
            let mut slope = -self.potential.derivative(0, axis);
            if let Some(salt) = &self.salt {
                let concentration = salt.concentration;
                let voltage = 2.0 * GAS_CONSTANT * &self.temperature / (&salt.charge * FARADAY);
                let part = (1.0 - &salt.transference) * &salt.thermodynamic_factor;
                let change = concentration.derivative(0, axis);
                slope = slope + voltage * part * change / concentration.value(0).max(&SMALL.into());
            }
            &self.conductivity * slope
        })
        .collect()
    }
}

impl Salt {
    /// The amount of cations that moves through a unit area per time, for a given current.
    pub fn flux(&self, current: &[Expr]) -> Vec<Expr> {
        let axes = current.iter().enumerate();
        axes.map(|(axis, current)| {
            let carried = &self.transference * current / (&self.charge * FARADAY);
            carried - &self.diffusivity * self.concentration.derivative(0, axis)
        })
        .collect()
    }
}

/// Diffusion along the radius of small spheres, of which there are many at each point.
///
/// Polynomials in the square of the radius are determined by their values at the points of
/// Gauss and Radau. The last one is at the surface. The amount in a sphere changes exactly by what
/// passes through its surface.
pub struct Spheres {
    /// Squares of the radius at the points, relative to the surface.
    squares: Vec<f64>,
    /// Integrals over the relative radius with its square as weight. Their sum is 1/3.
    weights: Vec<f64>,
    /// `slopes[i][j]` is the derivative of polynomial `j` by the square at point `i`.
    slopes: Vec<Vec<f64>>,
}

impl Spheres {
    /// # Panics
    /// If there are less than 2 points or more than 12.
    pub fn new(count: usize) -> Self {
        assert!((2..=12).contains(&count));
        let mut squares = inner_points(count - 1);
        squares.push(1.0);
        // The product of all differences to other points.
        let scales: Vec<f64> = (0..count)
            .map(|i| {
                let others = (0..count).filter(|&k| k != i);
                others.map(|k| squares[i] - squares[k]).product()
            })
            .collect();
        let slopes = (0..count)
            .map(|i| {
                let mut row: Vec<f64> = (0..count)
                    .map(|j| match i == j {
                        true => 0.0,
                        false => scales[i] / scales[j] / (squares[i] - squares[j]),
                    })
                    .collect();
                row[i] = -row.iter().sum::<f64>();
                row
            })
            .collect();
        let weights = (0..count)
            .map(|i| {
                // Coefficients of the polynomial that is one at this point.
                let mut polynomial = vec![1.0 / scales[i]];
                for k in (0..count).filter(|&k| k != i) {
                    let mut next = vec![0.0; polynomial.len() + 1];
                    for (power, value) in polynomial.iter().enumerate() {
                        next[power + 1] += value;
                        next[power] -= squares[k] * value;
                    }
                    polynomial = next;
                }
                let powers = polynomial.iter().enumerate();
                powers
                    .map(|(power, value)| value / (2 * power + 3) as f64)
                    .sum()
            })
            .collect();
        Spheres {
            squares,
            weights,
            slopes,
        }
    }

    /// The mean over the volume of a sphere.
    pub fn mean(&self, field: Field) -> Expr {
        let weights = self.weights.iter().enumerate();
        sum(weights.map(|(i, weight)| 3.0 * weight * field.value(i)))
    }

    /// Adds diffusion with an outflow per area of the surface.
    ///
    /// The field has one component per point. The `diffusivity` gets the value at a point.
    pub fn add(
        &self,
        problem: &mut Problem,
        region: Region,
        field: Field,
        radius: &Expr,
        diffusivity: &dyn Fn(&Expr) -> Expr,
        outflow: &Expr,
    ) {
        let count = self.squares.len();
        assert_eq!(field.components(), count);
        let fluxes: Vec<Expr> = (0..count)
            .map(|k| {
                let slope = sum((0..count).map(|j| self.slopes[k][j] * field.value(j)));
                let weight = 4.0 * self.squares[k] * self.weights[k];
                weight * diffusivity(&field.value(k)) * slope / radius.pow(2.0)
            })
            .collect();
        for i in 0..count {
            let slot = field.value_slot(i);
            problem.add_term(region, slot, self.weights[i] * field.rate(i));
            let spread = sum((0..count).map(|k| self.slopes[k][i] * &fluxes[k]));
            problem.add_term(region, slot, spread);
        }
        problem.add_term(region, field.value_slot(count - 1), outflow / radius);
    }
}

/// Zeros of the polynomial of a degree that is orthogonal to all lower ones on 0..1 with the
/// weight `(1 - x) * sqrt(x)`, in ascending order.
fn inner_points(degree: usize) -> Vec<f64> {
    // Three terms of the recurrence of the polynomials of Jacobi with a = 1 and b = 1/2.
    let (a, b) = (1.0, 0.5);
    let value = |x: f64| {
        let z = 2.0 * x - 1.0;
        let (mut last, mut current) = (0.0, 1.0);
        for n in 1..=degree {
            let n = n as f64;
            let s = 2.0 * n + a + b;
            let next = if n == 1.0 {
                0.5 * (a - b + (a + b + 2.0) * z)
            } else {
                let factor = (s - 1.0) * (s * (s - 2.0) * z + a * a - b * b);
                let other = 2.0 * (n + a - 1.0) * (n + b - 1.0) * s;
                (factor * current - other * last) / (2.0 * n * (n + a + b) * (s - 2.0))
            };
            (last, current) = (current, next);
        }
        current
    };
    // All zeros are far enough apart to be separated by a fine grid.
    const STEPS: usize = 4000;
    let mut zeros = Vec::new();
    for step in 0..STEPS {
        let [mut low, mut high] = [step, step + 1].map(|i| i as f64 / STEPS as f64);
        if (value(low) < 0.0) == (value(high) < 0.0) {
            continue;
        }
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            if (value(middle) < 0.0) == (value(low) < 0.0) {
                low = middle;
            } else {
                high = middle;
            }
        }
        zeros.push(0.5 * (low + high));
    }
    assert_eq!(zeros.len(), degree);
    zeros
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_in_spheres_integrate_exactly() {
        for count in 2..=12 {
            let spheres = Spheres::new(count);
            // The integral of `s^(2 k + 2)` over 0..1.
            for power in 0..2 * count - 1 {
                let points = spheres.squares.iter().zip(&spheres.weights);
                let found: f64 = points.map(|(x, w)| w * x.powi(power as i32)).sum();
                let exact = 1.0 / (2 * power + 3) as f64;
                assert!(
                    (found - exact).abs() < 1e-8,
                    "{count} {power}: {found} {exact}"
                );
            }
            // The slope of the square of `x`.
            for (x, row) in spheres.squares.iter().zip(&spheres.slopes) {
                let values = spheres.squares.iter().map(|x| x * x);
                let found: f64 = row.iter().zip(values).map(|(a, b)| a * b).sum();
                let exact = if count > 2 { 2.0 * x } else { found };
                assert!((found - exact).abs() < 1e-8);
            }
        }
    }
}
