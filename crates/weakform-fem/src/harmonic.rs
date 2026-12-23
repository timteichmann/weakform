//! Solutions that oscillate with a given frequency.

use weakform_linalg::{CsrMatrix, GmresOptions, SparseLu, gmres, norm};
use weakform_symbolic::{Expr, Symbol};

use crate::solve::System;
use crate::{Error, Problem, State};

/// The imaginary unit in the equations of oscillating quantities.
///
/// Expressions may contain powers up to the third, but must not divide by it. It
/// takes the place of the time.
pub fn imaginary_unit() -> Expr {
    Expr::symbol(Symbol::Time)
}

/// Values that oscillate as the real part of `(real + i imaginary) exp(i ω t)`.
#[derive(Clone, Debug)]
pub struct Oscillation {
    pub angular_frequency: f64,
    real: Vec<f64>,
    imaginary: Vec<f64>,
}

impl Oscillation {
    /// The state at the moment when the phase `ω t` has the given value.
    ///
    /// Expressions with [`imaginary_unit`] only contribute their real part there.
    pub fn at_phase(&self, phase: f64) -> State {
        let (sin, cos) = phase.sin_cos();
        let combine = |a: f64, b: f64| -> Vec<f64> {
            let pairs = self.real.iter().zip(&self.imaginary);
            pairs
                .map(|(real, imaginary)| a * real + b * imaginary)
                .collect()
        };
        State {
            values: combine(cos, -sin),
            rates: combine(-self.angular_frequency * sin, -self.angular_frequency * cos),
            time: 0.0,
            time_step: 1.0,
            is_approaching: false,
        }
    }
}

/// Values of the imaginary unit for which the equations are evaluated.
const SAMPLES: [f64; 5] = [0.0, 1.0, -1.0, 2.0, -2.0];
/// Factors of these samples that give the real and imaginary part of a cubic
/// polynomial with real coefficients.
const REAL: [f64; 5] = [2.0, -0.5, -0.5, 0.0, 0.0];
const IMAGINARY: [f64; 5] = [-1.0, 1.5, -1.0 / 6.0, -1.0 / 3.0, 0.0];
/// Factors that give zero for a cubic polynomial.
const EXCESS: [f64; 5] = [6.0, -4.0, -4.0, 1.0, 1.0];

fn weighted_sum(samples: &[Vec<f64>], weights: [f64; 5]) -> Vec<f64> {
    let mut result = vec![0.0; samples[0].len()];
    for (sample, weight) in samples.iter().zip(weights) {
        for (value, sample) in result.iter_mut().zip(sample) {
            *value += weight * sample;
        }
    }
    result
}

/// Real and imaginary part of the samples of a quantity.
fn complex_parts(samples: &[Vec<f64>]) -> Result<[Vec<f64>; 2], Error> {
    let largest = |values: &[f64]| values.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
    let size = samples
        .iter()
        .map(|sample| largest(sample))
        .fold(0.0, f64::max);
    if largest(&weighted_sum(samples, EXCESS)) > 1e-9 * size {
        return Err(Error::ImaginaryUnit);
    }
    Ok([REAL, IMAGINARY].map(|weights| weighted_sum(samples, weights)))
}

/// The real matrix of twice the size that acts on alternating real and imaginary parts.
fn interleave(real: &CsrMatrix, imaginary: &CsrMatrix) -> CsrMatrix {
    let size = real.size();
    let mut starts = Vec::with_capacity(2 * size + 1);
    starts.push(0);
    let mut columns = Vec::with_capacity(4 * real.entry_count());
    let mut values = Vec::with_capacity(4 * real.entry_count());
    for row in 0..size {
        let (row_columns, a) = real.row(row);
        let (_, b) = imaginary.row(row);
        for part in 0..2 {
            for ((&column, &a), &b) in row_columns.iter().zip(a).zip(b) {
                columns.extend([2 * column, 2 * column + 1]);
                values.extend(if part == 0 { [a, -b] } else { [b, a] });
            }
            starts.push(columns.len());
        }
    }
    let mut matrix = CsrMatrix::from_pattern(starts, columns);
    matrix.values_mut().copy_from_slice(&values);
    matrix
}

impl Problem {
    /// Solves linear equations whose sources oscillate with the same frequency.
    ///
    /// Sources, prescribed values and material properties are complex numbers,
    /// written with [`imaginary_unit`]. Time derivatives become factors `i ω`.
    pub fn solve_harmonic(&self, angular_frequency: f64) -> Result<Oscillation, Error> {
        let mut system = System::new(self)?;
        let size = self.dof_count();
        let mut fixed = Vec::new();
        let mut prescribed = Vec::new();
        for time in SAMPLES {
            let mut state = State {
                time,
                ..self.zero_state()
            };
            fixed = self.apply_constraints(&mut state)?;
            prescribed.push(state.values);
        }
        let prescribed = complex_parts(&prescribed)?;
        let mut assemble = |state: &State, factor: f64| {
            system.matrix.set_zero();
            let matrix = Some(&mut system.matrix);
            let residual = self.assemble(
                &system.kernels,
                state,
                &vec![factor; self.fields.len()],
                matrix,
            );
            (system.matrix.values().to_vec(), residual.values)
        };
        let mut sample = |factor: f64| {
            let states = SAMPLES.map(|time| State {
                time,
                ..self.zero_state()
            });
            let samples = states.iter().map(|state| assemble(state, factor));
            let (matrices, sources): (Vec<_>, Vec<_>) = samples.unzip();
            Ok((complex_parts(&matrices)?, complex_parts(&sources)?))
        };
        // Rates are the values times `i ω`. They enter linearly, so their part is
        // the difference to the matrices without them.
        let (stiffness, source) = sample(0.0)?;
        let (total, _) = sample(angular_frequency)?;
        let mut real = system.matrix.clone();
        let mut imaginary = system.matrix.clone();
        for (index, value) in real.values_mut().iter_mut().enumerate() {
            *value = stiffness[0][index] - (total[1][index] - stiffness[1][index]);
        }
        for (index, value) in imaginary.values_mut().iter_mut().enumerate() {
            *value = stiffness[1][index] + (total[0][index] - stiffness[0][index]);
        }

        for (row, fixed) in fixed.iter_mut().enumerate() {
            let entries = real.row(row).1.iter().chain(imaginary.row(row).1);
            *fixed |= entries.into_iter().all(|&value| value == 0.0);
        }
        let mut matrix = interleave(&real, &imaginary);
        let mut target = vec![0.0; 2 * size];
        for i in (0..size).filter(|&i| fixed[i]) {
            target[2 * i] = prescribed[0][i];
            target[2 * i + 1] = prescribed[1][i];
        }
        let mut right = vec![0.0; 2 * size];
        matrix.multiply(&target, &mut right);
        for i in 0..size {
            for (part, source) in [source[0][i], source[1][i]].into_iter().enumerate() {
                let index = 2 * i + part;
                right[index] = if fixed[i] {
                    target[index]
                } else {
                    -source - right[index]
                };
            }
        }
        let fixed: Vec<bool> = fixed.iter().flat_map(|&fixed| [fixed; 2]).collect();
        crate::solve::eliminate(&mut matrix, &fixed);

        // Scale by the absolute values, because either part may vanish.
        let mut magnitude = real.clone();
        for row in 0..size {
            let (columns, values) = magnitude.row_mut(row);
            for ((value, other), &column) in
                values.iter_mut().zip(imaginary.row(row).1).zip(columns)
            {
                let is_fixed = fixed[2 * row] || fixed[2 * column as usize];
                *value = match is_fixed {
                    true if row == column as usize => 1.0,
                    true => 0.0,
                    false => value.hypot(*other),
                };
            }
        }
        let scale: Vec<f64> = self
            .scaling(&magnitude)
            .iter()
            .flat_map(|&s| [s; 2])
            .collect();
        matrix.scale_symmetrically(&scale);
        for ((value, scale), fixed) in right.iter_mut().zip(&scale).zip(&fixed) {
            *value *= if *fixed { 1.0 / scale } else { *scale };
        }
        let mut solution = vec![0.0; 2 * size];
        if norm(&right) > 0.0 {
            let factors = SparseLu::new(&matrix);
            let options = GmresOptions {
                tolerance: 1e-12,
                max_iterations: 30,
                restart: 30,
            };
            let outcome = gmres(&matrix, &factors, &right, &mut solution, &options);
            if outcome.relative_residual.is_nan() || outcome.relative_residual > 1e-6 {
                return Err(Error::Singular);
            }
        }
        for (value, scale) in solution.iter_mut().zip(&scale) {
            *value *= scale;
        }

        let part = |first: usize| solution.iter().skip(first).step_by(2).copied().collect();
        let result = Oscillation {
            angular_frequency,
            real: part(0),
            imaginary: part(1),
        };
        // In a linear problem the matrices do not depend on the solution.
        let matrix_at = |state: &State| {
            let mut matrix = system.matrix.clone();
            matrix.set_zero();
            self.assemble(&system.kernels, state, &self.no_rates(), Some(&mut matrix));
            matrix.values().to_vec()
        };
        let reference = matrix_at(&self.zero_state());
        let size = reference.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        for phase in [0.0, 1.0] {
            let changed = matrix_at(&result.at_phase(phase));
            let mut pairs = changed.iter().zip(&reference);
            if pairs.any(|(a, b)| (a - b).abs() > 1e-6 * size) {
                return Err(Error::NotLinear);
            }
        }
        Ok(result)
    }
}
