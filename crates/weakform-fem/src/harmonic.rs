//! Solutions that oscillate with a given frequency.

use std::ops::Range;
use std::sync::Arc;

use weakform_kernels::add_scaled;
use weakform_linalg::{
    Analysis, CsrMatrix, GmresOptions, Multigrid, MultigridOptions, Nodes, gmres, norm,
};
use weakform_symbolic::{Expr, Symbol};

use crate::assembly::Kernel;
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
const SAMPLES: [f64; 7] = [0.0, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0];
/// Factors of these samples that give the real and imaginary part of a cubic
/// polynomial with real coefficients.
const REAL: [f64; 7] = [2.0, -0.5, -0.5, 0.0, 0.0, 0.0, 0.0];
const IMAGINARY: [f64; 7] = [-1.0, 1.5, -1.0 / 6.0, -1.0 / 3.0, 0.0, 0.0, 0.0];
/// Factors that give zero for a cubic polynomial, for even functions and for odd ones.
const EXCESSES: [[f64; 7]; 2] = [
    [6.0, -4.0, -4.0, 1.0, 1.0, 0.0, 0.0],
    [0.0, 5.0, -5.0, -4.0, 4.0, 1.0, -1.0],
];

fn weighted_sum(samples: &[Vec<f64>], weights: [f64; 7]) -> Vec<f64> {
    let mut result = vec![0.0; samples[0].len()];
    for (sample, weight) in samples.iter().zip(weights) {
        for (value, sample) in result.iter_mut().zip(sample) {
            *value += weight * sample;
        }
    }
    result
}

/// Real and imaginary part of the samples of a quantity. The values of each part have the same
/// unit, so that only they are compared with each other.
fn complex_parts(
    samples: &[Vec<f64>],
    parts: impl Iterator<Item = Range<usize>>,
) -> Result<[Vec<f64>; 2], Error> {
    let largest = |values: &[f64]| values.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
    let excesses = EXCESSES.map(|weights| weighted_sum(samples, weights));
    for part in parts {
        let sizes = samples.iter().map(|sample| largest(&sample[part.clone()]));
        let size = sizes.fold(0.0, f64::max);
        let is_excessive = |excess: &Vec<f64>| largest(&excess[part.clone()]) > 1e-9 * size;
        if excesses.iter().any(is_excessive) {
            return Err(Error::ImaginaryUnit);
        }
    }
    Ok([REAL, IMAGINARY].map(|weights| weighted_sum(samples, weights)))
}

/// Kernels that do not depend on the imaginary unit, those that are linear in it, and others.
type Degrees = [Vec<Kernel>; 3];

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

/// Larger problems in three dimensions are solved iteratively if possible.
const DIRECT_LIMIT: usize = 20_000;
/// Relative error above which factors with single precision are not good enough.
const NEEDED_ACCURACY: f64 = 1e-9;
/// Iterations after which factors are used instead.
const MOST_ITERATIONS: usize = 300;
/// Damping that is added for the coarse grids, relative to the inertia. Without it, waves that
/// they do not resolve would be amplified.
const DAMPING: f64 = 1.0;

impl Problem {
    /// The unknowns at each point with their real and imaginary parts.
    fn complex_nodes(&self, fixed: &[bool], scale: &[f64]) -> Nodes {
        let nodes = self.nodes(fixed, scale, true);
        let count = nodes.mode_count;
        let unknowns = nodes.unknowns.iter().flat_map(|&unknown| match unknown {
            u32::MAX => [u32::MAX; 2],
            unknown => [2 * unknown, 2 * unknown + 1],
        });
        let mut modes = Vec::with_capacity(4 * nodes.modes.len());
        for modes_of_one in nodes.modes.chunks_exact(count.max(1)) {
            for part in 0..2 {
                let entries = modes_of_one.iter();
                modes.extend(entries.flat_map(|&m| if part == 0 { [m, 0.0] } else { [0.0, m] }));
            }
        }
        Nodes {
            size: 2 * nodes.size,
            unknowns: unknowns.collect(),
            mode_count: 2 * count,
            modes,
        }
    }

    /// The unknowns of each field.
    fn field_ranges(&self) -> impl Iterator<Item = Range<usize>> {
        self.fields.iter().map(|field| self.dof_range(field))
    }

    /// Assembles the matrix and the sources at rest, each with a real and an imaginary part.
    fn sample_harmonic(
        &self,
        [real, linear, others]: &Degrees,
        factor: f64,
        pattern: &mut CsrMatrix,
    ) -> Result<[[Vec<f64>; 2]; 2], Error> {
        let sizes = [pattern.values().len(), self.dof_count()];
        let mut sums = sizes.map(|size| [vec![0.0; size], vec![0.0; size]]);
        let mut assemble = |kernels: &[Kernel], time: f64| {
            let state = State {
                time,
                ..self.zero_state()
            };
            pattern.set_zero();
            let factors = vec![factor; self.fields.len()];
            let residual = self.assemble(kernels, &state, &factors, Some(pattern));
            [pattern.values().to_vec(), residual.values]
        };
        for kernels in [real, linear]
            .into_iter()
            .filter(|kernels| !kernels.is_empty())
        {
            let start = assemble(kernels, 0.0);
            for (sum, start) in sums.iter_mut().zip(&start) {
                add_scaled(&mut sum[0], 1.0, start);
            }
            if std::ptr::eq(kernels, linear) {
                let end = assemble(kernels, 1.0);
                for ((sum, start), end) in sums.iter_mut().zip(&start).zip(&end) {
                    add_scaled(&mut sum[1], 1.0, end);
                    add_scaled(&mut sum[1], -1.0, start);
                }
            }
        }
        if !others.is_empty() {
            let samples = SAMPLES.map(|time| assemble(others, time));
            let (matrices, sources): (Vec<_>, Vec<_>) = samples
                .into_iter()
                .map(|[matrix, source]| (matrix, source))
                .unzip();
            let mut end = 0;
            let rows = (0..self.dof_count()).map(|row| {
                let start = end;
                end += pattern.row(row).1.len();
                start..end
            });
            let matrix = complex_parts(&matrices, rows)?;
            let source = complex_parts(&sources, self.field_ranges())?;
            for (sum, parts) in sums.iter_mut().zip([matrix, source]) {
                for (sum, part) in sum.iter_mut().zip(parts) {
                    add_scaled(sum, 1.0, &part);
                }
            }
        }
        Ok(sums)
    }

    /// Solves linear equations whose sources oscillate with the same frequency.
    ///
    /// Sources, prescribed values and material properties are complex numbers,
    /// written with [`imaginary_unit`]. Time derivatives become factors `i ω`.
    pub fn solve_harmonic(&self, angular_frequency: f64) -> Result<Oscillation, Error> {
        let mut system = System::new(self)?;
        system.fit(self, &self.zero_state());
        let System {
            kernels, matrix, ..
        } = system;
        let mut pattern = Arc::unwrap_or_clone(matrix);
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
        let prescribed = complex_parts(&prescribed, self.field_ranges())?;
        // Kernels that are linear in the imaginary unit, which are nearly all, need no more
        // than two samples, and only those with rates depend on the frequency.
        let is_special = !self.distant.is_empty() || !self.exteriors.is_empty();
        let mut steady = Degrees::default();
        let mut changing = Degrees::default();
        for kernel in kernels {
            let index = match kernel.time_degree {
                Some(degree @ 0..=1) if !is_special => degree as usize,
                _ => 2,
            };
            let has_rates = is_special || kernel.uses_rates();
            let group = if has_rates {
                &mut changing
            } else {
                &mut steady
            };
            group[index].push(kernel);
        }
        let mut sample =
            |kernels: &Degrees, factor: f64| self.sample_harmonic(kernels, factor, &mut pattern);
        let [mut stiffness, mut source] = sample(&steady, 0.0)?;
        let [without, more] = sample(&changing, 0.0)?;
        let [mut rates, _] = sample(&changing, angular_frequency)?;
        for part in 0..2 {
            add_scaled(&mut stiffness[part], 1.0, &without[part]);
            add_scaled(&mut source[part], 1.0, &more[part]);
            // Rates enter linearly, so their part is the difference to the matrices without them.
            add_scaled(&mut rates[part], -1.0, &without[part]);
        }
        drop(without);
        // They are the values times `i ω`.
        let mut real = pattern.clone();
        let mut imaginary = pattern.clone();
        for (index, value) in real.values_mut().iter_mut().enumerate() {
            *value = stiffness[0][index] - rates[1][index];
        }
        for (index, value) in imaginary.values_mut().iter_mut().enumerate() {
            *value = stiffness[1][index] + rates[0][index];
        }

        for part in [&real, &imaginary] {
            self.check_defined(0, |row| {
                part.row(row).1.iter().all(|value| value.is_finite())
            })?;
        }
        self.check_defined(0, |row| source.iter().all(|part| part[row].is_finite()))?;

        for (row, fixed) in fixed.iter_mut().enumerate() {
            let entries = real.row(row).1.iter().chain(imaginary.row(row).1);
            *fixed |= entries.into_iter().all(|&value| value == 0.0);
        }
        let uses_grids = self.mesh.dimension() == 3
            && size > DIRECT_LIMIT
            && self.solved_fields().all(|field| field.element.is_nodal());
        let mut damped = uses_grids.then(|| {
            let mut damping = imaginary.clone();
            let values = damping.values_mut().iter_mut().enumerate();
            values.for_each(|(i, value)| *value += DAMPING * rates[1][i]);
            interleave(&real, &damping)
        });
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
        let single = self.scaling(&magnitude);
        let scale: Vec<f64> = single.iter().flat_map(|&s| [s; 2]).collect();
        matrix.scale_symmetrically(&scale);
        for ((value, scale), fixed) in right.iter_mut().zip(&scale).zip(&fixed) {
            *value *= if *fixed { 1.0 / scale } else { *scale };
        }
        let mut solution = vec![0.0; 2 * size];
        if norm(&right) > 0.0 {
            let grids = damped.take().and_then(|mut damped| {
                crate::solve::eliminate(&mut damped, &fixed);
                damped.scale_symmetrically(&scale);
                let of_one: Vec<bool> = fixed.iter().copied().step_by(2).collect();
                let nodes = self.complex_nodes(&of_one, &single);
                Multigrid::new(&damped, &nodes, &MultigridOptions::default()).ok()
            });
            let is_solved = grids.is_some_and(|grids| {
                let options = GmresOptions {
                    tolerance: 1e-9,
                    max_iterations: MOST_ITERATIONS,
                    ..GmresOptions::default()
                };
                let outcome = gmres(&matrix, &grids, &right, &mut solution, &options);
                outcome.converged
            });
            if !is_solved {
                let analysis = Analysis::new(&matrix, None).with_corrections();
                let options = GmresOptions {
                    tolerance: 1e-12,
                    max_iterations: 30,
                    restart: 30,
                };
                let mut factors = crate::solve::factors(&matrix, &analysis)?;
                let mut outcome = gmres(&matrix, &factors, &right, &mut solution, &options);
                if !outcome.is_within(NEEDED_ACCURACY) && factors.need_precision() {
                    drop(factors);
                    factors = crate::solve::factors(&matrix, &analysis)?;
                    outcome = gmres(&matrix, &factors, &right, &mut solution, &options);
                }
                if outcome.relative_residual.is_nan() || outcome.relative_residual > 1e-6 {
                    return Err(Error::Singular);
                }
            }
        }
        for (value, scale) in solution.iter_mut().zip(&scale) {
            *value *= scale;
        }

        let part = |first: usize| {
            let mut values: Vec<f64> = solution.iter().skip(first).step_by(2).copied().collect();
            self.update_outer_slopes(&mut values);
            values
        };
        let result = Oscillation {
            angular_frequency,
            real: part(0),
            imaginary: part(1),
        };
        // In a linear problem the matrices do not depend on the solution.
        let is_suspect = |kernel: &Kernel| is_special || !kernel.is_linear;
        let all = steady.into_iter().chain(changing).flatten();
        let suspects: Vec<Kernel> = all.filter(is_suspect).collect();
        if !suspects.is_empty() {
            let mut matrix_at = |state: &State| {
                pattern.set_zero();
                self.assemble(&suspects, state, &self.no_rates(), Some(&mut pattern));
                pattern.values().to_vec()
            };
            let reference = matrix_at(&self.zero_state());
            for phase in [0.0, 1.0] {
                let mut changes = matrix_at(&result.at_phase(phase));
                add_scaled(&mut changes, -1.0, &reference);
                // Scaled entries have no unit, so that equations of all sizes count.
                let mut rest = changes.as_slice();
                for row in 0..size {
                    let columns = real.row(row).0;
                    let (changes, others) = rest.split_at(columns.len());
                    rest = others;
                    let is_small = |(&column, change): (&u32, &f64)| {
                        let column = column as usize;
                        let is_free = !fixed[2 * row] && !fixed[2 * column];
                        !is_free || (change * single[row] * single[column]).abs() <= 1e-6
                    };
                    if !columns.iter().zip(changes).all(is_small) {
                        return Err(Error::NotLinear);
                    }
                }
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samples_determine_cubic_polynomials() {
        // The powers of the imaginary unit.
        let units = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
        for (power, [real, imaginary]) in units.into_iter().enumerate() {
            let samples = SAMPLES.map(|sample| vec![sample.powi(power as i32)]);
            let [even, odd] = EXCESSES;
            let expected = [
                (REAL, real),
                (IMAGINARY, imaginary),
                (even, 0.0),
                (odd, 0.0),
            ];
            for (weights, expected) in expected {
                assert!((weighted_sum(&samples, weights)[0] - expected).abs() < 1e-14);
            }
        }
    }
}
