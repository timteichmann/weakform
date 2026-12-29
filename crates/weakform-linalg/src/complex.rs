//! Dense symmetric matrices of complex numbers, as a real and an imaginary part.

use weakform_kernels::{
    Left, Right, add_scaled, for_each_chunk, map, subtract_symmetric_product, thread_count,
};

/// Number of pivots eliminated before the rest of the matrix is updated.
const BLOCK: usize = 64;
/// Updates with fewer multiplications than this run on the calling thread.
const PARALLEL_WORK: usize = 200_000;
/// Smaller pivots are rounding errors, if the diagonal is close to one.
const SMALLEST_PIVOT: f64 = 1e-11;
/// Columns that a thread solves for at a time.
const COLUMNS: usize = 32;

type Parts = [Vec<f64>; 2];

/// What remains after the elimination of the first unknowns.
pub struct ComplexElimination {
    /// `D - Bᵀ A⁻¹ B` for the blocks `A` and `B` in the first rows and `D` below. Only the
    /// diagonal and what is above it matter.
    pub remainder: Parts,
    /// `A⁻¹ B`, row by row, if it was wanted.
    pub solution: Option<Parts>,
}

/// Eliminates the first unknowns of a symmetric matrix, of which only the diagonal and what is
/// above it are given, and which is not equal to its conjugate transpose.
///
/// Unknowns are eliminated one after another. Rounding errors do not grow if the imaginary
/// parts of the diagonal blocks are definite. Gives `None` if a pivot vanishes. The diagonal should
/// be close to one.
pub fn complex_symmetric_elimination(
    [mut real, mut imaginary]: Parts,
    size: usize,
    eliminated: usize,
    has_solution: bool,
) -> Option<ComplexElimination> {
    let mut lower: [Vec<f64>; 2] = Default::default();
    let mut upper = Vec::new();
    for start in (0..eliminated).step_by(BLOCK) {
        let end = (start + BLOCK).min(eliminated);
        let count = end - start;
        for k in start..end {
            let split = (k + 1) * size;
            let (above, real_below) = real.split_at_mut(split);
            let own_real = &above[k * size..];
            let (above, imaginary_below) = imaginary.split_at_mut(split);
            let own_imaginary = &above[k * size..];
            let [a, b] = [own_real[k], own_imaginary[k]];
            let square = a * a + b * b;
            // Also if it is not a number
            if !(square > SMALLEST_PIVOT * SMALLEST_PIVOT) {
                return None;
            }
            let inverse = [a / square, -b / square];
            let subtract = |target: &mut [f64], index: usize, is_real: bool| {
                let row = k + 1 + index;
                let [a, b] = product([own_real[row], own_imaginary[row]], inverse);
                let target = &mut target[row..];
                let factors = if is_real { [-a, b] } else { [-b, -a] };
                add_scaled(target, factors[0], &own_real[row..]);
                add_scaled(target, factors[1], &own_imaginary[row..]);
            };
            let rows = (end - k - 1) * size;
            if rows * 4 > PARALLEL_WORK {
                let parts = [(real_below, true), (imaginary_below, false)];
                for (below, is_real) in parts {
                    for_each_chunk(&mut below[..rows], size, |index, target| {
                        subtract(target, index, is_real);
                    });
                }
            } else {
                for index in 0..end - k - 1 {
                    let place = index * size..(index + 1) * size;
                    subtract(&mut real_below[place.clone()], index, true);
                    subtract(&mut imaginary_below[place], index, false);
                }
            }
        }
        let rows = size - end;
        if rows == 0 {
            break;
        }
        // Both parts of the rows of the pivots, below each other.
        upper.clear();
        for part in [&real, &imaginary] {
            for k in start..end {
                upper.extend_from_slice(&part[k * size + end..][..rows]);
            }
        }
        let inverses: Vec<[f64; 2]> = (start..end)
            .map(|k| {
                let [a, b] = [&real, &imaginary].map(|part| part[k * size + k]);
                let square = a * a + b * b;
                [a / square, -b / square]
            })
            .collect();
        for (part, lower) in lower.iter_mut().enumerate() {
            lower.clear();
            lower.resize(rows * 2 * count, 0.0);
            let is_parallel = rows * rows * count > PARALLEL_WORK;
            let group = match is_parallel {
                true => rows.div_ceil(3 * thread_count()),
                false => rows,
            };
            for_each_chunk(lower, group * 2 * count, |index, target| {
                for (offset, target) in target.chunks_exact_mut(2 * count).enumerate() {
                    let column = index * group + offset;
                    for (k, &inverse) in inverses.iter().enumerate() {
                        let value = [upper[k * rows + column], upper[(count + k) * rows + column]];
                        let [a, b] = product(value, inverse);
                        [target[k], target[count + k]] = match part {
                            0 => [a, -b],
                            _ => [b, a],
                        };
                    }
                }
            });
        }
        let is_parallel = rows * rows * count > PARALLEL_WORK;
        let right = Right::new(&upper, rows, rows, is_parallel);
        for (matrix, lower) in [&mut real, &mut imaginary].into_iter().zip(&lower) {
            let left = Left::new(lower, 2 * count, 2 * count, is_parallel);
            let target = &mut matrix[end * size + end..];
            let part = match is_parallel {
                true => rows.div_ceil(6 * thread_count()),
                false => rows,
            };
            let part = part.next_multiple_of(left.granularity());
            for_each_chunk(target, part * size, |index, target| {
                subtract_symmetric_product(target, size, &left, &right, index * part);
            });
        }
    }
    let solution = has_solution.then(|| solve([&real, &imaginary], size, eliminated));
    let remainder = [real, imaginary].map(|mut part| {
        let rest = size - eliminated;
        for row in 0..rest {
            let start = (row + eliminated) * size + eliminated;
            part.copy_within(start..start + rest, row * rest);
        }
        part.truncate(rest * rest);
        part.shrink_to_fit();
        part
    });
    Some(ComplexElimination {
        remainder,
        solution,
    })
}

fn product([a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 2] {
    [a * c - b * d, a * d + b * c]
}

/// The solution for the first unknowns, whose rows contain the factors times the pivots.
fn solve([real, imaginary]: [&[f64]; 2], size: usize, eliminated: usize) -> Parts {
    let rest = size - eliminated;
    let parts = map(rest.div_ceil(COLUMNS), |part| {
        let first = eliminated + part * COLUMNS;
        let count = COLUMNS.min(size - first);
        let mut solution = [(); 2].map(|()| vec![0.0; eliminated * count]);
        for row in (0..eliminated).rev() {
            let [real, imaginary] = [real, imaginary].map(|part| &part[row * size..][..size]);
            let [first_part, second_part] = &mut solution;
            let (above, known_real) = first_part.split_at_mut((row + 1) * count);
            let own_real = &mut above[row * count..];
            let (above, known_imaginary) = second_part.split_at_mut((row + 1) * count);
            let own_imaginary = &mut above[row * count..];
            own_real.copy_from_slice(&real[first..][..count]);
            own_imaginary.copy_from_slice(&imaginary[first..][..count]);
            let known = known_real
                .chunks_exact(count)
                .zip(known_imaginary.chunks_exact(count));
            for (column, (x, y)) in (row + 1..eliminated).zip(known) {
                let [a, b] = [real[column], imaginary[column]];
                add_scaled(own_real, -a, x);
                add_scaled(own_real, b, y);
                add_scaled(own_imaginary, -a, y);
                add_scaled(own_imaginary, -b, x);
            }
            let [a, b] = [real[row], imaginary[row]];
            let square = a * a + b * b;
            for (x, y) in own_real.iter_mut().zip(own_imaginary) {
                [*x, *y] = product([*x, *y], [a / square, -b / square]);
            }
        }
        solution
    });
    let mut solution = [(); 2].map(|()| vec![0.0; eliminated * rest]);
    for (part, values) in parts.iter().enumerate() {
        let first = part * COLUMNS;
        let count = COLUMNS.min(rest - first);
        for (target, values) in solution.iter_mut().zip(values) {
            for (row, values) in values.chunks_exact(count).enumerate() {
                target[row * rest + first..][..count].copy_from_slice(values);
            }
        }
    }
    solution
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The matrix times the solution gives the other columns, and what remains fits to it.
    #[test]
    fn complex_unknowns_are_eliminated() {
        for (size, eliminated) in [(12, 5), (400, 230), (150, 150)] {
            let rest = size - eliminated;
            // Real parts of any sign and imaginary ones that are definite.
            let at = |i: usize, j: usize| {
                let (i, j) = (i.min(j), i.max(j));
                let wave = ((i * 7 + j * 13) as f64).sin();
                let diagonal = if i == j { 1.0 } else { 0.0 };
                let distance = (j - i) as f64;
                [
                    0.3 * wave / (1.0 + distance),
                    diagonal + 0.2 * (-distance).exp(),
                ]
            };
            let part = |part: usize| -> Vec<f64> {
                let entries = (0..size * size).map(|index| {
                    let (i, j) = (index / size, index % size);
                    if j >= i { at(i, j)[part] } else { f64::NAN }
                });
                entries.collect()
            };
            let parts = [part(0), part(1)];
            let result = complex_symmetric_elimination(parts, size, eliminated, true).unwrap();
            let solution = result.solution.unwrap();
            for row in (0..size).step_by(7) {
                for column in 0..rest {
                    let mut sum = [0.0; 2];
                    for k in 0..eliminated {
                        let x = [0, 1].map(|part| solution[part][k * rest + column]);
                        let [a, b] = product(at(row, k), x);
                        sum = [sum[0] + a, sum[1] + b];
                    }
                    let mut expected = at(row, eliminated + column);
                    if row >= eliminated {
                        let row = row - eliminated;
                        if row > column {
                            continue;
                        }
                        for (part, value) in expected.iter_mut().enumerate() {
                            *value -= result.remainder[part][row * rest + column];
                        }
                    }
                    for (value, expected) in sum.iter().zip(expected) {
                        assert!((value - expected).abs() < 1e-12, "{size} {row} {column}");
                    }
                }
            }
        }
        let zero = [vec![0.0; 4], vec![0.0; 4]];
        assert!(complex_symmetric_elimination(zero, 2, 1, false).is_none());
    }
}
